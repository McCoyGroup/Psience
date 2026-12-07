"""
Provides a direct-product extension to a system of 1D DVRs
"""

import numpy as np, scipy.sparse as sp
from functools import reduce
from .BaseDVR import BaseDVR
from .ColbertMiller import *

__all__ = [
    "DirectProductDVR",
    "CartesianNDDVR",
    "RingNDDVR",
    "SphericalDVR"
]

class DirectProductDVR(BaseDVR):
    def __init__(self,
                 dvrs_1D,
                 zero_threshold=1e-14,
                 **base_opts
                 ):
        """
        :param dvrs_1D: a series of 1D DVRs that can provide the inputs we'll product together
        :type dvrs_1D: Iterable[AbstractDVR]
        :param base_opts:
        :type base_opts:
        """
        super().__init__(**base_opts)
        self.zero_threshold=zero_threshold
        self.dvrs = dvrs_1D
    def __repr__(self):
        """
        **LLM Docstring**

        Debug string representation showing the class name, the component 1D DVRs, and the potential function.

        :return: string of the form `ClassName(dvrs, pot=potential_function)`
        :rtype: str
        """
        return "{}({}, pot={})".format(
            type(self).__name__,
            self.dvrs,
            self.potential_function
        )

    def get_grid(self, domain=None, divs=None, **kwargs):
        """
        **LLM Docstring**

        Build the full multi-dimensional DVR grid as the Cartesian product of each component 1D DVR's own grid, handling component DVRs (like `FiniteBasisDVR`) that additionally return a basis transformation alongside their grid points.

        :param domain: per-dimension domains to build fresh 1D grids with, instead of each component DVR's own stored grid
        :type domain: list[tuple] | None
        :param divs: per-dimension division counts, paired with `domain`
        :type divs: list[int] | None
        :param kwargs: extra options, unused
        :type kwargs: dict
        :return: the multi-dimensional grid, or `(grid, transformations)` if any component DVR returned a basis transformation
        :rtype: np.ndarray | tuple[np.ndarray, list]
        """

        if domain is None:
            subgrids = [dvr.grid() for dvr in self.dvrs]
        else:
            subgrids = [dvr.grid(domain=dom, divs=div) for dvr,dom,div in zip(self.dvrs, domain, divs)]
        tfs = [g[1] if isinstance(g, tuple) and len(g) == 2 else None for g in subgrids] # FBR DVRs return a tf as well
        subgrids = [g[0] if isinstance(g, tuple) and len(g) == 2 else g for g in subgrids] # FBR DVRs return a tf as well
        mesh = np.array(np.meshgrid(*subgrids, indexing='ij'))
        MEHSH = np.moveaxis(mesh, 0, len(subgrids))

        if any(t is not None for t in tfs):
            return MEHSH, tfs
        else:
            return MEHSH

    def grid(self, domain=None, divs=None, **kwargs):
        """
        **LLM Docstring**

        Build (or retrieve) the multi-dimensional DVR grid, falling back to this DVR's stored `domain`/`divs` if not given explicitly, via `get_grid`.

        :param domain: per-dimension domains; defaults to `self.domain`
        :type domain: list[tuple] | None
        :param divs: per-dimension division counts; defaults to `self.divs`
        :type divs: list[int] | None
        :param kwargs: extra options forwarded to `get_grid`
        :type kwargs: dict
        :return: the multi-dimensional grid, or `(grid, transformations)`
        :rtype: np.ndarray | tuple
        """
        if domain is None:
            domain = self.domain
        if divs is None:
            divs = self.divs

        # if divs is None:
        #     raise ValueError("need a value for `domain`")
        # if divs is None:
        #     raise ValueError("need a value for `divs`")

        return self.get_grid(domain=domain, divs=divs, **kwargs)

    def get_kinetic_energy(self, grid=None, mass=None, hb=1, g=None, g_deriv=None, logger=None, include_kinetic_coupling=True, **kwargs):
        """
        **LLM Docstring**

        Assemble the full multi-dimensional kinetic-energy operator as a sparse matrix, either as a simple Kronecker sum of the per-dimension 1D kinetic-energy operators (constant-mass case), or, when a (possibly coordinate-dependent) kinetic-coupling tensor `g`/`g_deriv` is supplied, by explicitly building the diagonal G-matrix-weighted kinetic terms, the pseudopotential-like `g_deriv` correction, and the off-diagonal momentum-momentum coupling terms between each pair of dimensions.

        :param grid: the multi-dimensional grid (or `(grid, transformations)` pair) to build the operator on; each dimension's subgrid is extracted from it
        :type grid: np.ndarray | tuple
        :param mass: the mass (or per-dimension masses) to use if `g` isn't given
        :type mass: float | list[float] | None
        :param hb: the value of hbar (or per-dimension values) to use
        :type hb: float | list[float]
        :param g: the (possibly coordinate-dependent) kinetic-coupling tensor, `g[i][j]` giving the coupling between dimensions `i` and `j` as a constant or a callable of the flattened grid
        :type g: list[list] | None
        :param g_deriv: the second-derivative correction terms for the diagonal `g` entries, per dimension
        :type g_deriv: list | None
        :param logger: logger used to report progress when kinetic coupling is being evaluated
        :type logger: Logger | None
        :param include_kinetic_coupling: whether to include the off-diagonal momentum-coupling terms (only relevant when `g` is given and has nonzero off-diagonal entries)
        :type include_kinetic_coupling: bool
        :param kwargs: extra options, unused
        :type kwargs: dict
        :return: the assembled kinetic-energy matrix, as a sparse matrix (or dense array if it ends up sufficiently non-sparse)
        :rtype: scipy.sparse.spmatrix | np.ndarray
        :raises ValueError: if `g` is given without a corresponding `g_deriv`
        """

        if isinstance(grid, tuple) and len(grid) == 2:
            grid, tfs = grid
        else:
            tfs = None

        ndims = grid.shape[-1]
        try:
            iter(mass); ms = mass
        except TypeError:
            ms = [mass] * ndims

        try:
            iter(hb); hbs = hb
        except TypeError:
            hbs = [hb] * ndims

        ndim = grid.shape[-1]
        grids = [  # build subgrids
            grid[(0,) * i + (...,) + (0,) * (ndim - i - 1) + (i,)]
            for i in range(ndim)
        ]
        if g is not None:
            if g_deriv is None:
                raise ValueError(
                    "if functions for `g` are supplied, also need functions, `g_deriv` for the second derivative of `g`")

            include_coupling = include_kinetic_coupling and any(
                i != j
                and not (
                        isinstance(g[i][j], (int, float, np.integer, np.floating))
                        and abs(g[i][j]) < self.zero_threshold
                )
                for i in range(ndim) for j in range(ndim)
            )

            ms = [1] * len(ms)

        else:
            include_coupling = False

        if tfs is None:
            tfs = [None]*len(ms)
        kes = [
            dvr.kinetic_energy((subg, tf) if tf is not None else subg, mass=m, hb=hb)
            for dvr, subg, tf, m, hb in zip(self.dvrs, grids, tfs, ms, hbs)
        ]
        kes = [sp.csr_matrix(mat) for mat in kes]
        if g is None:  # we passed constant masses
            logger.log_print('no kinetic coupling')
            def _kron_sum(a, b):
                '''Computes a Kronecker sum to build our Kronecker-Delta tensor product expression'''
                n_1 = a.shape[0]
                n_2 = b.shape[0]
                ident_1 = sp.identity(n_1)
                ident_2 = sp.identity(n_2)

                return sp.kron(a, ident_2) + sp.kron(ident_1, b)

            ke = reduce(_kron_sum, kes)
        else:
            flat_grid = np.reshape(grid, (-1, ndim))
            tot_shape = [len(gr) for gr in grids]  # we'll need this to multiply terms into the right indices
            ke = sp.csr_matrix((len(flat_grid), len(flat_grid)), dtype=kes[0].dtype)
            for i in range(ndim):  # build out all of the coupling term products
                # evaluate g over the terms and average
                if not (
                        isinstance(g[i][i], (int, float, np.integer, np.floating))
                        and abs(g[i][i]) < self.zero_threshold
                ):
                    if isinstance(g[i][i], (int, float, np.integer, np.floating)):
                        g_vals = np.full(grid.shape[:-1], g[i][i])
                    else:
                        g_vals = np.reshape(g[i][i](flat_grid), grid.shape[:-1])

                    # construct the basic kinetic energy kronecker product
                    sub_kes = [  # set up all the subtensors we'll need for this
                        sp.eye(tot_shape[k]) if k != i else kes[k] for k in range(ndim)
                    ]
                    ke_mat = reduce(sp.kron, sub_kes)

                    # now we need to figure out where to multiply in the g_vals
                    flat_rows, flat_cols, ke_vals = sp.find(ke_mat)
                    # we convert each row and column into its corresponding direct
                    # product index since each is basically a flat index for a multdimensional
                    # array
                    row_inds = np.unravel_index(flat_rows, tot_shape)
                    col_inds = np.unravel_index(flat_cols, tot_shape)

                    # and we pull the G matrix values for the corresponding i and j indices
                    row_vals = g_vals[row_inds]
                    col_vals = g_vals[col_inds]

                    # finally we take the average of the two and put them into a sparse matrix
                    # that can be multiplied by the base kinetic matrix values
                    avg_g_vals = 1 / 2 * (row_vals + col_vals)
                    ke_mat = sp.csr_matrix(
                        (
                            avg_g_vals * ke_vals,
                            (flat_rows, flat_cols)
                        ),
                        shape=ke.shape,
                        dtype=ke_vals.dtype
                    )

                    ke += ke_mat

                    if isinstance(g_deriv[i], (int, float, np.integer, np.floating)):
                        gd_vals = np.full(flat_grid.shape[:-1], g_deriv[i])
                    else:
                        gd_vals = g_deriv[i](flat_grid)

                    gd_vals = (hb ** 2) / 4 * gd_vals
                    ke_contrib = sp.diags([gd_vals], [0])
                    ke += ke_contrib

            if include_coupling:
                logger.log_print('evaluating kinetic coupling')
                momenta = [dvr.real_momentum((subg, tf) if tf is not None else subg, hb=hb) for dvr,subg,tf in zip(self.dvrs, grids, tfs)]
                kinetic_coupling = sp.csr_matrix(ke.shape, dtype=ke.dtype)  # initialize empty tensor
                for i in range(len(momenta)):  # build out all of the coupling term products
                    for j in range(i + 1, len(momenta)):
                        if i != j and not (isinstance(g[i][j], (int, float, np.integer, np.floating)) and abs(g[i][j]) < self.zero_threshold):

                            if isinstance(g[i][j], (int, float, np.integer, np.floating)):
                                g_vals = np.full(grid.shape[:-1], g[i][j])
                            else:
                                g_vals = np.reshape(g[i][j](flat_grid), grid.shape[:-1])

                            # construct the basic momenta Kroenecker product
                            sub_momenta = [  # set up all the subtensors we'll need for this
                                sp.eye(tot_shape[k]) if k != i and k != j else sp.csr_matrix(momenta[k])
                                for k in range(len(momenta))
                            ]
                            momentum_mat = reduce(sp.kron, sub_momenta)

                            # now we need to figure out where to multiply in the ij_vals
                            flat_rows, flat_cols, mom_prod_vals = sp.find(momentum_mat)

                            # we convert each row and column into its corresponding direct
                            # product index since each is basically a flat index for a multdimensional
                            # array
                            row_inds = np.unravel_index(flat_rows, tot_shape)
                            col_inds = np.unravel_index(flat_cols, tot_shape)

                            # we do the swap of row/column indices required by the mixed term
                            swap_rows = row_inds[:i] + (col_inds[i],) + row_inds[i+1:]
                            swap_cols = col_inds[:i] + (row_inds[i],) + col_inds[i+1:]

                            # and we pull the G matrix values for the corresponding indices
                            row_vals = g_vals[swap_rows]
                            col_vals = g_vals[swap_cols]

                            # finally we take the sum of the two and put them into a sparse matrix
                            # that can be multiplied by the base momentum matrix values
                            sum_g_vals = (row_vals + col_vals)
                            coupling_vals = 1/2 * sum_g_vals * mom_prod_vals
                            mask = np.abs(coupling_vals) > self.zero_threshold
                            coupling_vals = coupling_vals[mask]
                            flat_rows = flat_rows[mask]
                            flat_cols = flat_cols[mask]
                            coupling_term = sp.csr_matrix(
                                (
                                    coupling_vals,
                                    (flat_rows, flat_cols)
                                ),
                                shape=momentum_mat.shape,
                                dtype=momentum_mat.dtype
                            )

                            kinetic_coupling -= coupling_term  # negative sign from the two factors of i
                ke += kinetic_coupling
                if ke.getnnz() >= 1 / 2 * np.prod(ke.shape):
                    ke = ke.toarray()

        return ke

    def kinetic_energy(self, grid=None, mass=None, hb=1, g=None, g_deriv=None, logger=None, **kwargs):
        """
        Computes the N-dimensional kinetic energy
        :param grid:
        :type grid:
        :param mass:
        :type mass:
        :param hb:
        :type hb:
        :param g:
        :type g:
        :param g_deriv:
        :type g_deriv:
        :return:
        :rtype:
        """

        if grid is None:
            grid = self.grid()

        logger = self._logger(logger)
        return self.get_kinetic_energy(grid=grid, mass=mass, hb=hb, g=g, g_deriv=g_deriv, logger=logger, **kwargs)

class CartesianNDDVR(DirectProductDVR):
    """
    Provides an ND-DVR over different domains
    """
    def __init__(self,
                 domains,
                 **base_opts
                 ):
        """
        **LLM Docstring**

        Set up an N-dimensional Cartesian DVR by building an independent `CartesianDVR` for each requested `(min, max, divs)` domain specification and combining them via `DirectProductDVR`.

        :param domains: the per-dimension `(min, max, divs)` domain specifications
        :type domains: Iterable[tuple]
        :param base_opts: extra options forwarded to the base `DirectProductDVR.__init__`
        :type base_opts: dict
        :return: None
        :rtype: None
        """

        sub_dvrs = [CartesianDVR(domain=dom[:2], divs=dom[2]) for dom in domains]
        super().__init__(
            sub_dvrs,
            **base_opts
        )

class RingNDDVR(DirectProductDVR):
    """
    Provides an ND-DVR for products of periodic (0, 2Pi) ranges
    """

    def __init__(self,
                 divs,
                 **base_opts
                 ):
        """
        **LLM Docstring**

        Set up an N-dimensional DVR over a product of periodic `(0, 2*pi)` ring domains by building an independent `RingDVR` for each requested division count and combining them via `DirectProductDVR`.

        :param divs: the per-dimension number of grid points
        :type divs: Iterable[int]
        :param base_opts: extra options forwarded to the base `DirectProductDVR.__init__`
        :type base_opts: dict
        :return: None
        :rtype: None
        """
        sub_dvrs = [RingDVR(domain=(0, 2*np.pi), divs=div) for div in divs]
        super().__init__(
            sub_dvrs,
            **base_opts
        )

class SphericalDVR(DirectProductDVR):
    def __init__(self,
                 r_max,
                 divs,
                 **base_opts
                 ):
        """
        **LLM Docstring**

        Set up a 3D spherical-coordinate DVR by combining a `RadialDVR` (over `(0, r_max)`), a `RingDVR`, and a `PolarDVR` via `DirectProductDVR`. Note the `PolarDVR` component is constructed with `domain=(0, 2*np.pi)`, matching the `RingDVR` above it rather than the `(0, pi)` domain `PolarDVR` normally defaults to and is designed for -- this looks like a copy-paste bug.

        :param r_max: the maximum radial extent
        :type r_max: float
        :param divs: the `(radial_divs, angular_divs)` number of grid points for the radial and angular dimensions (the same `angular_divs` is used for both the ring and polar dimensions)
        :type divs: tuple[int, int]
        :param base_opts: extra options forwarded to the base `DirectProductDVR.__init__`
        :type base_opts: dict
        :return: None
        :rtype: None
        """
        sub_dvrs = [
            RadialDVR(domain=(0, r_max), divs=divs[0]),
            RingDVR(domain=(0, 2*np.pi), divs=divs[1]),
            PolarDVR(domain=(0, np.pi), divs=divs[2]),


        ]
        super().__init__(
            sub_dvrs,
            **base_opts
        )

