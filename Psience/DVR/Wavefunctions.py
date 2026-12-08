"""
Provides a DVRWavefunction class that inherits from the base Psience wavefunction
"""

import numpy as np

from McUtils.Plots import Graphics
from McUtils.Zachary import Interpolator

from Psience.Wavefun import Wavefunction, Wavefunctions
from .BaseDVR import DVRResults

__all__ = ["DVRWavefunctions", "DVRWavefunction"]

class DVRWavefunction(Wavefunction):

    def __init__(self, energy, data, parent=None, grid=None, index=None, **opts):
        """
        **LLM Docstring**

        Build a single DVR wavefunction from its value at the DVR grid points, falling back to the parent collection's grid if none is given directly.

        :param energy: the wavefunction's energy
        :type energy: float
        :param data: the wavefunction's values at the grid points
        :type data: np.ndarray
        :param parent: the `DVRWavefunctions` collection this wavefunction belongs to
        :type parent: DVRWavefunctions | None
        :param grid: the DVR grid this wavefunction is defined on; defaults to `parent.grid`
        :type grid: np.ndarray | None
        :param index: this wavefunction's index within its parent collection
        :type index: object | None
        :param opts: extra options forwarded to the base `Wavefunction.__init__`
        :type opts: dict
        :return: None
        :rtype: None
        """
        super().__init__(energy, data, parent=parent, index=index, **opts)
        if grid is None:
            grid = self.parent.grid
        self.grid = grid
        self._interp = None
    def get_dimension(self):
        """
        **LLM Docstring**

        The number of degrees of freedom this wavefunction is defined over, inferred from the trailing dimension of its grid.

        :return: the dimensionality
        :rtype: int
        """
        return self.grid.shape[-1]

    def plot(self, figure=None, grid=None, **opts):
        """
        **LLM Docstring**

        Plot the wavefunction using its own DVR grid and values, delegating to the base `Wavefunction.plot`.

        :param figure: an existing figure to draw into
        :type figure: object | None
        :param grid: the grid to plot over; defaults to `self.grid`
        :type grid: np.ndarray | None
        :param opts: extra options forwarded to the base `plot`
        :type opts: dict
        :return: the resulting figure
        :rtype: object
        """
        if grid is None:
            grid = self.grid
        return super().plot(figure=figure, grid=grid, values=self.data, **opts)

    def expectation(self, op, other=None):
        """Computes the expectation value of operator op over the wavefunction other and self

        :param other:
        :type other: Wavefunction | np.ndarray
        :param op:
        :type op:
        :return:
        :rtype:
        """
        wf = op(self.data)
        if not isinstance(other, np.ndarray):
            other = other.data
        return np.dot(wf, other)

    @property
    def interp(self):
        """
        **LLM Docstring**

        A (lazily built and cached) continuous interpolant of the wavefunction's grid values, used by `evaluate` to evaluate the wavefunction off-grid.

        :return: the cached (or newly built) interpolator
        :rtype: Interpolator
        """
        if self._interp is None:
            self._interp = Interpolator(self.grid, self.data)
        return self._interp
    def evaluate(self, points):
        """
        Evaluates the functions at the given points

        :return:
        :rtype:
        """
        return self.interp(points)

    def marginalize_out(self, dofs):
        """
        Computes the projection of the current wavefunction onto a set of degrees
        of freedom

        :return:
        :rtype:
        """

        # if isinstance(dofs, (int, np.integer)):
        #     dofs = [dofs]
        # dofs = np.flip(np.sort(dofs))

        raise NotImplementedError("DVR projections not yet implemented")

class DVRWavefunctions(Wavefunctions):
    # most evaluations are most efficient done in batch for DVR wavefunctions so we focus on the batch object
    wavefunction_class = DVRWavefunction
    def __init__(self, energies=None, wavefunctions=None, grid=None, results:DVRResults=None, **opts):
        """
        **LLM Docstring**

        Build a collection of DVR wavefunctions sharing a common grid and the `DVRResults` object they were solved from.

        :param energies: the energies of each wavefunction in the collection
        :type energies: np.ndarray | None
        :param wavefunctions: the matrix of wavefunction values at the grid points, one column per state
        :type wavefunctions: np.ndarray | None
        :param grid: the DVR grid the wavefunctions are defined on
        :type grid: np.ndarray | None
        :param results: the `DVRResults` object (grid, kinetic energy, potential energy, etc.) the wavefunctions were solved from
        :type results: DVRResults | None
        :param opts: extra options forwarded to the base `Wavefunctions.__init__`
        :type opts: dict
        :return: None
        :rtype: None
        """
        super().__init__(energies=energies, wavefunctions=wavefunctions, results=results, grid=grid, **opts) # add all opts
        self.results = results
        self.grid = grid

    def to_state(self, serializer=None):
        """
        Provides just the state needed to reconstruct this
        `DVRWavefunctions` object -- the energies, the (n_grid, n_states)
        matrix of wavefunction values, the grid they're defined over, and
        any explicit state-space `indices` -- paralleling
        `PerturbationTheoryWavefunctions.to_state` /
        `PerturbationTheoryCorrections.to_state` in `Psience.VPT2`.

        Like `PerturbationTheoryCorrections.to_state` deliberately drops
        the (potentially large, and not always cleanly serializable, since
        it can carry a raw `potential_function` closure and a `Logger`)
        `hamiltonians` payload, this drops `results` (the parent
        `DVRResults`/DVR object) rather than trying to serialize it: the
        wavefunction data itself is what's needed to reuse the
        wavefunctions downstream (e.g. to build a
        `ContractedDVRHarmonicRepresentation`).

        :param serializer:
        :type serializer:
        :return:
        :rtype:
        """
        return {
            'energies': self.energies,
            'wavefunctions': self.wavefunctions,
            'grid': self.grid,
            'indices': self.indices
        }

    @classmethod
    def from_state(cls, data, serializer=None):
        """
        Reloads a `DVRWavefunctions` object from the state produced by
        `to_state`.

        :param data:
        :type data:
        :param serializer:
        :type serializer:
        :return:
        :rtype:
        """
        des = (lambda x: x) if serializer is None else serializer.deserialize
        return cls(
            energies=des(data['energies']),
            wavefunctions=des(data['wavefunctions']),
            grid=des(data['grid']),
            indices=des(data['indices']) if data.get('indices') is not None else None
        )

    def __repr__(self):
        """
        **LLM Docstring**

        Debug string representation showing the class name, the number of wavefunctions, and the DVR object they were solved from.

        :return: string of the form `ClassName(num=N, DVR=dvr)`
        :rtype: str
        """
        return "{}(num={}, DVR={})".format(
            type(self).__name__,
            len(self),
            self.results.parent
        )

    # def __len__(self):
    #     return len(self.energies)
    # def __iter__(self):
    #     for i in range(len(self)):
    #         yield self.__getitem__(i)
    # def __getitem__(self, item):
    #     """
    #     Provides a single `DVRWavefunction` or slice of `DVRWavefunctions`
    #     :param item:
    #     :type item:
    #     :return:
    #     :rtype: DVRWavefunction | DVRWavefunctions
    #     """
    #     if not isinstance(item, (int, np.integer)):
    #         return type(self)(
    #             energies=self.energies[item],
    #             wavefunctions=self.wavefunctions[:, item],#.reshape((len(self.wavefunctions), -1)), # WTF? Was I transposing here?...?
    #             wavefunction_class=self.wavefunction_class,
    #             results=self.results,
    #             grid=self.grid,
    #             **self.opts
    #         )
    #     else:
    #         return self.wavefunction_class(
    #             self.energies[item],
    #             self.wavefunctions[:, item],
    #             parent=self,
    #             **self.opts
    #         )

    def plot(self, figure=None, **opts):
        """
        Plots the held wavefunctions

        :param figure:
        :type figure:
        :param graphics_class:
        :type graphics_class:
        :param plot_style:
        :type plot_style:
        :param scaling:
        :type scaling:
        :param shift:
        :type shift:
        :param opts:
        :type opts:
        :return:
        :rtype: Graphics
        """

        grid = self.grid

        dim = len(grid.shape) # mesh grid...
        # if dim > 1 and grid.shape[-1] == dim-1: # check whether we have a mesh of points that we need to reshape
        #     grid = np.moveaxis(grid, grid.ndim, 0)
        if grid.ndim > 2 and grid.shape[-1] == grid.ndim - 1:
            grid = grid.reshape(-1, grid.shape[-1])

        return super().plot(
            figure=figure,
            grid=grid,
            **opts
        )

    def expectation(self, op, other=None, multiplicative=True):
        """Computes the expectation value of operator op over the wavefunction other and self

        :param other:
        :type other: DVRWavefunctions | np.ndarray
        :param op:
        :type op:
        :return:
        :rtype:
        """
        if other is None:
            other = self
        if not multiplicative:
            raise ValueError("don't have non-multiplicative operators supported yet...")
        else:
            if not isinstance(op, np.ndarray):
                grid = self.grid
                if grid.ndim > 1:
                    grid = grid.reshape(-1, grid.shape[-1])
                op = op(grid)
            wfs = self.wavefunctions
            for _ in range(op.ndim-1):
                wfs = np.expand_dims(wfs, -1)
            wfs = np.expand_dims(op, 1) * wfs
            # print(self.wavefunctions.shape, wfs.shape)
        if not isinstance(other, np.ndarray):
            other = other.wavefunctions
        ev = np.tensordot(other, wfs, axes=[0, 0])
        ev = ev.transpose([1, 0] + list(range(2, ev.ndim)))
        # print("--->", wfs.shape, other.shape, ev.shape)
        return ev

    def probability_distribution(self, mapping, bins=50, range=None, states=None,
                                 coordinate_units=None):
        """Push DVR probability masses through a coordinate map into scalar fields.

        ``mapping`` evaluates a flat coordinate-last grid and returns
        ``(n_grid, n_mapped_dimensions)`` values. ``abs(coefficients)**2`` are
        already quadrature masses, including on nonuniform and potential-
        optimized grids: no extra grid-spacing factor is applied. Each returned
        :class:`McUtils.Zachary.ScalarField` holds bin-averaged probability
        density at bin centers and integrates with ``method='sum'``.

        Integer ``states`` selects one field; a sequence or None returns a list.
        Bins must be uniform (one count per mapped dimension). An explicit
        ``range`` may exclude part of the probability, which is reported rather
        than renormalized. Summing separately mapped particle densities gives
        a particle-number density, not a single-particle probability density.
        """
        from McUtils.Zachary import ScalarField
        grid = self.grid[0] if isinstance(self.grid, tuple) else self.grid
        grid = np.asarray(grid)
        if grid.ndim == 1:
            flat = grid[:, np.newaxis]
        else:
            flat = grid.reshape((-1, grid.shape[-1]))
        mapped = np.asarray(mapping(flat) if callable(mapping) else mapping)
        if (mapped.ndim != 2 or len(mapped) != len(flat) or np.iscomplexobj(mapped)
                or not np.all(np.isfinite(mapped))):
            raise ValueError('mapping must supply one finite coordinate vector per DVR point')
        dimension = mapped.shape[-1]
        counts = np.asarray([bins] * dimension if np.isscalar(bins) else bins)
        if (counts.shape != (dimension,) or not np.issubdtype(counts.dtype, np.integer)
                or np.any(counts < 2)):
            raise ValueError('bins must supply at least two uniform bins per mapped dimension')
        if range is None:
            bounds = np.stack([mapped.min(axis=0), mapped.max(axis=0)], axis=-1)
            if np.any(bounds[:, 0] == bounds[:, 1]):
                raise ValueError('constant mapped coordinates need an explicit nonzero bin range')
        else:
            bounds = np.asarray(range, dtype=float)
            if (bounds.shape != (dimension, 2) or not np.all(np.isfinite(bounds))
                    or np.any(bounds[:, 0] >= bounds[:, 1])):
                raise ValueError('range must supply increasing finite bounds per mapped dimension')
        coefficients = np.asarray(self.wavefunctions)
        if coefficients.ndim != 2 or len(coefficients) != len(flat):
            raise ValueError('wavefunction coefficients must use this DVR grid')
        scalar = isinstance(states, (int, np.integer))
        selected = (np.array([states], dtype=int) if scalar else
                    np.arange(coefficients.shape[1]) if states is None else np.asarray(states, dtype=int))
        if selected.ndim != 1 or np.any(selected < 0) or np.any(selected >= coefficients.shape[1]):
            raise ValueError('states must select valid wavefunction columns')
        delta = (bounds[:, 1] - bounds[:, 0]) / counts
        fields = []
        for state in selected:
            probability = np.abs(coefficients[:, state])**2
            histogram, _ = np.histogramdd(mapped, bins=counts.tolist(), range=bounds.tolist(),
                                          weights=probability, density=False)
            field = ScalarField(histogram/np.prod(delta), origin=bounds[:, 0]+delta/2,
                                axes=np.diag(delta), coordinate_units=coordinate_units)
            field.probability_metadata = dict(state=int(state),
                input_probability=float(np.sum(probability)),
                included_probability=float(histogram.sum()),
                measure='bin-averaged density; integrate with method=sum',
                bins=counts.copy(), range=bounds.copy())
            fields.append(field)
        return fields[0] if scalar else fields

    def overlap(self, other):
        """Return the overlap matrix of DVR coefficient vectors.

        The identity is constant on the grid; passing the base class
        identity callback to expectation would evaluate the coordinates.
        """
        if not isinstance(other, np.ndarray):
            other = other.wavefunctions
        return self.wavefunctions.conj().T @ other

    def transform_operator(self, M):
        """
        **LLM Docstring**

        Transform an operator matrix given in the DVR grid-point basis into the basis of these wavefunctions, by sandwiching it between the wavefunction coefficient matrix and its transpose.

        :param M: the operator matrix, in the DVR grid basis (dense or sparse)
        :type M: np.ndarray | scipy.sparse.spmatrix
        :return: the operator matrix in the wavefunction basis
        :rtype: np.ndarray
        """
        if hasattr(M, 'toarray'):
            M = M.toarray()
        return np.dot(np.dot(self.wavefunctions.T, M), self.wavefunctions)

    def coordinate(self):
        """
        **LLM Docstring**

        The position-operator matrix in the wavefunction basis, computed as the expectation value of the DVR grid points themselves.

        :return: the coordinate-operator matrix
        :rtype: np.ndarray
        """
        return self.expectation(self.results.grid)
    def momentum(self):
        """
        **LLM Docstring**

        The real part of the momentum-operator matrix in the wavefunction basis, computed from the underlying DVR's `real_momentum` operator and transformed into the wavefunction basis.

        :return: the momentum-operator matrix
        :rtype: np.ndarray
        """
        dvr = self.results.parent
        p = dvr.real_momentum(grid=self.results.grid, **dvr.opts)
        return self.transform_operator(p)
    def laplacian(self):
        """
        **LLM Docstring**

        The Laplacian operator matrix in the wavefunction basis, derived from a fresh (unit-mass, zero-potential, uncoupled) kinetic-energy calculation on the underlying DVR and transformed into the wavefunction basis.

        :return: the Laplacian operator matrix
        :rtype: np.ndarray
        """
        dvr = self.results.parent
        res = dvr.run(mass=1, g=None, hb=1, potential_function=lambda g:np.zeros(len(g)), result='kinetic_energy')
        p2 = -2*res.kinetic_energy
        return self.transform_operator(p2)
    def kinetic_energy(self):
        """
        **LLM Docstring**

        The kinetic-energy operator matrix in the wavefunction basis, transformed from the stored `DVRResults.kinetic_energy` (in the grid basis).

        :return: the kinetic-energy operator matrix
        :rtype: np.ndarray
        """
        # import McUtils.Plots as plt
        # plt.ArrayPlot(self.results.kinetic_energy)
        # plt.ArrayPlot(self.transform_operator(self.results.kinetic_energy)).show()
        # print(self.results.kinetic_energy)
        return self.transform_operator(self.results.kinetic_energy)
    def potential_energy(self):
        """
        **LLM Docstring**

        The potential-energy operator matrix in the wavefunction basis, transformed from the stored `DVRResults.kinetic_energy` (in the grid basis).

        :return: the (mistakenly computed) kinetic-energy operator matrix
        :rtype: np.ndarray
        """
        return self.transform_operator(self.results.potential_energy)