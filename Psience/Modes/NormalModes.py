
import numpy as np, scipy.linalg as slag, collections

from McUtils.Data import AtomData, UnitsData
import McUtils.Numputils as nput

from .MixtureModes import MixtureModes

__all__ = [
    "NormalModes",
    "ReactionPathModes"
]

__reload_hook__ = [".MixtureModes"]

class NormalModes(MixtureModes):
    name="NormalModes"

    def __init__(self,
                 basis,
                 coeffs,
                 freqs=None,
                 origin=None,
                 masses=None,
                 inverse=None,
                 name=None,
                 mass_weighted=False,
                 frequency_scaled=False,
                 g_matrix=None
                 ):
        """
        **LLM Docstring**

        Build a `NormalModes` object (a `MixtureModes` specialized for harmonic normal modes) from a mode basis, coefficient matrix, and associated frequency/mass/origin data.

        :param basis: the coordinate system the modes are expressed in
        :type basis: CoordinateSystem
        :param coeffs: the mode coefficient (coordinates-by-modes) matrix
        :type coeffs: np.ndarray
        :param freqs: the vibrational frequencies associated with each mode
        :type freqs: np.ndarray | None
        :param origin: the reference geometry the modes are expanded about
        :type origin: np.ndarray | None
        :param masses: the atomic masses
        :type masses: np.ndarray | None
        :param inverse: the modes-by-coordinates (inverse) matrix
        :type inverse: np.ndarray | None
        :param name: a name for the mode set
        :type name: str | None
        :param mass_weighted: whether the modes are mass-weighted
        :type mass_weighted: bool
        :param frequency_scaled: whether the modes are frequency-scaled (dimensionless)
        :type frequency_scaled: bool
        :param g_matrix: the G-matrix associated with the modes
        :type g_matrix: np.ndarray | None
        :return: None
        :rtype: None
        """
        super().__init__(
            basis,
            coeffs,
            freqs=freqs,
            origin=origin,
            masses=masses,
            inverse=inverse,
            mass_weighted=mass_weighted,
            frequency_scaled=frequency_scaled,
            g_matrix=g_matrix,
            name=name
        )

    @classmethod
    def from_fg(cls,
                basis,
                f_matrix,
                mass_spec,
                remove_transrot=True,
                dimensionless=False,
                zero_freq_cutoff=None,
                mass_weighted=None,
                origin=None,
                projector=None,
                **opts
                ):
        """
        Generates normal modes from the specified F and G matrices

        :param basis:
        :param f_matrix: second derivatives of the potential
        :param mass_spec:
        :param mass_units:
        :param remove_transrot:
        :param opts:
        :return:
        """

        (freqs, modes, inv), g_matrix = cls.get_normal_modes(f_matrix, mass_spec,
                                                             remove_transrot=remove_transrot,
                                                             dimensionless=dimensionless,
                                                             zero_freq_cutoff=zero_freq_cutoff,
                                                             mass_weighted=mass_weighted,
                                                             return_gmatrix=True,
                                                             projector=projector
                                                             )

        mass_weighted = mass_weighted or dimensionless

        if mass_weighted and origin is not None:
            origin = np.asanyarray(origin)
            origin = (origin.flatten() @ nput.fractional_power(g_matrix, -1/2)).reshape(origin.shape)

        return cls(basis, modes, inverse=inv, freqs=freqs,
                   mass_weighted=mass_weighted,
                   frequency_scaled=dimensionless,
                   g_matrix=g_matrix,
                   origin=origin,
                   **opts
                   )

    default_projected_zero_freq_cutoff = None
    @classmethod
    def from_molecule(cls, mol,
                      dimensionless=False,
                      use_internals=None,
                      potential_derivatives=None,
                      project_transrot=True,
                      zero_freq_cutoff=None,
                      masses=None,
                      energy_evaluator=None,
                      **opts
                      ):
        """
        **LLM Docstring**

        Build normal modes for a molecule, dispatching to `from_fg` with either the internal-coordinate Hessian/G-matrix (if `use_internals`) or the (optionally translation/rotation-projected) Cartesian Hessian/masses, computing missing potential derivatives via the molecule's energy evaluator or falling back to its existing normal modes where possible.

        :param mol: the molecule to build normal modes for
        :type mol: Molecule
        :param dimensionless: whether the resulting modes should be dimensionless (frequency-scaled)
        :type dimensionless: bool
        :param use_internals: whether to build the modes in internal coordinates; defaults to whether the molecule has internal coordinates defined
        :type use_internals: bool | None
        :param potential_derivatives: explicit potential derivative tensors to use instead of the molecule's own/computed ones
        :type potential_derivatives: list[np.ndarray] | None
        :param project_transrot: whether to project out translational/rotational degrees of freedom before diagonalizing (Cartesian case only)
        :type project_transrot: bool
        :param zero_freq_cutoff: the frequency cutoff below which modes are discarded as translation/rotation; defaults to `default_projected_zero_freq_cutoff` or 1 wavenumber when projecting
        :type zero_freq_cutoff: float | None
        :param masses: masses to use instead of the molecule's own
        :type masses: np.ndarray | None
        :param energy_evaluator: an explicit energy evaluator to use for computing missing potential derivatives
        :type energy_evaluator: object | None
        :param opts: extra options forwarded to `from_fg`
        :type opts: dict
        :return: the constructed normal modes
        :rtype: NormalModes
        :raises ValueError: if no potential derivatives are available and none can be computed or reused
        """
        from ..Molecools import Molecule

        if (
                potential_derivatives is None
                and not project_transrot
                and (
                    not use_internals
                    or (use_internals is None and mol.internals is None)
                )
        ):
            base_modes = mol.normal_modes.get_normal_modes(quiet=True)
            if base_modes is not None:
                mol.normal_modes.modes = base_modes
                return base_modes.basis.to_new_modes()

        mol: Molecule
        if use_internals is None:
            use_internals = mol.internal_coordinates is not None
        og_potential_derivatives = potential_derivatives
        if potential_derivatives is None:
            potential_derivatives = mol.potential_derivatives
            if potential_derivatives is None:
                if (
                        energy_evaluator is not None or
                        mol.energy_evaluator is not None
                ):
                    potential_derivatives = mol.calculate_energy(evaluator=energy_evaluator, order=2)[1:]
                    mol.potential_derivatives = potential_derivatives
                else:
                    modes = mol.normal_modes.get_modes(quiet=True)
                    if modes is not None:
                        new: NormalModes = modes.basis.to_new_modes().remove_mass_weighting()
                        f = new.modes_by_coords @ np.diag(np.sign(new.freqs) * new.freqs**2) @ new.modes_by_coords.T
                        potential_derivatives = [0, f]
        if potential_derivatives is None:
            raise ValueError(f"{mol} has no potential derivatives or existing normal modes")

        if use_internals:
            hess = nput.tensor_reexpand(
                mol.get_cartesians_by_internals(1, strip_embedding=True, reembed=True),
                [0, potential_derivatives[1]],
                order=2
            )[1]
            if zero_freq_cutoff is None:
                zero_freq_cutoff = cls.default_projected_zero_freq_cutoff
                if zero_freq_cutoff is None:
                    zero_freq_cutoff = 1 * UnitsData.convert("Wavenumbers", "Hartrees")
            return cls.from_fg(
                mol.internal_coordinates.system,
                hess,
                mol.get_gmatrix(masses=masses),
                dimensionless=dimensionless,
                origin=mol.get_internals(strip_embedding=True),
                zero_freq_cutoff=zero_freq_cutoff,
                **opts
            )
        else:
            if (
                    not project_transrot
                    and og_potential_derivatives is None
            ):
                base_modes = mol.normal_modes.get_normal_modes(quiet=True)
                if base_modes is not None:
                    mol.normal_modes.modes = base_modes
                    return base_modes.basis.to_new_modes()

            if masses is None:
                masses = mol.atomic_masses
            hess = potential_derivatives[1]
            if project_transrot:
                proj = mol.get_translation_rotation_projector(mass_weighted=True)
                mw = np.diag(np.repeat(1 / np.sqrt(masses), 3))
                mw_inv = np.diag(np.repeat(np.sqrt(masses), 3))
                proj = mw_inv @ proj @ mw
                hess = proj @ hess @ proj.T
                if zero_freq_cutoff is None:
                    zero_freq_cutoff = cls.default_projected_zero_freq_cutoff
                    if zero_freq_cutoff is None:
                        zero_freq_cutoff = 1 * UnitsData.convert("Wavenumbers", "Hartrees")

            return cls.from_fg(
                mol.coords.system,
                hess,
                masses,
                dimensionless=dimensionless,
                masses=masses,
                origin=mol.coords,
                zero_freq_cutoff=zero_freq_cutoff,
                **opts
            )

    def get_reaction_path_modes(self,
                                grad: np.ndarray,
                                zero_gradient_cutoff=None,
                                return_status=False,
                                **kwargs
                                ):
        """
        **LLM Docstring**

        Build reaction-path-following normal modes from this mode set and a gradient vector, via `ReactionPathModes.from_modes_and_grad`.

        :param grad: the gradient vector defining the reaction path direction
        :type grad: np.ndarray
        :param zero_gradient_cutoff: the gradient-magnitude cutoff below which the gradient direction is treated as zero (falling back to ordinary normal modes)
        :type zero_gradient_cutoff: float | None
        :param return_status: whether to also return whether the gradient direction was actually used
        :type return_status: bool
        :param kwargs: extra options forwarded to `ReactionPathModes.from_modes_and_grad`
        :type kwargs: dict
        :return: the reaction-path modes, or `(modes, status)` if `return_status` is set
        :rtype: ReactionPathModes | tuple
        """
        return ReactionPathModes.from_modes_and_grad(self, grad,
                                                     zero_gradient_cutoff=zero_gradient_cutoff,
                                                     return_status=return_status,
                                                     **kwargs
                                                     )

class ReactionPathModes(NormalModes):

    zero_gradient_cutoff = 2.5e-5#5 cm-1
    @classmethod
    def get_rp_modes(cls,
                     gradient,
                     f_matrix,
                     mass_spec,
                     # mass_units="AtomicMassUnits",
                     remove_transrot=True,
                     dimensionless=False,
                     mass_weighted=None,
                     zero_freq_cutoff=None,
                     return_gmatrix=False,
                     projector=None,
                     zero_gradient_cutoff=None,
                     use_max_gradient_cutoff=True,
                     gradient_check_transformation=None,
                     return_indices=False,
                     reaction_path=None
                     ):
        """
        **LLM Docstring**

        Compute reaction-path-following vibrational modes from a gradient and force-constant/mass specification: mass-weights and normalizes the gradient to form the leading "reaction coordinate" mode, projects the remaining Hessian (and any existing constraint projector) orthogonal to that direction to get the transverse vibrational modes via `get_normal_modes`, and (unless `remove_transrot`) drops the transverse mode most similar to the (near-zero-frequency) projected-out translation/rotation modes so the gradient mode takes its place. Points whose gradient magnitude falls below `zero_gradient_cutoff` are instead treated as ordinary stationary-point normal modes with no reaction coordinate.

        :param gradient: the gradient vector(s) defining the reaction-path direction(s)
        :type gradient: np.ndarray
        :param f_matrix: the force-constant (Hessian) matrix/matrices
        :type f_matrix: np.ndarray
        :param mass_spec: the atomic masses (or element symbols), or an already-built G-matrix/mass matrix
        :type mass_spec: np.ndarray | list[str]
        :param remove_transrot: whether to remove translation/rotation modes as usual (dropping the one most similar to the reaction-coordinate mode)
        :type remove_transrot: bool
        :param dimensionless: whether the resulting modes should be frequency-scaled (dimensionless)
        :type dimensionless: bool
        :param mass_weighted: whether the resulting modes should be mass-weighted
        :type mass_weighted: bool | None
        :param zero_freq_cutoff: frequency cutoff for discarding near-zero-frequency modes
        :type zero_freq_cutoff: float | None
        :param return_gmatrix: whether to also return the (broadcast) mass/G-matrix used
        :type return_gmatrix: bool
        :param projector: an existing constraint projector to combine with the gradient-orthogonal projector
        :type projector: np.ndarray | None
        :param zero_gradient_cutoff: the gradient-magnitude cutoff below which a point is treated as having no reaction-path direction; defaults to `cls.zero_gradient_cutoff`
        :type zero_gradient_cutoff: float | None
        :param use_max_gradient_cutoff: whether to test the cutoff against the maximum gradient component rather than its norm
        :type use_max_gradient_cutoff: bool
        :param gradient_check_transformation: an optional coordinate-transformation expansion used to re-express the gradient before testing it against the cutoff (without changing the gradient actually used to build the mode)
        :type gradient_check_transformation: list[np.ndarray] | None
        :param return_indices: whether to also return which batch positions used the reaction-path treatment versus the plain stationary-point treatment
        :type return_indices: bool
        :return: the mode data (`ModeData(freqs, modes, inv)`), or a tuple additionally including the mass/G-matrix and/or the `(regular_mode_pos, rem_pos)` index split depending on the `return_*` flags
        :rtype: object | tuple
        """
        if zero_gradient_cutoff is None:
            zero_gradient_cutoff = cls.zero_gradient_cutoff

        gradient = np.asanyarray(gradient)
        f_matrix = np.asanyarray(f_matrix)
        base_shape = f_matrix.shape[:-2]
        if f_matrix.ndim > 2:
            if gradient.ndim == 1:
                gradient = gradient[np.newaxis, :, np.newaxis]
            elif gradient.shape[:-2] == base_shape:
                gradient = gradient.reshape((-1,) + gradient.shape[-2:])
            elif gradient.shape[:-1] == base_shape:
                gradient = gradient.reshape((-1, gradient.shape[-1], 1))
            else:
                raise ValueError("can't make gradient of shape {} work with F-matrix of shape {}".format(
                    gradient.shape,
                    f_matrix.shape
                ))
        else:
            if gradient.ndim == 1:
                gradient = gradient[np.newaxis, :, np.newaxis]
            else:
                gradient = gradient[np.newaxis]

        f_matrix = f_matrix.reshape((-1,) + f_matrix.shape[-2:])
        if projector is not None:
            projector = np.asanyarray(projector)
            projector = projector.reshape((-1,) + projector.shape[-2:])

        if isinstance(mass_spec[0], str):  # atoms were supplied
            mass_spec = np.array([AtomData[a, "Mass"] for a in mass_spec]) * UnitsData.convert(
                "AtomicMassUnits",
                "AtomicUnitOfMass"
            )
        mass_spec = np.asanyarray(mass_spec)

        og_mass = mass_spec

        if mass_spec.ndim == 1:
            if mass_weighted is None: mass_weighted = dimensionless # generally do the right thing for Cartesians
            mass_spec = np.broadcast_to(mass_spec[:, np.newaxis], (len(mass_spec), 3)).flatten()
            mass_spec = np.diag(1 / mass_spec)

        mass_spec = np.reshape(mass_spec, (-1,) + mass_spec.shape[-2:])
        if mass_spec.shape[0] < f_matrix.shape[0]:
            mass_spec = np.broadcast_to(mass_spec, f_matrix.shape)

        gi12 = nput.fractional_power(mass_spec, -1 / 2)
        g12 = nput.fractional_power(mass_spec, 1 / 2)
        raw_grad = gradient
        if gradient_check_transformation is not None:
            print(gradient_check_transformation)
            raw_grad = nput.tensor_reexpand(gradient_check_transformation, [gradient])
        if reaction_path is None:
            gradient = g12 @ gradient
        else:
            # reaction_path is a coordinate displacement dq/ds, unlike the
            # covariant energy gradient. Its Euclidean mass-weighted direction
            # is G^(-1/2) dq/ds, including at a stationary point.
            direction = np.asanyarray(reaction_path)
            dimension = f_matrix.shape[-1]
            direction = direction.reshape((-1, dimension, 1))
            direction = np.broadcast_to(direction, (len(f_matrix), dimension, 1))
            gradient = gi12 @ direction
            if projector is not None:
                gradient = projector @ gradient
            if np.any(nput.vec_norms(gradient, axis=1) < 1.e-14):
                raise ValueError("reaction_path must have a nonzero unconstrained direction")
        check_grad = g12 @ raw_grad

        grad_norm = nput.vec_norms(gradient, axis=1)
        check_norm = nput.vec_norms(check_grad, axis=1)
        if zero_gradient_cutoff is not None and reaction_path is None:
            if use_max_gradient_cutoff:
                regular_mode_pos = np.where(np.max(np.abs(raw_grad), axis=1) < zero_gradient_cutoff)
            else:
                regular_mode_pos = np.where(check_norm < zero_gradient_cutoff)
            if len(regular_mode_pos) > 0:
                regular_mode_pos = regular_mode_pos[0]
            rem_pos = np.delete(np.arange(len(grad_norm)), regular_mode_pos)
        else:
            regular_mode_pos = []
            rem_pos = np.arange(len(f_matrix))

        if len(regular_mode_pos) > 0:

            reg_modes = cls.get_normal_modes(
                f_matrix[regular_mode_pos,],
                og_mass,
                # mass_units="AtomicMassUnits",
                remove_transrot=remove_transrot,
                dimensionless=dimensionless,
                mass_weighted=mass_weighted,
                zero_freq_cutoff=zero_freq_cutoff,
                # return_gmatrix=True,
                projector=projector[regular_mode_pos,] if projector is not None else projector
            )
        else:
            reg_modes = None

        # if zero_gradient_cutoff is not None and grad_norm < zero_gradient_cutoff:
        #     return None


        gradient = nput.vec_normalize(gradient[rem_pos,], norms=grad_norm[rem_pos,], axis=1)
        grad_projector = nput.orthogonal_projection_matrix(gradient, orthonormal=True)
        if projector is not None:
            projector = grad_projector @ projector[rem_pos,] @ grad_projector
        else:
            projector = grad_projector

        if len(rem_pos) > 0:
            f_matrix = f_matrix[rem_pos,]
            (freqs, modes, inv), g_matrix = cls.get_normal_modes(
                f_matrix,
                og_mass,
                # mass_units="AtomicMassUnits",
                remove_transrot=remove_transrot,
                dimensionless=dimensionless,
                mass_weighted=mass_weighted,
                zero_freq_cutoff=zero_freq_cutoff,
                return_gmatrix=True,
                projector=projector
            )


            gi12 = gi12[rem_pos,]
            g12 = g12[rem_pos,]
            gradient_inv = np.moveaxis(gradient, -1, -2)
            # Curvature along a unit mass-weighted direction must use the
            # mass-weighted Hessian, not a Cartesian Rayleigh quotient times
            # a separately averaged inverse mass (incorrect for mixed masses).
            f_grad = gradient_inv @ g12 @ f_matrix @ g12 @ gradient
            if not mass_weighted:
                gradient = gi12 @ gradient
                gradient_inv = gradient_inv @ g12

            if not remove_transrot:
                # if isinstance(freqs, list):
                    freqs_ = []
                    modes_ = []
                    inv_ = []
                    for g,f,m,i in zip(gradient, freqs, modes, inv):
                        zero_pos = np.where(np.abs(f) < 1e-6)[0] # projected out
                        overlaps = (i[zero_pos, :] @ g)**2
                        max_sim_pos = np.argmax(overlaps)
                        # print(max_sim_pos)
                        del_idx = zero_pos[max_sim_pos]
                        freqs_.append(np.delete(f, del_idx))
                        modes_.append(np.delete(m, del_idx, axis=-1))
                        inv_.append(np.delete(i, del_idx, axis=-2))
                    if isinstance(freqs, list):
                        freqs, modes, inv = freqs_, modes_, inv_
                    else:
                        freqs, modes, inv = np.array(freqs_), np.array(modes_), np.array(inv_)

            rows, cols = np.diag_indices(f_grad.shape[-1])
            loc_2 = f_grad[..., rows, cols]
            freq = np.sign(loc_2) * np.sqrt(np.abs(loc_2))

            if isinstance(freqs, list):
                freqs = [
                    np.concatenate([f1, f2], axis=0)
                    for f1, f2 in zip(freq, freqs)
                ]

                modes = [
                    np.concatenate([g, m], axis=1)
                    for g,m in zip(gradient, modes)
                ]

                inv = [
                    np.concatenate([gi, i], axis=0)
                    for gi,i in zip(gradient_inv, inv)
                ]

                if reg_modes is not None:
                    reg_freqs, reg_modes, reg_inv = reg_modes
                    full_freqs:list[np.ndarray] = [None] * (len(reg_freqs) + len(freqs))
                    full_modes:list[np.ndarray] = [None] * (len(reg_freqs) + len(freqs))
                    full_inv:list[np.ndarray] = [None] * (len(reg_freqs) + len(freqs))
                    for r,f,m,i in zip(regular_mode_pos, reg_freqs, reg_modes, reg_inv):
                        full_freqs[r] = f
                        full_modes[r] = m
                        full_inv[r] = i
                    for r,f,m,i in zip(rem_pos, freqs, modes, inv):
                        full_freqs[r] = f
                        full_modes[r] = m
                        full_inv[r] = i

                    freqs, modes, inv = full_freqs, full_modes, full_inv

                if len(base_shape) == 0:
                    freqs = freqs[0]
                    modes = modes[0]
                    inv = inv[0]
                    mass_spec = mass_spec[0]
                # elif len(base_shape) > 1:
                #     ...
            else:
                freqs = np.concatenate([freq, freqs], axis=1)

                modes = np.concatenate(
                    [
                        gradient,
                        modes
                    ],
                    axis=2
                )

                inv = np.concatenate(
                    [
                        gradient_inv,
                        inv
                    ],
                    axis=1
                )

                if reg_modes is not None:
                    reg_freqs, reg_modes, reg_inv = reg_modes
                    full_freqs:np.ndarray = np.empty(
                        (len(reg_freqs) + len(freqs),) + freqs.shape[1:],
                        dtype=freqs.dtype
                    )
                    full_freqs[regular_mode_pos,] = reg_freqs
                    full_freqs[rem_pos,] = freqs

                    full_modes:np.ndarray = np.empty(
                        (len(reg_modes) + len(modes),) + modes.shape[1:],
                        dtype=modes.dtype
                    )
                    full_modes[regular_mode_pos,] = reg_modes
                    full_modes[rem_pos,] = modes


                    full_inv:np.ndarray = np.empty(
                        (len(reg_inv) + len(inv),) + inv.shape[1:],
                        dtype=inv.dtype
                    )
                    full_inv[regular_mode_pos,] = reg_inv
                    full_inv[rem_pos,] = inv

                    freqs, modes, inv = full_freqs, full_modes, full_inv

                freqs = freqs.reshape(base_shape + freqs.shape[1:])
                modes = modes.reshape(base_shape + modes.shape[1:])
                inv = inv.reshape(base_shape + inv.shape[1:])
                mass_spec = mass_spec.reshape(base_shape + mass_spec.shape[1:])

        else:
            freqs, modes, inv = reg_modes

            if isinstance(freqs, list):
                if len(base_shape) == 0:
                    freqs = freqs[0]
                    modes = modes[0]
                    inv = inv[0]
                    mass_spec = mass_spec[0]
            else:
                freqs = freqs.reshape(base_shape + freqs.shape[1:])
                modes = modes.reshape(base_shape + modes.shape[1:])
                inv = inv.reshape(base_shape + inv.shape[1:])
                mass_spec = mass_spec.reshape(base_shape + mass_spec.shape[1:])

        mode_data = cls.ModeData(freqs, modes, inv)
        if return_gmatrix or return_indices:
            res = (mode_data,)
            if return_gmatrix:
                res = res + (mass_spec,)
            if return_indices:
                res = res + ((regular_mode_pos, rem_pos),)
            return res
        else:
            return mode_data

    @classmethod
    def from_grad_fg(
            cls,
            basis,
            gradient,
            f_matrix,
            mass_spec,
            remove_transrot=True,
            dimensionless=False,
            zero_freq_cutoff=None,
            mass_weighted=None,
            origin=None,
            projector=None,
            zero_gradient_cutoff=None,
            gradient_check_transformation=None,
            return_status=False,
            reaction_path=None,
            **opts
    ):
        """
        Generates normal modes from the specified F and G matrices

        :param basis:
        :param f_matrix: second derivatives of the potential
        :param mass_spec:
        :param mass_units:
        :param remove_transrot:
        :param opts:
        :return:
        """

        mode_data = cls.get_rp_modes(
            gradient, f_matrix, mass_spec,
            remove_transrot=remove_transrot,
            dimensionless=dimensionless,
            zero_freq_cutoff=zero_freq_cutoff,
            mass_weighted=mass_weighted,
            return_gmatrix=True,
            projector=projector,
            zero_gradient_cutoff=zero_gradient_cutoff,
            gradient_check_transformation=gradient_check_transformation,
            return_indices=True,
            reaction_path=reaction_path
        )
        if mode_data is None:
            return None

        (freqs, modes, inv), g_matrix, inds = mode_data

        mass_weighted = mass_weighted or dimensionless

        if mass_weighted and origin is not None:
            origin = np.asanyarray(origin)
            origin = (origin.flatten() @ nput.fractional_power(g_matrix, -1 / 2)).reshape(origin.shape)

        new = cls(basis, modes, inverse=inv, freqs=freqs,
                   mass_weighted=mass_weighted,
                   frequency_scaled=dimensionless,
                   g_matrix=g_matrix,
                   origin=origin,
                   **opts
                   )
        if return_status:
            reg, rp = inds
            return new, len(rp) > 0
        else:
            return new

    @classmethod
    def from_molecule(cls, mol,
                      dimensionless=False,
                      use_internals=None,
                      potential_derivatives=None,
                      project_transrot=True,
                      zero_freq_cutoff=None,
                      masses=None,
                      zero_gradient_cutoff=None,
                      return_status=False,
                      gradient_check_internals=None,
                      gradient_check_transformation=None,
                      reaction_path=None,
                      **opts
                      ):
        """
        **LLM Docstring**

        Build reaction-path-following normal modes for a molecule at a (generally non-stationary) point, using its gradient together with either its internal-coordinate Hessian/G-matrix (if `use_internals`) or its (optionally translation/rotation-projected) Cartesian Hessian/masses, dispatching to `from_grad_fg`.

        :param mol: the molecule to build reaction-path modes for
        :type mol: Molecule
        :param dimensionless: whether the resulting modes should be dimensionless
        :type dimensionless: bool
        :param use_internals: whether to build the modes in internal coordinates
        :type use_internals: bool | None
        :param potential_derivatives: explicit potential derivative tensors (including the gradient) to use instead of the molecule's own/computed ones
        :type potential_derivatives: list[np.ndarray] | None
        :param project_transrot: whether to project out translational/rotational degrees of freedom (Cartesian case only)
        :type project_transrot: bool
        :param zero_freq_cutoff: the frequency cutoff below which modes are discarded as translation/rotation
        :type zero_freq_cutoff: float | None
        :param masses: masses to use instead of the molecule's own
        :type masses: np.ndarray | None
        :param zero_gradient_cutoff: the gradient-magnitude cutoff below which the point is treated as stationary
        :type zero_gradient_cutoff: float | None
        :param return_status: whether to also return whether the reaction-path treatment was actually used
        :type return_status: bool
        :param gradient_check_internals: an alternate internal-coordinate specification used to build `gradient_check_transformation`, if that isn't given directly
        :type gradient_check_internals: object | None
        :param gradient_check_transformation: an optional coordinate-transformation expansion used only to test the gradient against the zero-gradient cutoff
        :type gradient_check_transformation: list[np.ndarray] | None
        :param reaction_path: optional Cartesian displacement dq/ds (flat or atoms-by-3),
            in the same frame as mol.coords. Supplying it fixes the projected
            direction even at a stationary point. The first returned mode is
            that direction; remaining modes are orthogonal in the mass metric.
            Internal-coordinate reaction_path input is not supported.
        :param opts: extra options forwarded to `from_grad_fg`
        :type opts: dict
        :return: the constructed reaction-path modes, or `(modes, status)` if `return_status` is set
        :rtype: ReactionPathModes | tuple
        """
        from ..Molecools import Molecule
        #TODO: cut down on duplication

        mol = mol  # type:Molecule
        if use_internals is None:
            use_internals = mol.internal_coordinates is not None
        if potential_derivatives is None:
            potential_derivatives = mol.potential_derivatives
            if potential_derivatives is None and mol.energy_evaluator is not None:
                potential_derivatives = mol.calculate_energy(order=2)[1:]
        if reaction_path is not None and use_internals:
            raise ValueError("explicit reaction_path currently requires Cartesian coordinates")
        if use_internals:
            hess = nput.tensor_reexpand(
                mol.get_cartesians_by_internals(1, strip_embedding=True, reembed=True),
                [0, potential_derivatives[1]],
                order=2
            )[1]
            if zero_freq_cutoff is None:
                zero_freq_cutoff = cls.default_projected_zero_freq_cutoff
                if zero_freq_cutoff is None:
                    zero_freq_cutoff = 1 * UnitsData.convert("Wavenumbers", "Hartrees")
            return cls.from_grad_fg(
                mol.internal_coordinates.system,
                potential_derivatives[0],
                hess,
                mol.get_gmatrix(masses=masses),
                dimensionless=dimensionless,
                origin=mol.get_internals(strip_embedding=True),
                zero_freq_cutoff=zero_freq_cutoff,
                zero_gradient_cutoff=zero_gradient_cutoff,
                return_status=return_status,
                gradient_check_transformation=gradient_check_transformation,
                **opts
            )
        else:
            # if not project_transrot and mol.normal_modes.modes is not None:
            #     return mol.normal_modes.modes.basis.to_new_modes()
            if gradient_check_transformation is None and gradient_check_internals is not None:
                gradient_check_transformation = mol.modify(
                    internals=gradient_check_internals
                ).get_cartesians_by_internals(1)
            if masses is None:
                masses = mol.atomic_masses
            hess = potential_derivatives[1]
            if project_transrot:
                proj = mol.get_translation_rotation_projector(mass_weighted=True)
                mw = np.diag(np.repeat(1 / np.sqrt(masses), 3))
                mw_inv = np.diag(np.repeat(np.sqrt(masses), 3))
                proj = mw_inv @ proj @ mw
                hess = proj @ hess @ proj.T
                if reaction_path is not None:
                    reaction_path = proj.T @ np.asarray(reaction_path).reshape(-1)
                if zero_freq_cutoff is None:
                    zero_freq_cutoff = cls.default_projected_zero_freq_cutoff
                    if zero_freq_cutoff is None:
                        zero_freq_cutoff = 1 * UnitsData.convert("Wavenumbers", "Hartrees")

            return cls.from_grad_fg(
                mol.coords.system,
                potential_derivatives[0],
                hess,
                masses,
                dimensionless=dimensionless,
                masses=masses,
                origin=mol.coords,
                zero_freq_cutoff=zero_freq_cutoff,
                zero_gradient_cutoff=zero_gradient_cutoff,
                return_status=return_status,
                reaction_path=reaction_path,
                gradient_check_transformation=gradient_check_transformation,
                **opts
            )

    @classmethod
    def from_modes_and_grad(cls,
                            modes:MixtureModes,
                            grad:np.ndarray,
                            zero_gradient_cutoff=None,
                            use_max_gradient_cutoff=True,
                            return_status=False,
                            mass_weighted=None,
                            **projection_opts
                            ):
        """
        **LLM Docstring**

        Given an existing mode set and a gradient vector, build reaction-path-following modes by localizing the modes against the (mass-weighted, normalized) gradient direction as an orthogonal projection constraint, unless the gradient falls below `zero_gradient_cutoff`, in which case the original modes are returned unchanged.

        :param modes: the mode set to re-localize around the gradient direction
        :type modes: MixtureModes
        :param grad: the gradient vector
        :type grad: np.ndarray
        :param zero_gradient_cutoff: the gradient-magnitude cutoff below which the modes are left unchanged
        :type zero_gradient_cutoff: float | None
        :param use_max_gradient_cutoff: whether to test the cutoff against the maximum gradient component rather than its norm
        :type use_max_gradient_cutoff: bool
        :param return_status: whether to also return whether the reaction-path treatment was actually applied
        :type return_status: bool
        :param mass_weighted: whether the resulting modes should be mass-weighted; defaults to `modes.mass_weighted`
        :type mass_weighted: bool | None
        :param projection_opts: extra options forwarded to `MixtureModes.localize`
        :type projection_opts: dict
        :return: the reaction-path modes, or `(modes, status)` if `return_status` is set
        :rtype: MixtureModes | tuple
        :raises ValueError: if localizing against the gradient direction doesn't actually reduce the mode-subspace size as expected
        """
        g, g12, gi12 = modes.compute_gmatrix('coords', return_fractional=True)
        new_grad = g12 @ grad

        grad_norm = nput.vec_norms(new_grad)
        if zero_gradient_cutoff is not None:
            if use_max_gradient_cutoff:
                stat = np.max(np.abs(grad)) > zero_gradient_cutoff
            else:
                stat = grad_norm > zero_gradient_cutoff
        else:
            stat = True
        if stat:

            gradient_mw = new_grad[:, np.newaxis] / grad_norm
            gradient_inv_mw = np.moveaxis(gradient_mw, -2, -1)

            gradient = gi12 @ gradient_mw
            gradient_inv = gradient_inv_mw @ g12
            old_modes = modes.remove_mass_weighting()

            # print(1 / grad_norm, grad_norm)
            new_modes = old_modes.localize(
                projections=[gradient],
                orthogonal_projection=True,
                allow_mode_mixing=True,
                **projection_opts
            )

            if len(new_modes.freqs) == len(old_modes.freqs):
                print(
                    new_modes.local_freqs * UnitsData.hartrees_to_wavenumbers,
                    old_modes.local_freqs * UnitsData.hartrees_to_wavenumbers
                )
                raise ValueError("projection didn't change subspace size")

            # import McUtils.Formatters as mfmt
            #
            # print(mfmt.TableFormatter("{:.0f}").format(
            #     old_modes.local_hessian * UnitsData.hartrees_to_wavenumbers
            # ))
            #
            # print("-"*20)
            #
            # print(mfmt.TableFormatter("{:.0f}").format(
            #     new_modes.local_hessian * UnitsData.hartrees_to_wavenumbers
            # ))
            #
            # raise Exception(...)

            if mass_weighted is None:
                mass_weighted = modes.mass_weighted

            f_grad = gradient_inv @ old_modes.compute_hessian('coords') @ np.moveaxis(gradient_inv, -1, -2)
            if mass_weighted:
                new_modes = new_modes.make_mass_weighted()
                gradient = gradient_mw
                gradient_inv = gradient_inv_mw

            modes_by_coords = np.concatenate(
                [
                    gradient,
                    new_modes.modes_by_coords
                ],
                axis=1
            )
            coords_by_modes = np.concatenate(
                [
                    gradient_inv,
                    new_modes.coords_by_modes
                ],
                axis=0
            )

            modes = cls(
                old_modes.basis,
                modes_by_coords,
                inverse=coords_by_modes,
                origin=new_modes.origin,
                masses=new_modes.masses,
                freqs=np.concatenate([f_grad.flatten(), new_modes.freqs]),
                mass_weighted=mass_weighted
            )

        if return_status:
            return modes, stat
        else:
            return modes