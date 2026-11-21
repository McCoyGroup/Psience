"""
Rigid-rotor / harmonic-oscillator ideal-gas thermochemistry of a single stationary point.

Everything is per molecule in atomic units (Hartree, Bohr, electron mass, ħ = 1), with
temperatures in Kelvin and entropies in Hartree/K.

Not handled: hindered or internal rotors, anharmonic (VPT2) vibrational corrections, tunnelling,
variational TST, solvation, excited electronic states, heat capacities. Isotopes enter only
through the masses on the `Molecule`.
"""

import warnings
import numpy as np
from McUtils.Data import UnitsData

from ..Roto import RigidRotor

__all__ = [
    "StandardState",
    "GrimmeQuasiRRHO",
    "IdealGasThermochemistry",
    "conformer_ensemble_free_energy"
]

def _thermal_energy(temperature):
    return RigidRotor.thermal_energy(temperature)

class StandardState:
    """
    A standard state for the translational partition function: either a pressure (Pa) or a
    number density (particles per Bohr³), which may be given as a molar concentration (mol/L).
    Pressure states are converted with `c0 = P / kT`.
    """

    default_pressure = 1e5 # 1 bar

    def __init__(self, *, pressure=None, number_density=None, molar=None):
        """
        :param pressure: the standard pressure (Pa)
        :type pressure: float | None
        :param number_density: the standard number density (Bohr⁻³)
        :type number_density: float | None
        :param molar: the standard concentration (mol/L)
        :type molar: float | None
        """
        given = [x is not None for x in (pressure, number_density, molar)]
        if sum(given) > 1:
            raise ValueError("give only one of `pressure`, `number_density`, or `molar`")
        if sum(given) == 0:
            pressure = self.default_pressure
        if molar is not None:
            number_density = molar * self.molar_to_number_density()
        for name, val in (("pressure", pressure), ("number_density", number_density)):
            if val is not None and not val > 0:
                raise ValueError(f"{name} must be positive, got {val}")
        self.pressure = pressure
        self._number_density = number_density

    @staticmethod
    def molar_to_number_density():
        """
        The number density (Bohr⁻³) of 1 mol/L

        :return: the conversion factor
        :rtype: float
        """
        litre = (0.1 * UnitsData.convert("Meters", "BohrRadius")) ** 3 # 1 dm³ in Bohr³
        return UnitsData.constant("AvogadroConstant") / litre

    @staticmethod
    def pascal_to_atomic_pressure():
        """
        1 Pa in Hartree/Bohr³

        :return: the conversion factor
        :rtype: float
        """
        return UnitsData.convert("Pascal", "Hartrees/BohrRadius^3")

    @classmethod
    def coerce(cls, standard_state):
        """
        `None` gives the default (1 bar) state; a `StandardState` is returned as is

        :param standard_state: the state to coerce
        :type standard_state: StandardState | None
        :return: the standard state
        :rtype: StandardState
        """
        if standard_state is None:
            return cls()
        elif isinstance(standard_state, cls):
            return standard_state
        else:
            raise TypeError(f"expected a `{cls.__name__}` or `None`, got {standard_state!r}")

    @property
    def pressure_state(self) -> bool:
        """
        Whether the state is defined by a pressure (and so its number density depends on `T`)
        """
        return self.pressure is not None

    def get_number_density(self, temperature=None):
        """
        The standard number density (Bohr⁻³), `P / kT` for a pressure state

        :param temperature: the temperature (K), needed for pressure states
        :type temperature: float | None
        :return: the number density
        :rtype: float
        """
        if self.pressure is None:
            return self._number_density
        if temperature is None:
            raise ValueError("a temperature is needed to convert a pressure standard state to a number density")
        return self.pressure * self.pascal_to_atomic_pressure() / _thermal_energy(temperature)

    def get_pressure(self, temperature=None):
        """
        The standard pressure (Pa), `c0 kT` for a number-density state

        :param temperature: the temperature (K), needed for number-density states
        :type temperature: float | None
        :return: the pressure
        :rtype: float
        """
        if self.pressure is not None:
            return self.pressure
        if temperature is None:
            raise ValueError("a temperature is needed to convert a number-density standard state to a pressure")
        return self._number_density * _thermal_energy(temperature) / self.pascal_to_atomic_pressure()

    def __repr__(self):
        if self.pressure is not None:
            return f"{type(self).__name__}(pressure={self.pressure} Pa)"
        else:
            return f"{type(self).__name__}(number_density={self._number_density} Bohr⁻³)"


class GrimmeQuasiRRHO:
    """
    Grimme's quasi-RRHO vibrational entropy (Chem. Eur. J. 18, 9955 (2012)): each mode's entropy
    interpolates between the harmonic-oscillator entropy and that of a free rotor with the same
    frequency,

        S = w S_HO + (1 - w) S_FR,    w = 1 / (1 + (ω0/ω)^α)

        S_FR = k [1/2 + ln (8π³ μ' kT / h²)^(1/2)],    μ' = μ B_av / (μ + B_av),    μ = h / (8π² ν)

    (in atomic units μ = 1/(2ħω) and S_FR = k [1/2 + ln(2π μ' kT)/2]). Only the entropy is changed;
    the vibrational energy (and so the enthalpy and ZPE) stays harmonic.

    Defaults: ω0 = 100 cm⁻¹, α = 4 (the Chai–Head-Gordon damping function), B_av = 1e-44 kg m², as
    used by Grimme (2012) and by GoodVibes, ORCA and Q-Chem. The functional form and α = 4 are
    confirmed in Pracht & Grimme, Chem. Sci. 12, 6551 (2021), which uses lower cutoffs (25-50 cm⁻¹)
    in later work. ω0 and B_av were not checked against the 2012 paper itself.
    """

    default_cutoff = 100. # cm⁻¹
    default_alpha = 4.
    default_average_moment = 1e-44 # kg m²

    def __init__(self, cutoff=None, alpha=None, average_moment=None):
        """
        :param cutoff: the interpolation frequency ω0 (cm⁻¹)
        :type cutoff: float | None
        :param alpha: the damping exponent α
        :type alpha: float | None
        :param average_moment: the average molecular moment of inertia B_av (kg m²)
        :type average_moment: float | None
        """
        self.cutoff = self.default_cutoff if cutoff is None else float(cutoff)
        self.alpha = self.default_alpha if alpha is None else float(alpha)
        self.average_moment = self.default_average_moment if average_moment is None else float(average_moment)
        if not (self.cutoff > 0 and self.alpha > 0 and self.average_moment > 0):
            raise ValueError("cutoff, alpha and average moment must be positive")

    def __repr__(self):
        return f"{type(self).__name__}(cutoff={self.cutoff} cm⁻¹, alpha={self.alpha}, average_moment={self.average_moment} kg m²)"

    @classmethod
    def coerce(cls, spec):
        """
        `None`/`False` disable the correction, `True` gives the defaults, a dict gives options

        :param spec: the specification
        :type spec: GrimmeQuasiRRHO | bool | dict | None
        :return: the settings, or `None`
        :rtype: GrimmeQuasiRRHO | None
        """
        if spec is None or spec is False:
            return None
        elif spec is True:
            return cls()
        elif isinstance(spec, dict):
            return cls(**spec)
        elif isinstance(spec, cls):
            return spec
        else:
            raise TypeError(f"can't build `{cls.__name__}` from {spec!r}")

    def weights(self, frequencies):
        """
        The damping weights `w = 1 / (1 + (ω0/ω)^α)` of the harmonic entropy

        :param frequencies: the frequencies `ħω` (Hartree)
        :type frequencies: np.ndarray
        :return: the weights
        :rtype: np.ndarray
        """
        w0 = self.cutoff / UnitsData.hartrees_to_wavenumbers
        return 1 / (1 + (w0 / np.asanyarray(frequencies)) ** self.alpha)

    def free_rotor_entropies(self, frequencies, temperature):
        """
        The free-rotor entropies (Hartree/K) of rotors with the same frequencies

        :param frequencies: the frequencies `ħω` (Hartree)
        :type frequencies: np.ndarray
        :param temperature: the temperature (K)
        :type temperature: float
        :return: the entropies
        :rtype: np.ndarray
        """
        kT = _thermal_energy(temperature)
        k = kT / temperature
        mu = 1 / (2 * np.asanyarray(frequencies)) # ħ / 2ω, electron mass Bohr²
        b_av = self.average_moment * UnitsData.convert("Kilograms", "ElectronMass") * UnitsData.convert("Meters", "BohrRadius") ** 2
        mu_eff = mu * b_av / (mu + b_av)
        return k * (.5 + .5 * np.log(2 * np.pi * mu_eff * kT))

    def entropies(self, frequencies, harmonic_entropies, temperature):
        """
        The interpolated per-mode entropies (Hartree/K)

        :param frequencies: the frequencies `ħω` (Hartree)
        :type frequencies: np.ndarray
        :param harmonic_entropies: the per-mode harmonic entropies (Hartree/K)
        :type harmonic_entropies: np.ndarray
        :param temperature: the temperature (K)
        :type temperature: float
        :return: the entropies
        :rtype: np.ndarray
        """
        w = self.weights(frequencies)
        return w * harmonic_entropies + (1 - w) * self.free_rotor_entropies(frequencies, temperature)

class IdealGasThermochemistry:
    """
    Rigid-rotor, harmonic-oscillator, ideal-gas thermochemistry of one stationary point (a minimum
    or a first-order saddle point), per molecule and in atomic units.

    The free energy at temperature `T` and standard state `c0` (number density) is

        G = E_el - kT [ln g_el + ln w_chiral + ln(q_trans/(V c0)) + ln q_rot + ln q_vib]

    with vibrations counted from the bottom of the well (so `G` includes the zero-point energy),
    `g_el` the electronic (spin) degeneracy, and `w_chiral` the chiral-isomer weight: 2 for a
    chiral structure when `include_chiral_isomer_weighting` is on (the default), so that the
    structure and its mirror image are counted as one species, else 1. For a chiral transition
    state with a distinct mirror image this is the factor of two of Fernández-Ramos et al.,
    Theor. Chem. Acc. 118, 813 (2007) (equivalently σ/2), and it cancels between a chiral reactant
    and a chiral transition state. It also adds `k ln 2` to the entropy of a chiral minimum, which
    single-enantiomer tables do not include; turn the weighting off to compare with those.
    Transition states have exactly one imaginary mode, which is excluded from `q_vib`; minima
    have none.

    Low-frequency modes can optionally use Grimme's quasi-RRHO entropy (`quasi_rrho`, off by
    default); soft modes are always reported in `diagnostics`.

    Not handled: hindered rotors, anharmonicity, tunnelling, excited electronic states, solvation,
    heat capacities.
    """

    default_soft_mode_threshold = 100 # cm⁻¹

    def __init__(self,
                 energy,
                 mass,
                 rotor: RigidRotor,
                 frequencies,
                 *,
                 transition_state=False,
                 allow_imaginary=False,
                 electronic_degeneracy=1,
                 chiral=None,
                 include_chiral_isomer_weighting=True,
                 gradient=None,
                 soft_mode_threshold=None,
                 quasi_rrho=None,
                 label=None,
                 metadata=None
                 ):
        """
        :param energy: the electronic energy (Hartree)
        :type energy: float
        :param mass: the total mass (electron masses)
        :type mass: float
        :param rotor: the rigid rotor
        :type rotor: RigidRotor
        :param frequencies: the vibrational frequencies `ħω` (Hartree), imaginary ones negative,
        translations and rotations already removed
        :type frequencies: Iterable[float]
        :param transition_state: whether this is a first-order saddle point
        :type transition_state: bool
        :param allow_imaginary: accept any number of imaginary modes (all excluded from `q_vib`)
        :type allow_imaginary: bool
        :param electronic_degeneracy: the electronic degeneracy (spin multiplicity)
        :type electronic_degeneracy: int
        :param chiral: whether the structure is chiral (non-superimposable on its mirror image);
        taken from the rotor's point group if not given, and treated as achiral if that is unknown
        :type chiral: bool | None
        :param include_chiral_isomer_weighting: weight a chiral structure by 2 (its mirror image
        counted as the same species)
        :type include_chiral_isomer_weighting: bool
        :param gradient: the Cartesian gradient at the geometry (Hartree/Bohr), for diagnostics
        :type gradient: np.ndarray | None
        :param soft_mode_threshold: frequencies below this (cm⁻¹) are reported as soft
        :type soft_mode_threshold: float | None
        :param quasi_rrho: Grimme's quasi-RRHO entropy: `True` for the defaults, a dict of
        `GrimmeQuasiRRHO` options, or `None`/`False` for plain RRHO
        :type quasi_rrho: GrimmeQuasiRRHO | bool | dict | None
        :param label: a label for messages
        :type label: str | None
        :param metadata: extra diagnostic data
        :type metadata: dict | None
        """
        self.energy = float(energy)
        self.mass = float(mass)
        self.rotor = rotor
        freqs = np.sort(np.asanyarray(frequencies, dtype=float).reshape(-1))
        self.frequencies = freqs
        self.transition_state = bool(transition_state)
        self.allow_imaginary = bool(allow_imaginary)
        if electronic_degeneracy is None:
            electronic_degeneracy = 1
        self.electronic_degeneracy = int(electronic_degeneracy)
        if self.electronic_degeneracy < 1:
            raise ValueError("the electronic degeneracy must be a positive integer")
        if chiral is None:
            chiral = rotor.chiral
        self.chiral = chiral # None if unknown
        self.include_chiral_isomer_weighting = bool(include_chiral_isomer_weighting)
        self.gradient = None if gradient is None else np.asanyarray(gradient, dtype=float)
        if soft_mode_threshold is None:
            soft_mode_threshold = self.default_soft_mode_threshold
        self.soft_mode_threshold = soft_mode_threshold
        self.quasi_rrho = GrimmeQuasiRRHO.coerce(quasi_rrho)
        self.label = label
        self.metadata = {} if metadata is None else dict(metadata)

        n_imag = len(self.imaginary_frequencies)
        expected = 1 if self.transition_state else 0
        if n_imag != expected and not self.allow_imaginary:
            what = "transition state" if self.transition_state else "minimum"
            imag = self.imaginary_frequencies * UnitsData.hartrees_to_wavenumbers
            raise ValueError(
                f"{self._name()}: found {n_imag} imaginary modes {np.round(imag, 2).tolist()} (cm⁻¹), "
                f"expected {expected} for a {what}; pass `allow_imaginary=True` to accept this"
            )

    def _name(self):
        return self.label if self.label is not None else type(self).__name__

    def __repr__(self):
        ts = ", transition_state" if self.transition_state else ""
        return f"{type(self).__name__}({self._name() if self.label is not None else ''}{self.rotor!r}, {len(self.frequencies)} modes{ts})"

    @classmethod
    def from_molecule(cls,
                      mol,
                      energy=None,
                      hessian=None,
                      gradient=None,
                      *,
                      evaluator=None,
                      modes=None,
                      transition_state=False,
                      allow_imaginary=False,
                      symmetry_number=None,
                      point_group=None,
                      spin_multiplicity=None,
                      chiral=None,
                      include_chiral_isomer_weighting=True,
                      soft_mode_threshold=None,
                      quasi_rrho=None,
                      label=None,
                      point_group_tolerances=None,
                      symmetry_check_tolerance=None,
                      **evaluator_opts
                      ):
        """
        Thermochemistry of a `Molecule` at its current geometry. The Hessian (and energy and
        gradient) are computed with `evaluator` (or the molecule's own) unless given; normal modes
        come from `Molecule.get_normal_modes` with translations and rotations projected out, unless
        a `NormalModes` object is passed as `modes`.

        :param mol: the molecule (coordinates in Bohr)
        :type mol: Psience.Molecools.Molecule
        :param energy: the electronic energy (Hartree)
        :type energy: float | None
        :param hessian: the Cartesian Hessian (Hartree/Bohr²)
        :type hessian: np.ndarray | None
        :param gradient: the Cartesian gradient (Hartree/Bohr), used for the stationarity diagnostic
        :type gradient: np.ndarray | None
        :param evaluator: the energy evaluator to use for anything not supplied
        :param modes: precomputed vibrational normal modes (frequencies in Hartree)
        :type modes: Psience.Modes.NormalModes | None
        :param transition_state: whether this is a first-order saddle point
        :type transition_state: bool
        :param allow_imaginary: accept any number of imaginary modes
        :type allow_imaginary: bool
        :param symmetry_number: override the rotational symmetry number from the point group
        :type symmetry_number: int | None
        :param point_group: use this point group instead of identifying one
        :type point_group: McUtils.Symmetry.PointGroup | None
        :param spin_multiplicity: the electronic degeneracy; defaults to `mol.spin` or 1
        :type spin_multiplicity: int | None
        :param chiral: override the chirality from the point group
        :type chiral: bool | None
        :param include_chiral_isomer_weighting: weight a chiral structure by 2 (see the class docs)
        :type include_chiral_isomer_weighting: bool
        :param soft_mode_threshold: soft-mode reporting threshold (cm⁻¹)
        :type soft_mode_threshold: float | None
        :param quasi_rrho: Grimme's quasi-RRHO entropy settings (see the constructor)
        :type quasi_rrho: GrimmeQuasiRRHO | bool | dict | None
        :param label: a label for messages
        :type label: str | None
        :param point_group_tolerances: tolerances for `Molecule.get_point_group`
        :type point_group_tolerances: dict | None
        :param symmetry_check_tolerance: the point group is also identified with this looser
        tolerance (Bohr; `default_symmetry_check_tolerance` if not given, `False` to skip), and a
        warning is raised if that changes the symmetry number or chirality, i.e. if the structure
        is a slightly distorted version of a more symmetric one (common for optimized transition
        states). Pass looser `point_group_tolerances` (e.g. `dict(tol=0.1, grouping_tol=0.1)`)
        to use the higher symmetry.
        :type symmetry_check_tolerance: float | bool | None
        :param evaluator_opts: extra options for `Molecule.calculate_energy`
        :type evaluator_opts: dict
        :return: the thermochemistry
        :rtype: IdealGasThermochemistry
        """
        natoms = len(mol.atoms)
        if point_group_tolerances is None:
            point_group_tolerances = {}
        metadata = {}

        if natoms > 1 and modes is None and hessian is None:
            expansion = mol.calculate_energy(evaluator=evaluator, order=2, **evaluator_opts)
            if energy is None:
                energy = expansion[0]
            if gradient is None:
                gradient = expansion[1]
            hessian = expansion[2]
        if energy is None:
            energy = mol.calculate_energy(evaluator=evaluator, **evaluator_opts)
        energy = float(np.reshape(energy, -1)[0]) if np.ndim(energy) > 0 else float(energy)

        # rotor and point group (always identified unless overridden, since chirality needs it)
        identified = point_group is None and natoms > 1
        if identified:
            point_group = (
                mol.point_group if len(point_group_tolerances) == 0 else
                mol.get_point_group(**point_group_tolerances)
            )
            metadata.update(cls.check_near_symmetry(
                mol, point_group,
                point_group_tolerances=point_group_tolerances,
                symmetry_check_tolerance=symmetry_check_tolerance,
                label=label
            ))
        rotor = RigidRotor.from_molecule(
            mol,
            symmetry_number=symmetry_number,
            point_group=point_group
        )
        if spin_multiplicity is None:
            spin_multiplicity = mol.spin
        if spin_multiplicity is None:
            spin_multiplicity = 1

        if natoms == 1:
            freqs = np.zeros(0)
        else:
            n_vib = cls.vibrational_mode_count(mol)
            if modes is None:
                freqs, discarded = cls.harmonic_frequencies(mol, hessian, gradient=gradient, n_vib=n_vib)
                metadata['largest_discarded_frequency'] = discarded
            else:
                freqs = np.asanyarray(modes.freqs).reshape(-1)
                if len(freqs) != n_vib:
                    raise ValueError(
                        f"got {len(freqs)} normal modes but the translation/rotation projector leaves {n_vib}; "
                        f"modes were probably discarded by `zero_freq_cutoff`"
                    )
            metadata['vibrational_mode_count'] = n_vib

        return cls(
            energy,
            np.sum(mol.atomic_masses),
            rotor,
            freqs,
            transition_state=transition_state,
            allow_imaginary=allow_imaginary,
            electronic_degeneracy=spin_multiplicity,
            chiral=chiral,
            include_chiral_isomer_weighting=include_chiral_isomer_weighting,
            gradient=gradient,
            soft_mode_threshold=soft_mode_threshold,
            quasi_rrho=quasi_rrho,
            label=label,
            metadata=metadata
        )

    default_symmetry_check_tolerance = 0.1 # Bohr
    @classmethod
    def check_near_symmetry(cls, mol, point_group,
                            point_group_tolerances=None,
                            symmetry_check_tolerance=None,
                            label=None):
        """
        Identify the point group again with a looser tolerance and warn if the symmetry number or
        chirality would change

        :param mol: the molecule
        :type mol: Psience.Molecools.Molecule
        :param point_group: the point group found with the working tolerances
        :type point_group: McUtils.Symmetry.PointGroup
        :param point_group_tolerances: the working tolerances
        :type point_group_tolerances: dict | None
        :param symmetry_check_tolerance: the loose tolerance (Bohr), or `False` to skip
        :type symmetry_check_tolerance: float | bool | None
        :param label: a label for the warning
        :type label: str | None
        :return: diagnostic data (`loose_point_group`, `symmetry_check_tolerance`)
        :rtype: dict
        """
        if symmetry_check_tolerance is False:
            return {}
        if symmetry_check_tolerance is None:
            symmetry_check_tolerance = cls.default_symmetry_check_tolerance
        tols = dict({} if point_group_tolerances is None else point_group_tolerances)
        if tols.get('tol', 0) >= symmetry_check_tolerance:
            return {}
        tols['tol'] = symmetry_check_tolerance
        tols['grouping_tol'] = max(tols.get('grouping_tol', 0), symmetry_check_tolerance)
        try:
            loose = mol.get_point_group(**tols)
        except Exception as e: # the check is advisory; the working point group stands
            warnings.warn(f"{label or 'structure'}: loose point-group identification failed ({e!r})")
            return {'symmetry_check_tolerance': symmetry_check_tolerance, 'loose_point_group': None}
        if (
                loose.rotational_symmetry_number != point_group.rotational_symmetry_number
                or loose.chiral != point_group.chiral
        ):
            warnings.warn(
                f"{label or 'structure'}: point group {point_group.name} "
                f"(σ = {point_group.rotational_symmetry_number}, chiral = {point_group.chiral}) "
                f"becomes {loose.name} (σ = {loose.rotational_symmetry_number}, chiral = {loose.chiral}) "
                f"with tolerance {symmetry_check_tolerance} Bohr; the structure is close to the higher symmetry. "
                f"Pass `point_group_tolerances=dict(tol={symmetry_check_tolerance}, grouping_tol={symmetry_check_tolerance})` to use it."
            )
        return {'symmetry_check_tolerance': symmetry_check_tolerance, 'loose_point_group': loose.name}

    @classmethod
    def from_normal_modes(cls, mol, modes, energy=None, **opts):
        """
        Thermochemistry from precomputed `NormalModes` (e.g. a reaction-profile stage's output),
        see `from_molecule`

        :param mol: the molecule
        :type mol: Psience.Molecools.Molecule
        :param modes: the vibrational normal modes
        :type modes: Psience.Modes.NormalModes
        :param energy: the electronic energy (Hartree)
        :type energy: float | None
        :return: the thermochemistry
        :rtype: IdealGasThermochemistry
        """
        return cls.from_molecule(mol, energy=energy, modes=modes, **opts)

    @staticmethod
    def vibrational_mode_count(mol):
        """
        The number of vibrational modes, from the rank of the molecule's translation/rotation projector
        (3N-6, 3N-5 for a linear molecule)

        :param mol: the molecule
        :type mol: Psience.Molecools.Molecule
        :return: the mode count
        :rtype: int
        """
        proj = mol.get_translation_rotation_projector(mass_weighted=True)
        return int(np.round(np.trace(proj)))

    @classmethod
    def harmonic_frequencies(cls, mol, hessian, gradient=None, n_vib=None):
        """
        Harmonic frequencies (Hartree, imaginary ones negative) from `Molecule.get_normal_modes` with
        translations and rotations projected out. No frequency cutoff is applied: the `3N - n_vib`
        smallest-magnitude modes (the projected-out ones) are dropped, so soft and imaginary modes
        are never discarded.

        :param mol: the molecule
        :type mol: Psience.Molecools.Molecule
        :param hessian: the Cartesian Hessian (Hartree/Bohr²)
        :type hessian: np.ndarray
        :param gradient: the Cartesian gradient
        :type gradient: np.ndarray | None
        :param n_vib: the number of vibrational modes, from `vibrational_mode_count` if not given
        :type n_vib: int | None
        :return: the frequencies and the largest |frequency| that was dropped
        :rtype: tuple[np.ndarray, float]
        """
        ncart = 3 * len(mol.atoms)
        hessian = np.reshape(np.asanyarray(hessian, dtype=float), (ncart, ncart))
        if gradient is None:
            gradient = np.zeros(ncart)
        gradient = np.reshape(np.asanyarray(gradient, dtype=float), (ncart,))
        if n_vib is None:
            n_vib = cls.vibrational_mode_count(mol)
        modes = mol.get_normal_modes(
            potential_derivatives=[gradient, hessian],
            project_transrot=True,
            use_internals=False,
            zero_freq_cutoff=0
        )
        freqs = np.asanyarray(modes.freqs).reshape(-1)
        if len(freqs) != ncart:
            raise ValueError(f"expected {ncart} modes with no cutoff, got {len(freqs)}")
        order = np.argsort(np.abs(freqs))
        n_drop = ncart - n_vib
        discarded = float(np.max(np.abs(freqs[order[:n_drop]]))) if n_drop > 0 else 0.
        return np.sort(freqs[order[n_drop:]]), discarded

    @property
    def imaginary_frequencies(self):
        """
        The imaginary modes as negative frequencies (Hartree)
        """
        return self.frequencies[self.frequencies < 0]
    @property
    def real_frequencies(self):
        """
        The real vibrational frequencies (Hartree) entering `q_vib`
        """
        return self.frequencies[self.frequencies > 0]
    @property
    def zero_point_energy(self):
        """
        The harmonic zero-point energy of the real modes (Hartree)
        """
        return float(np.sum(self.real_frequencies) / 2)
    @property
    def symmetry_number(self):
        """
        The rotational symmetry number used
        """
        return self.rotor.symmetry_number
    @property
    def point_group(self):
        """
        The point group the symmetry number and chirality came from (if one was identified)
        """
        return self.rotor.point_group

    def get_soft_modes(self, threshold=None):
        """
        Real frequencies below `threshold` (cm⁻¹; the instance's `soft_mode_threshold` by default), in Hartree

        :param threshold: the threshold (cm⁻¹)
        :type threshold: float | None
        :return: the soft-mode frequencies
        :rtype: np.ndarray
        """
        if threshold is None:
            threshold = self.soft_mode_threshold
        freqs = self.real_frequencies
        return freqs[freqs < threshold / UnitsData.hartrees_to_wavenumbers]

    def translational_terms(self, temperature, standard_state=None):
        """
        Translational `ln q` (per standard-state volume), internal energy, enthalpy (with `pV = kT`),
        entropy (Sackur–Tetrode) and free energy

        :param temperature: the temperature (K)
        :type temperature: float
        :param standard_state: the standard state (1 bar by default)
        :type standard_state: StandardState | None
        :return: the term
        :rtype: dict
        """
        standard_state = StandardState.coerce(standard_state)
        kT = _thermal_energy(temperature)
        k = kT / temperature
        c0 = standard_state.get_number_density(temperature)
        ln_q = 1.5 * np.log(self.mass * kT / (2 * np.pi)) - np.log(c0)
        return self._term(ln_q, 1.5 * kT, 2.5 * kT, k * (ln_q + 2.5), temperature)

    def rotational_terms(self, temperature):
        """
        Rotational terms from the rigid rotor (classical)

        :param temperature: the temperature (K)
        :type temperature: float
        :return: the term
        :rtype: dict
        """
        r = self.rotor.thermo_terms(temperature)
        return self._term(r['ln_q'], r['energy'], r['energy'], r['entropy'], temperature)

    def vibrational_terms(self, temperature):
        """
        Vibrational terms of the real modes, from the bottom of the well (energies include the ZPE):
        harmonic, with Grimme's quasi-RRHO entropy if enabled. `ln_q` is `(TS - U)/kT`, which is the
        harmonic `ln q_vib` without the quasi-RRHO correction.

        :param temperature: the temperature (K)
        :type temperature: float
        :return: the term
        :rtype: dict
        """
        kT = _thermal_energy(temperature)
        k = kT / temperature
        w = self.real_frequencies
        x = w / kT
        log_1me = np.log(-np.expm1(-x)) # ln(1 - e^-x)
        energy = float(np.sum(w / 2 + w / np.expm1(x)))
        mode_entropies = k * (x / np.expm1(x) - log_1me)
        if self.quasi_rrho is not None:
            mode_entropies = self.quasi_rrho.entropies(w, mode_entropies, temperature)
        entropy = float(np.sum(mode_entropies))
        ln_q = (temperature * entropy - energy) / kT
        return self._term(ln_q, energy, energy, entropy, temperature)

    def electronic_terms(self, temperature):
        """
        Electronic energy and spin degeneracy

        :param temperature: the temperature (K)
        :type temperature: float
        :return: the term
        :rtype: dict
        """
        k = _thermal_energy(temperature) / temperature
        ln_g = np.log(self.electronic_degeneracy)
        return self._term(ln_g, self.energy, self.energy, k * ln_g, temperature)

    @property
    def chiral_isomer_weight(self) -> int:
        """
        2 for a chiral structure with `include_chiral_isomer_weighting` on, else 1
        """
        return 2 if (self.include_chiral_isomer_weighting and self.chiral) else 1

    def chiral_isomer_terms(self, temperature):
        """
        The chiral-isomer weight, `ln w_chiral`, as an entropy

        :param temperature: the temperature (K)
        :type temperature: float
        :return: the term
        :rtype: dict
        """
        k = _thermal_energy(temperature) / temperature
        ln_n = np.log(self.chiral_isomer_weight)
        return self._term(ln_n, 0., 0., k * ln_n, temperature)

    @staticmethod
    def _term(ln_q, energy, enthalpy, entropy, temperature):
        return dict(
            ln_q=float(ln_q),
            energy=float(energy),
            enthalpy=float(enthalpy),
            entropy=float(entropy),
            free_energy=float(enthalpy - temperature * entropy)
        )

    def terms(self, temperature, standard_state=None):
        """
        Per-term breakdown (`electronic`, `translational`, `rotational`, `vibrational`, `chiral_isomers`)
        of `ln q`, internal energy, enthalpy, entropy and free energy, plus their `total`

        :param temperature: the temperature (K)
        :type temperature: float
        :param standard_state: the standard state (1 bar by default)
        :type standard_state: StandardState | None
        :return: the terms
        :rtype: dict[str, dict]
        """
        terms = dict(
            electronic=self.electronic_terms(temperature),
            translational=self.translational_terms(temperature, standard_state),
            rotational=self.rotational_terms(temperature),
            vibrational=self.vibrational_terms(temperature),
            chiral_isomers=self.chiral_isomer_terms(temperature)
        )
        terms['total'] = {
            key: float(sum(t[key] for t in terms.values()))
            for key in ('ln_q', 'energy', 'enthalpy', 'entropy', 'free_energy')
        }
        return terms

    def free_energy(self, temperature, standard_state=None):
        """
        The standard Gibbs free energy per molecule (Hartree), including `E_el` and the ZPE

        :param temperature: the temperature (K)
        :type temperature: float
        :param standard_state: the standard state (1 bar by default)
        :type standard_state: StandardState | None
        :return: G
        :rtype: float
        """
        return self.terms(temperature, standard_state)['total']['free_energy']
    def enthalpy(self, temperature):
        """
        The enthalpy per molecule (Hartree), including `E_el`, the ZPE and `pV = kT`
        (independent of the standard state for an ideal gas)

        :param temperature: the temperature (K)
        :type temperature: float
        :return: H
        :rtype: float
        """
        return self.terms(temperature)['total']['enthalpy']
    def entropy(self, temperature, standard_state=None):
        """
        The standard entropy per molecule (Hartree/K)

        :param temperature: the temperature (K)
        :type temperature: float
        :param standard_state: the standard state (1 bar by default)
        :type standard_state: StandardState | None
        :return: S
        :rtype: float
        """
        return self.terms(temperature, standard_state)['total']['entropy']

    def diagnostics(self, temperature=None, standard_state=None):
        """
        Diagnostic data: frequencies (Hartree and cm⁻¹), imaginary and soft modes, ZPE, residual
        gradient, point group, symmetry number, chirality, degeneracies, and (if a temperature is
        given) the per-term breakdown

        :param temperature: the temperature (K) for the breakdown
        :type temperature: float | None
        :param standard_state: the standard state for the breakdown
        :type standard_state: StandardState | None
        :return: the diagnostics
        :rtype: dict
        """
        h2w = UnitsData.hartrees_to_wavenumbers
        grad = self.gradient
        diag = dict(
            label=self.label,
            transition_state=self.transition_state,
            frequencies=self.frequencies,
            frequencies_cm=self.frequencies * h2w,
            imaginary_count=len(self.imaginary_frequencies),
            imaginary_frequencies_cm=self.imaginary_frequencies * h2w,
            soft_mode_threshold_cm=self.soft_mode_threshold,
            quasi_rrho=self.quasi_rrho,
            soft_modes_cm=self.get_soft_modes() * h2w,
            zero_point_energy=self.zero_point_energy,
            max_gradient=None if grad is None else float(np.max(np.abs(grad))),
            rms_gradient=None if grad is None else float(np.sqrt(np.mean(grad ** 2))),
            point_group=None if self.point_group is None else self.point_group.name,
            symmetry_number=self.symmetry_number,
            chiral=self.chiral,
            include_chiral_isomer_weighting=self.include_chiral_isomer_weighting,
            chiral_isomer_weight=self.chiral_isomer_weight,
            electronic_degeneracy=self.electronic_degeneracy,
            rotor_type=self.rotor.rotor_type.value,
            moments_of_inertia=self.rotor.moments,
            **self.metadata
        )
        if 'largest_discarded_frequency' in diag:
            diag['largest_discarded_frequency_cm'] = diag.pop('largest_discarded_frequency') * h2w
        if temperature is not None:
            diag['temperature'] = temperature
            diag['standard_state'] = StandardState.coerce(standard_state)
            diag['terms'] = self.terms(temperature, standard_state)
        return diag


def conformer_ensemble_free_energy(conformers, temperature, standard_state=None, degeneracies=None,
                                   return_populations=False):
    """
    The free energy of an ensemble of interconverting conformers,

        G = -kT ln Σ_i g_i exp(-G_i / kT)

    with populations `p_i = g_i exp(-G_i/kT) / Σ_j g_j exp(-G_j/kT)`. Conformers may be given as free
    energies (Hartree) or as `IdealGasThermochemistry` objects, evaluated at `temperature` and
    `standard_state`. The degeneracies `g_i` count conformers that are not listed separately (e.g.
    equivalent rotamers). Mirror-image conformers should either be listed once with chiral-isomer
    weighting on or listed separately with it off, not both.

    :param conformers: conformer free energies or thermochemistry objects
    :type conformers: Iterable[float | IdealGasThermochemistry]
    :param temperature: the temperature (K)
    :type temperature: float
    :param standard_state: the standard state for thermochemistry objects (1 bar by default)
    :type standard_state: StandardState | None
    :param degeneracies: positive degeneracies `g_i` (1 by default)
    :type degeneracies: Iterable[float] | None
    :param return_populations: also return the populations
    :type return_populations: bool
    :return: G, or `(G, populations)`
    :rtype: float | tuple[float, np.ndarray]
    """
    energies = np.array([
        c.free_energy(temperature, standard_state) if isinstance(c, IdealGasThermochemistry) else float(c)
        for c in conformers
    ])
    if energies.ndim != 1 or len(energies) == 0:
        raise ValueError("need at least one conformer")
    if degeneracies is None:
        degeneracies = np.ones(len(energies))
    degeneracies = np.asanyarray(degeneracies, dtype=float)
    if degeneracies.shape != energies.shape or np.any(degeneracies <= 0):
        raise ValueError("need one positive degeneracy per conformer")
    kT = _thermal_energy(temperature)
    g0 = np.min(energies)
    w = degeneracies * np.exp(-(energies - g0) / kT)
    z = np.sum(w)
    G = float(g0 - kT * np.log(z))
    if return_populations:
        return G, w / z
    return G
