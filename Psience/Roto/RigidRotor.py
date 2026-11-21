"""
Rigid rotors from principal moments of inertia, in atomic units (electron mass Bohr², Hartree)
"""

import numpy as np
from McUtils.Data import UnitsData
import McUtils.Symmetry as symm

__all__ = [
    "RigidRotor"
]

class RigidRotor:
    """
    A rigid rotor described by its principal moments of inertia (electron mass Bohr², ascending)
    and rotational symmetry number, with optionally the point group the symmetry number came from.

    Rotational constants are `B = ħ²/2I` in Hartree. The partition function and thermodynamic
    terms are the classical (high-temperature) ones,

        linear:     q = 2 I kT / σ
        nonlinear:  q = (√π / σ) (2kT)^(3/2) √(I_A I_B I_C)

    (ħ = 1), so they should not be used where `kT` is comparable to the rotational constants.
    An atom has no rotational degrees of freedom (q = 1).
    """

    default_linear_tolerance = 1e-6
    default_equal_moment_tolerance = 1e-5

    def __init__(self, moments, *,
                 symmetry_number=1,
                 point_group=None,
                 axes=None,
                 rotor_type=None,
                 linear_tolerance=None,
                 equal_moment_tolerance=None
                 ):
        """
        :param moments: principal moments of inertia (electron mass Bohr²)
        :type moments: Iterable[float]
        :param symmetry_number: the rotational symmetry number
        :type symmetry_number: int
        :param point_group: the point group `symmetry_number` was taken from, if any
        :type point_group: McUtils.Symmetry.PointGroup | None
        :param axes: the principal axes (columns), if known
        :type axes: np.ndarray | None
        :param rotor_type: the rotor classification; determined from the moments if not given
        :type rotor_type: McUtils.Symmetry.RotorTypes | None
        :param linear_tolerance: moments below this fraction of the largest one count as zero
        :type linear_tolerance: float | None
        :param equal_moment_tolerance: moments within this fraction of the largest one count as equal
        :type equal_moment_tolerance: float | None
        """
        moments = np.asanyarray(moments, dtype=float)
        if moments.shape != (3,):
            raise ValueError(f"expected three principal moments, got shape {moments.shape}")
        order = np.argsort(moments)
        self.moments = moments[order]
        self.axes = None if axes is None else np.asanyarray(axes)[:, order]
        if symmetry_number is None or symmetry_number < 1:
            raise ValueError(f"symmetry number must be a positive integer, got {symmetry_number}")
        self.symmetry_number = int(symmetry_number)
        self.point_group = point_group
        if linear_tolerance is None:
            linear_tolerance = self.default_linear_tolerance
        if equal_moment_tolerance is None:
            equal_moment_tolerance = self.default_equal_moment_tolerance
        if rotor_type is None:
            rotor_type = self.classify_moments(self.moments,
                                               linear_tolerance=linear_tolerance,
                                               equal_moment_tolerance=equal_moment_tolerance)
        self.rotor_type = rotor_type

    def __repr__(self):
        pg = "" if self.point_group is None else f", point_group={self.point_group.name}"
        return f"{type(self).__name__}({self.rotor_type.value}, σ={self.symmetry_number}{pg})"

    @classmethod
    def classify_moments(cls, moments, linear_tolerance=None, equal_moment_tolerance=None):
        """
        Classify principal moments with `McUtils.Symmetry.identify_rotor_type`, with tolerances
        taken relative to the largest moment.

        :param moments: ascending principal moments
        :type moments: np.ndarray
        :param linear_tolerance: relative tolerance for vanishing moments
        :type linear_tolerance: float | None
        :param equal_moment_tolerance: relative tolerance for equal moments
        :type equal_moment_tolerance: float | None
        :return: the rotor type
        :rtype: McUtils.Symmetry.RotorTypes
        """
        if linear_tolerance is None:
            linear_tolerance = cls.default_linear_tolerance
        if equal_moment_tolerance is None:
            equal_moment_tolerance = cls.default_equal_moment_tolerance
        scale = np.max(moments)
        if scale <= 0:
            return symm.RotorTypes.Atom
        rotor_type, _ = symm.identify_rotor_type(
            np.sort(moments),
            tol=equal_moment_tolerance * scale,
            zero_tol=linear_tolerance * scale
        )
        return rotor_type

    @classmethod
    def from_molecule(cls, mol, *,
                      symmetry_number=None,
                      point_group=None,
                      linear_tolerance=None,
                      equal_moment_tolerance=None,
                      **point_group_tolerances
                      ):
        """
        Build the rotor for a `Molecule` from its moments of inertia (with `Molecule.atomic_masses`)
        and its point group. The symmetry number is the order of the point group's proper-rotation
        subgroup unless given explicitly, in which case no point group is identified unless one is
        passed.

        :param mol: the molecule
        :type mol: Psience.Molecools.Molecule
        :param symmetry_number: an explicit rotational symmetry number
        :type symmetry_number: int | None
        :param point_group: an explicit point group
        :type point_group: McUtils.Symmetry.PointGroup | None
        :param point_group_tolerances: tolerances passed to `Molecule.get_point_group`
        :type point_group_tolerances: dict
        :return: the rotor
        :rtype: RigidRotor
        """
        moments, axes = mol.inertial_eigensystem
        if len(mol.atoms) == 1:
            moments = np.zeros(3)
        rotor_type = cls.classify_moments(moments,
                                          linear_tolerance=linear_tolerance,
                                          equal_moment_tolerance=equal_moment_tolerance)
        if rotor_type == symm.RotorTypes.Atom:
            # no rotation, and no point group (Kh) to identify
            if symmetry_number is None:
                symmetry_number = 1
        elif symmetry_number is None or point_group is not None:
            if point_group is None:
                if len(point_group_tolerances) == 0:
                    point_group = mol.point_group
                else:
                    point_group = mol.get_point_group(**point_group_tolerances)
            if symmetry_number is None:
                symmetry_number = point_group.rotational_symmetry_number
        return cls(moments,
                   symmetry_number=symmetry_number,
                   point_group=point_group,
                   axes=axes,
                   rotor_type=rotor_type)

    @property
    def atom(self) -> bool:
        """
        Whether there are no rotational degrees of freedom
        """
        return self.rotor_type == symm.RotorTypes.Atom
    @property
    def linear(self) -> bool:
        """
        Whether the rotor is linear
        """
        return self.rotor_type == symm.RotorTypes.Linear
    @property
    def degrees_of_freedom(self) -> int:
        """
        The number of rotational degrees of freedom (0, 2, or 3)
        """
        if self.atom:
            return 0
        elif self.linear:
            return 2
        else:
            return 3
    @property
    def chiral(self):
        """
        Whether the point group (if known) is chiral, `None` if there is no point group
        """
        if self.atom:
            return False
        if self.point_group is None:
            return None
        return self.point_group.chiral

    def get_rotational_constants(self):
        """
        The rotational constants `ħ²/2I` (Hartree) of the non-vanishing moments, in
        decreasing order (A ≥ B ≥ C; a single B for a linear rotor, none for an atom)

        :return: the rotational constants
        :rtype: np.ndarray
        """
        if self.atom:
            return np.zeros(0)
        elif self.linear:
            moms = self.moments[-1:]
        else:
            moms = self.moments
        return 1 / (2 * moms)
    @property
    def rotational_constants(self):
        """
        The rotational constants (Hartree), A ≥ B ≥ C
        """
        return self.get_rotational_constants()

    @staticmethod
    def thermal_energy(temperature):
        """
        `kT` in Hartree for a temperature in Kelvin

        :param temperature: the temperature (K)
        :type temperature: float
        :return: kT (Hartree)
        :rtype: float
        """
        return temperature * UnitsData.convert("Kelvin", "Hartrees", equivalences=('thermal',))

    def partition_function(self, temperature, log=True):
        """
        The classical rotational partition function

        :param temperature: the temperature (K)
        :type temperature: float
        :param log: whether to return `ln q`
        :type log: bool
        :return: `ln q` (or `q`)
        :rtype: float
        """
        kT = self.thermal_energy(temperature)
        if self.atom:
            ln_q = 0.
        elif self.linear:
            ln_q = np.log(2 * self.moments[-1] * kT / self.symmetry_number)
        else:
            ln_q = (
                    .5 * np.log(np.pi)
                    - np.log(self.symmetry_number)
                    + 1.5 * np.log(2 * kT)
                    + .5 * np.sum(np.log(self.moments))
            )
        return ln_q if log else np.exp(ln_q)

    def thermo_terms(self, temperature):
        """
        Rotational `ln q`, thermal energy (`f kT / 2` for `f` rotational degrees of freedom, Hartree)
        and entropy (`k (ln q + f/2)`, Hartree/K)

        :param temperature: the temperature (K)
        :type temperature: float
        :return: a dict with keys `ln_q`, `energy`, `entropy`
        :rtype: dict
        """
        kT = self.thermal_energy(temperature)
        k = kT / temperature
        ln_q = self.partition_function(temperature)
        f = self.degrees_of_freedom
        return dict(
            ln_q=ln_q,
            energy=f * kT / 2,
            entropy=k * (ln_q + f / 2) if f > 0 else 0.
        )
