"""
Ideal-gas thermochemistry and TST rates (`Psience.Thermo`).

Transition-state geometries are UMA (uma-s-1p2/omol) saddle points from the netlod T3 runs
(`Claude/netlod-t3-20261119/uma_*.json`, 2026-11-19), in Angstrom.

Reference values are written out independently in SI with `scipy.constants`, checked against
`ase.thermochemistry.IdealGasThermo`, or taken from NIST-JANAF (argon, S° = 154.845 J/(mol K) at
298.15 K and 0.1 MPa, https://janaf.nist.gov/tables/Ar-001.html, with the average atomic mass
39.948 that JANAF uses). Run only this file.
"""
import unittest

import numpy as np
import scipy.constants as sc
from numpy.testing import assert_allclose

from McUtils.Data import UnitsData
from Psience.Molecools import Molecule
from Psience.Roto import RigidRotor
from Psience.Reactions import Reaction
from Psience.Thermo import (
    IdealGasThermochemistry, StandardState, GrimmeQuasiRRHO, tst_ln_rate, conformer_ensemble_free_energy
)

T = 298.15
BAR = 1e5
HARTREE_J = sc.physical_constants['Hartree energy'][0]
BOHR_M = sc.physical_constants['Bohr radius'][0]
AU_TIME_S = sc.physical_constants['atomic unit of time'][0]
ANG = 1 / 0.529177210903  # Angstrom -> Bohr
CM = 1 / UnitsData.hartrees_to_wavenumbers  # cm^-1 -> Hartree
J_PER_MOL_K = HARTREE_J * sc.N_A  # Hartree/K -> J/(mol K)

WATER_FREQS_CM = np.array([1594.6, 3656.7, 3755.8])
CO2_FREQS_CM = np.array([667.4, 667.4, 1333.0, 2349.0])


# UMA saddle points (Angstrom)
TS_GEOMETRIES = {
    # endo Diels-Alder TS, Cs to about 0.025 Angstrom
    'cyclopentadiene+ethylene': (
        ['C', 'C', 'C', 'C', 'C', 'C', 'C', 'H', 'H', 'H', 'H', 'H', 'H', 'H', 'H', 'H', 'H'],
        [[-0.611241, 1.025913, -0.013985], [-1.267299, 0.048346, -0.753343], [-0.752808, -1.204321, -0.409078],
         [0.241825, -1.035348, 0.547862], [0.041866, 0.328741, 1.144136], [1.827806, -0.212024, -0.736731],
         [1.310269, 1.022789, -1.073218], [-0.883382, 2.071993, -0.000539], [-1.964621, 0.237589, -1.557250],
         [-0.991364, -2.135038, -0.904192], [0.734310, -1.843979, 1.069622], [-0.707896, 0.233884, 1.941346],
         [0.928905, 0.807212, 1.550417], [2.565936, -0.290432, 0.050493], [1.836997, -1.018165, -1.456005],
         [1.648862, 1.908608, -0.551230], [0.908618, 1.199674, -2.060093]]),
    'butadiene+ethylene': (
        ['C', 'C', 'C', 'C', 'C', 'C', 'H', 'H', 'H', 'H', 'H', 'H', 'H', 'H', 'H', 'H'],
        [[1.227603, 1.026533, -0.333938], [-0.143870, 1.096840, -0.168742], [-0.860354, 0.041059, -0.714384],
         [-1.377591, -0.856595, 0.202052], [0.470333, -1.598131, 0.867273], [1.520857, -0.658163, 0.883853],
         [1.611720, 0.598132, -1.253424], [1.891438, 1.731416, 0.152367], [-0.521290, 1.549572, 0.744868],
         [-0.539826, -0.347208, -1.678026], [-1.721850, -0.473358, 1.156589], [-1.849901, -1.778501, -0.115822],
         [0.007396, -1.852667, 1.811817], [0.544463, -2.424940, 0.172229], [2.413015, -0.889989, 0.316780],
         [1.708237, -0.127681, 1.808879]]),
    'cyclopentadiene_dimerization_endo': (
        ['C'] * 10 + ['H'] * 12,
        [[-1.313899, 0.257863, -0.988992], [-0.889281, 1.250593, -0.146001], [-0.277717, 0.675318, 0.983541],
         [-0.266814, -0.727084, 0.822975], [-1.306063, -1.039641, -0.237879], [1.302325, -1.138568, -0.206314],
         [1.141473, -0.474791, -1.442490], [1.762465, 0.805662, -1.345704], [2.345448, 0.943869, -0.130000],
         [2.376139, -0.387611, 0.562747], [-1.790317, 0.403803, -1.947707], [-0.911293, 2.309289, -0.362822],
         [0.147251, 1.215411, 1.815798], [-0.121959, -1.387711, 1.670086], [-2.280439, -1.181936, 0.247137],
         [-1.092728, -1.923608, -0.838617], [1.255077, -2.219932, -0.150559], [0.726664, -0.907847, -2.338762],
         [1.692024, 1.578746, -2.098417], [2.835010, 1.833003, 0.240659], [2.211405, -0.345103, 1.639944],
         [3.349033, -0.866260, 0.392953]]),
}


def ts_molecule(key):
    atoms, xyz = TS_GEOMETRIES[key]
    return Molecule(atoms, np.array(xyz) * ANG)


def model_ts_hessian(mol, imaginary_cm=-500.):
    """A Cartesian Hessian with one imaginary mode and real modes spread from 200 to 3200 cm^-1"""
    v = _vib_basis(mol)
    freqs = np.concatenate([[imaginary_cm], np.linspace(200., 3200., v.shape[1] - 1)]) * CM
    sq = np.repeat(np.sqrt(np.asarray(mol.atomic_masses)), 3)
    return (v @ np.diag(np.sign(freqs) * freqs ** 2) @ v.T) * sq[:, None] * sq[None, :]


def water():
    r, a = .9572, np.deg2rad(104.52)
    coords = np.array([[0, 0, 0], [r * np.sin(a / 2), 0, r * np.cos(a / 2)], [-r * np.sin(a / 2), 0, r * np.cos(a / 2)]])
    return Molecule(['O', 'H', 'H'], coords * ANG)


def co2():
    return Molecule(['O', 'C', 'O'], np.array([[0, 0, -1.16], [0, 0, 0], [0, 0, 1.16]]) * ANG)


def thermo_from_freqs(mol, freqs_cm, energy=0., **opts):
    return IdealGasThermochemistry(energy, np.sum(mol.atomic_masses), RigidRotor.from_molecule(mol),
                                   np.asarray(freqs_cm) * CM, **opts)


# independent SI expressions (J, K, kg, m)
def si_translational_entropy(mass_amu, T, P):
    m = mass_amu * sc.m_u
    lam = (2 * np.pi * m * sc.k * T / sc.h ** 2) ** 1.5
    return sc.k * (np.log(lam * sc.k * T / P) + 2.5)


def si_inertia(mol):
    m = mol.masses * sc.m_u
    x = mol.coords * BOHR_M
    x = x - m @ x / m.sum()
    I = sum(mi * (np.dot(r, r) * np.eye(3) - np.outer(r, r)) for mi, r in zip(m, x))
    return np.linalg.eigvalsh(I)


def si_vibrational(freqs_cm, T):
    nu = sc.c * 100 * np.asarray(freqs_cm)  # Hz
    x = sc.h * nu / (sc.k * T)
    S = sc.k * np.sum(x / np.expm1(x) - np.log(1 - np.exp(-x)))
    U = np.sum(sc.h * nu / 2 + sc.h * nu / np.expm1(x))
    return S, U


class ThermochemistryTests(unittest.TestCase):

    def test_argon_sackur_tetrode(self):
        ar = Molecule(['Ar'], [[0., 0., 0.]], masses=[39.948])
        th = IdealGasThermochemistry.from_molecule(ar, energy=0.)
        self.assertEqual(len(th.frequencies), 0)
        self.assertEqual(th.rotor.degrees_of_freedom, 0)
        S = th.entropy(T, StandardState(pressure=BAR)) * J_PER_MOL_K
        self.assertAlmostEqual(S, 154.845, delta=2e-3)  # NIST-JANAF
        assert_allclose(S, si_translational_entropy(39.948, T, BAR) * sc.N_A, rtol=1e-8)
        kT = T * sc.k / HARTREE_J
        assert_allclose(th.enthalpy(T), 2.5 * kT, rtol=1e-8)  # 3/2 kT + pV
        terms = th.terms(T)
        self.assertEqual(terms['rotational']['entropy'], 0.)
        self.assertEqual(terms['vibrational']['free_energy'], 0.)

    def test_water_terms_si(self):
        mol = water()
        th = thermo_from_freqs(mol, WATER_FREQS_CM)
        terms = th.terms(T, StandardState(pressure=BAR))
        # translation
        assert_allclose(terms['translational']['entropy'] * HARTREE_J, si_translational_entropy(mol.masses.sum(), T, BAR), rtol=1e-7)
        # rotation, sigma = 2 from C2v
        self.assertEqual(th.symmetry_number, 2)
        self.assertEqual(th.point_group.name, 'C2v')
        I = si_inertia(mol)
        q_rot = np.sqrt(np.pi) / 2 * np.prod(np.sqrt(8 * np.pi ** 2 * I * sc.k * T / sc.h ** 2))
        assert_allclose(terms['rotational']['entropy'] * HARTREE_J, sc.k * (np.log(q_rot) + 1.5), rtol=1e-7)
        assert_allclose(terms['rotational']['energy'] * HARTREE_J, 1.5 * sc.k * T, rtol=1e-7)
        # vibration, from the bottom of the well
        S_vib, U_vib = si_vibrational(WATER_FREQS_CM, T)
        assert_allclose(terms['vibrational']['entropy'] * HARTREE_J, S_vib, rtol=1e-6)
        assert_allclose(terms['vibrational']['energy'] * HARTREE_J, U_vib, rtol=1e-7)
        assert_allclose(th.zero_point_energy * HARTREE_J, sc.h * sc.c * 100 * WATER_FREQS_CM.sum() / 2, rtol=1e-7)
        # totals are consistent: G = H - TS = E - kT sum ln q
        tot = terms['total']
        assert_allclose(tot['free_energy'], tot['enthalpy'] - T * tot['entropy'], rtol=1e-12)
        kT = RigidRotor.thermal_energy(T)
        assert_allclose(tot['free_energy'], th.energy - kT * tot['ln_q'], atol=1e-12)
        # standard water entropy is 188.8 J/(mol K); RRHO with these inputs lands within ~0.3
        self.assertAlmostEqual(tot['entropy'] * J_PER_MOL_K, 188.8, delta=.5)

    def test_water_against_ase(self):
        from ase import Atoms
        from ase.thermochemistry import IdealGasThermo
        import ase.units
        mol = water()
        th = thermo_from_freqs(mol, WATER_FREQS_CM)
        atoms = Atoms('OH2', positions=mol.coords / ANG, masses=mol.masses)
        ref = IdealGasThermo(WATER_FREQS_CM * ase.units.invcm, 'nonlinear', potentialenergy=0., atoms=atoms,
                             symmetrynumber=2, spin=0)
        ss = StandardState(pressure=BAR)
        assert_allclose(th.entropy(T, ss) * ase.units.Hartree, ref.get_entropy(T, BAR, verbose=False), rtol=2e-6)
        assert_allclose(th.enthalpy(T) * ase.units.Hartree, ref.get_enthalpy(T, verbose=False), rtol=2e-6)
        # G is a small difference of H and TS, so compare absolutely (ASE uses CODATA 2014 constants)
        assert_allclose(th.free_energy(T, ss) * ase.units.Hartree, ref.get_gibbs_energy(T, BAR, verbose=False), atol=1e-6)

    def test_co2_linear_rotor(self):
        mol = co2()
        th = thermo_from_freqs(mol, CO2_FREQS_CM)
        self.assertTrue(th.rotor.linear)
        self.assertEqual(th.symmetry_number, 2)
        self.assertFalse(th.rotor.chiral)
        I = 2 * 15.9949146 * sc.m_u * (1.16e-10) ** 2
        q_rot = 8 * np.pi ** 2 * I * sc.k * T / (2 * sc.h ** 2)
        rot = th.terms(T)['rotational']
        assert_allclose(rot['ln_q'], np.log(q_rot), rtol=1e-7)
        assert_allclose(rot['entropy'] * HARTREE_J, sc.k * (np.log(q_rot) + 1), rtol=1e-7)
        assert_allclose(rot['energy'] * HARTREE_J, sc.k * T, rtol=1e-7)

    def test_standard_states(self):
        c0 = StandardState(pressure=BAR).get_number_density(T)
        assert_allclose(c0, BAR / (sc.k * T) * BOHR_M ** 3, rtol=1e-7)
        assert_allclose(StandardState(number_density=c0).get_pressure(T), BAR, rtol=1e-10)
        assert_allclose(StandardState(molar=1.).get_number_density(), sc.N_A * 1e3 * BOHR_M ** 3, rtol=1e-7)
        self.assertEqual(StandardState().pressure, BAR)
        with self.assertRaises(ValueError):
            StandardState(pressure=BAR, molar=1.)
        # G shifts by kT ln(c1/c0) per molecule
        th = thermo_from_freqs(water(), WATER_FREQS_CM)
        kT = RigidRotor.thermal_energy(T)
        dG = th.free_energy(T, StandardState(molar=1.)) - th.free_energy(T, StandardState(pressure=BAR))
        assert_allclose(dG, kT * np.log(StandardState(molar=1.).get_number_density() / c0), rtol=1e-10)

    def test_from_molecule_hessian(self):
        mol = Molecule.from_string('O', 'smi').optimize(evaluator='rdkit')
        E, g, H = mol.calculate_energy(evaluator='rdkit', order=2)
        th = IdealGasThermochemistry.from_molecule(mol, energy=E, hessian=H, gradient=g)
        self.assertEqual(len(th.frequencies), 3)
        assert_allclose(th.mass, np.sum(mol.masses) * UnitsData.convert("AtomicMassUnits", "ElectronMass"), rtol=1e-12)
        assert_allclose(th.frequencies, hand_frequencies(mol, H), rtol=1e-6)
        diag = th.diagnostics()
        self.assertLess(diag['max_gradient'], 1e-6)
        self.assertLess(diag['largest_discarded_frequency_cm'], 1e-2)
        self.assertEqual(diag['point_group'], 'C2v')
        # the same through precomputed normal modes
        modes = mol.get_normal_modes(potential_derivatives=[g, H], use_internals=False)
        th2 = IdealGasThermochemistry.from_normal_modes(mol, modes, energy=E)
        assert_allclose(th2.frequencies, th.frequencies, rtol=1e-8)

    def test_asymmetric_hessian_normal_modes(self):
        # finite-difference Hessians are not exactly symmetric; the normal modes must not pick up
        # spurious low-frequency modes from the antisymmetric part
        mol = water()
        v = _vib_basis(mol)  # orthonormal mass-weighted vibrational basis
        sq = np.repeat(np.sqrt(np.asarray(mol.atomic_masses)), 3)
        H = (v @ np.diag((WATER_FREQS_CM * CM) ** 2) @ v.T) * sq[:, None] * sq[None, :]
        noise = np.random.default_rng(7).normal(size=H.shape) * 1e-4
        modes = mol.get_normal_modes(potential_derivatives=[np.zeros(9), H + noise - noise.T], use_internals=False)
        assert_allclose(modes.freqs / CM, WATER_FREQS_CM, rtol=1e-6)

    def test_from_molecule_linear(self):
        mol = Molecule.from_string('O=C=O', 'smi').optimize(evaluator='rdkit')
        th = IdealGasThermochemistry.from_molecule(mol, evaluator='rdkit')
        self.assertTrue(th.rotor.linear)
        self.assertEqual(len(th.frequencies), 4)  # 3N - 5
        self.assertEqual(th.symmetry_number, 2)

    def test_transition_state_rules(self):
        mol = Molecule.from_string('O', 'smi').optimize(evaluator='rdkit')
        E, g, H = mol.calculate_energy(evaluator='rdkit', order=2)
        h_ts = flip_modes(mol, H, [0])  # bend -> imaginary
        h_2 = flip_modes(mol, H, [0, 1])
        ts = IdealGasThermochemistry.from_molecule(mol, energy=E, hessian=h_ts, transition_state=True)
        ref = hand_frequencies(mol, H)
        self.assertEqual(len(ts.imaginary_frequencies), 1)
        assert_allclose(ts.imaginary_frequencies, [-ref[0]], rtol=1e-6)
        assert_allclose(ts.zero_point_energy, ref[1:].sum() / 2, rtol=1e-6)
        with self.assertRaises(ValueError):  # a minimum with an imaginary mode
            IdealGasThermochemistry.from_molecule(mol, energy=E, hessian=h_ts)
        with self.assertRaises(ValueError):  # a TS without one
            IdealGasThermochemistry.from_molecule(mol, energy=E, hessian=H, transition_state=True)
        with self.assertRaises(ValueError):  # a second-order saddle
            IdealGasThermochemistry.from_molecule(mol, energy=E, hessian=h_2, transition_state=True)
        two = IdealGasThermochemistry.from_molecule(mol, energy=E, hessian=h_2, transition_state=True, allow_imaginary=True)
        self.assertEqual(two.diagnostics()['imaginary_count'], 2)
        # a sub-wavenumber imaginary mode is kept, not discarded as a rotation
        tiny = flip_modes(mol, H, [0], scale=(.5 / ref[0] * CM) ** 2)
        soft = IdealGasThermochemistry.from_molecule(mol, energy=E, hessian=tiny, transition_state=True)
        assert_allclose(soft.imaginary_frequencies / CM, [-.5], rtol=1e-3)

    def test_symmetry_numbers(self):
        expected = {'O': (2, False), 'N': (3, False), 'C': (12, False), 'C=C': (4, False),
                    'c1ccccc1': (12, False), 'C1=CC=CC1': (2, False), 'O=C=O': (2, False),
                    'C#N': (1, False), 'C=C=C': (4, False), 'CC': (6, False), 'OO': (2, True),
                    'FC(Cl)Br': (1, True)}
        for smi, (sigma, chiral) in expected.items():
            with self.subTest(smiles=smi):
                mol = Molecule.from_string(smi, 'smi').optimize(evaluator='rdkit')
                th = IdealGasThermochemistry.from_molecule(mol, evaluator='rdkit')
                self.assertEqual(th.symmetry_number, sigma)
                self.assertEqual(th.rotor.chiral, chiral)
                self.assertEqual(th.chiral_isomer_weight, 2 if chiral else 1)
                kT = RigidRotor.thermal_energy(T)
                unweighted = IdealGasThermochemistry.from_molecule(mol, evaluator='rdkit',
                                                                   include_chiral_isomer_weighting=False)
                self.assertEqual(unweighted.chiral_isomer_weight, 1)
                assert_allclose(unweighted.free_energy(T) - th.free_energy(T), kT * np.log(th.chiral_isomer_weight), atol=1e-12)
        # overrides
        mol = Molecule.from_string('O', 'smi').optimize(evaluator='rdkit')
        th = IdealGasThermochemistry.from_molecule(mol, evaluator='rdkit', symmetry_number=1, chiral=True)
        self.assertEqual(th.chiral_isomer_weight, 2)
        self.assertEqual(th.symmetry_number, 1)

    def test_electronic_degeneracy(self):
        mol = water()
        singlet = thermo_from_freqs(mol, WATER_FREQS_CM)
        triplet = thermo_from_freqs(mol, WATER_FREQS_CM, electronic_degeneracy=3)
        kT = RigidRotor.thermal_energy(T)
        assert_allclose(singlet.free_energy(T) - triplet.free_energy(T), kT * np.log(3), rtol=1e-10)
        assert_allclose(triplet.enthalpy(T), singlet.enthalpy(T), rtol=1e-12)

    def test_unimolecular_eyring(self):
        mol = water()
        dE = 20 / 627.509474  # 20 kcal/mol
        r = thermo_from_freqs(mol, WATER_FREQS_CM, energy=-76.)
        ts = thermo_from_freqs(mol, np.concatenate([[-1200.], WATER_FREQS_CM]), energy=-76. + dE, transition_state=True)
        ln_k = tst_ln_rate([r], ts, T)
        ln_k_si = np.log(sc.k * T / sc.h) - dE * HARTREE_J / (sc.k * T)  # s^-1
        assert_allclose(ln_k, ln_k_si + np.log(AU_TIME_S), rtol=1e-9)
        # a chiral TS with a distinct mirror image doubles the rate
        ts2 = thermo_from_freqs(mol, np.concatenate([[-1200.], WATER_FREQS_CM]), energy=-76. + dE,
                                transition_state=True, chiral=True)
        assert_allclose(tst_ln_rate(r, ts2, T) - ln_k, np.log(2), rtol=1e-10)
        assert_allclose(tst_ln_rate(r, ts, T, transmission=.5) - ln_k, np.log(.5), rtol=1e-10)

    def test_bimolecular_standard_state_independence(self):
        h2o = thermo_from_freqs(water(), WATER_FREQS_CM, energy=-76.)
        ar = IdealGasThermochemistry.from_molecule(Molecule(['Ar'], [[0., 0., 0.]]), energy=-527.)
        cplx = Molecule(['O', 'H', 'H', 'Ar'], np.concatenate([water().coords, [[0, 0, 6.]]]))
        ts = thermo_from_freqs(cplx, [-80., 40., 60., 1590., 3650., 3750.], energy=-603. + .01, transition_state=True)
        lnks = [tst_ln_rate([h2o, ar], ts, T, ss) for ss in
                (StandardState(pressure=BAR), StandardState(molar=1.), StandardState(number_density=1.),
                 StandardState(number_density=1e-9))]
        assert_allclose(lnks, lnks[0], atol=1e-8)  # round-off from the ~600 Hartree energies
        with self.assertRaises(ValueError):
            tst_ln_rate([h2o, ar], h2o, T)


class QuasiRRHOTests(unittest.TestCase):

    @staticmethod
    def si_mode_entropy(freq_cm, T, cutoff=100., alpha=4., b_av=1e-44):
        """Grimme's interpolated entropy of one mode, in J/K"""
        nu = sc.c * 100 * freq_cm
        x = sc.h * nu / (sc.k * T)
        s_ho = sc.k * (x / np.expm1(x) - np.log(1 - np.exp(-x)))
        mu = sc.h / (8 * np.pi ** 2 * nu)
        mu_eff = mu * b_av / (mu + b_av)
        s_fr = sc.k * (.5 + np.log(np.sqrt(8 * np.pi ** 3 * mu_eff * sc.k * T / sc.h ** 2)))
        w = 1 / (1 + (cutoff / freq_cm) ** alpha)
        return w * s_ho + (1 - w) * s_fr, s_ho, s_fr

    def test_against_si(self):
        freqs = np.array([5., 20., 50., 100., 200., 1000.])
        mol = water()  # only the rotor is borrowed; the frequencies are arbitrary
        th = IdealGasThermochemistry(0., np.sum(mol.atomic_masses), RigidRotor.from_molecule(mol), freqs * CM,
                                     quasi_rrho=True)
        S = th.terms(T)['vibrational']['entropy'] * HARTREE_J
        assert_allclose(S, sum(self.si_mode_entropy(f, T)[0] for f in freqs), rtol=1e-7)
        th2 = IdealGasThermochemistry(0., np.sum(mol.atomic_masses), RigidRotor.from_molecule(mol), freqs * CM,
                                      quasi_rrho=dict(cutoff=50., alpha=3., average_moment=2e-44))
        S2 = th2.terms(T)['vibrational']['entropy'] * HARTREE_J
        assert_allclose(S2, sum(self.si_mode_entropy(f, T, 50., 3., 2e-44)[0] for f in freqs), rtol=1e-7)

    def test_limits(self):
        mol = water()
        rotor = RigidRotor.from_molecule(mol)
        mass = np.sum(mol.atomic_masses)
        # far above the cutoff: RRHO
        high = np.array([1500., 2500., 3500.]) * CM
        rrho = IdealGasThermochemistry(0., mass, rotor, high)
        q = IdealGasThermochemistry(0., mass, rotor, high, quasi_rrho=True)
        assert_allclose(q.entropy(T), rrho.entropy(T), rtol=1e-6)
        # far below: the free-rotor entropy, which stays finite as the frequency vanishes (with
        # mu' -> B_av), while the harmonic entropy diverges
        for f in (1e-2, 1e-4):
            low = IdealGasThermochemistry(0., mass, rotor, [f * CM], quasi_rrho=True)
            S = low.terms(T)['vibrational']['entropy'] * HARTREE_J
            _, s_ho, s_fr = self.si_mode_entropy(f, T)
            assert_allclose(S, s_fr, rtol=1e-6)
            self.assertLess(S, s_ho)
        s_limit = sc.k * (.5 + np.log(np.sqrt(8 * np.pi ** 3 * 1e-44 * sc.k * T / sc.h ** 2)))
        low = IdealGasThermochemistry(0., mass, rotor, [1e-6 * CM], quasi_rrho=True)
        assert_allclose(low.terms(T)['vibrational']['entropy'] * HARTREE_J, s_limit, rtol=1e-5)
        # only the entropy changes
        mixed = np.array([30., 80., 1600.]) * CM
        a = IdealGasThermochemistry(0., mass, rotor, mixed)
        b = IdealGasThermochemistry(0., mass, rotor, mixed, quasi_rrho=True)
        assert_allclose(b.enthalpy(T), a.enthalpy(T), rtol=1e-12)
        assert_allclose(b.zero_point_energy, a.zero_point_energy, rtol=1e-12)
        self.assertLess(b.entropy(T), a.entropy(T))
        tot = b.terms(T)['total']
        kT = RigidRotor.thermal_energy(T)
        assert_allclose(tot['free_energy'], b.energy - kT * tot['ln_q'], atol=1e-12)

    def test_options(self):
        self.assertIsNone(GrimmeQuasiRRHO.coerce(False))
        self.assertIsNone(GrimmeQuasiRRHO.coerce(None))
        self.assertEqual(GrimmeQuasiRRHO.coerce(True).cutoff, 100.)
        self.assertEqual(GrimmeQuasiRRHO.coerce(dict(cutoff=50.)).cutoff, 50.)
        with self.assertRaises(ValueError):
            GrimmeQuasiRRHO(alpha=0)


class EnsembleTests(unittest.TestCase):

    def test_identical_conformers(self):
        kT = RigidRotor.thermal_energy(T)
        G = conformer_ensemble_free_energy([-100., -100.], T)
        assert_allclose(G, -100. - kT * np.log(2), rtol=1e-14)
        assert_allclose(conformer_ensemble_free_energy([-100.], T, degeneracies=[2]), G, rtol=1e-14)
        G, p = conformer_ensemble_free_energy([-100., -100. + kT * np.log(3)], T, return_populations=True)
        assert_allclose(p, [.75, .25], rtol=1e-9)  # round-off from -100 + kT ln 3
        assert_allclose(G, -100. - kT * np.log(4 / 3), rtol=1e-12)
        with self.assertRaises(ValueError):
            conformer_ensemble_free_energy([-1., -2.], T, degeneracies=[1, 0])

    def test_thermochemistry_members(self):
        a = thermo_from_freqs(water(), WATER_FREQS_CM, energy=-76.)
        b = thermo_from_freqs(water(), WATER_FREQS_CM * .9, energy=-76.001)
        ss = StandardState(molar=1.)
        G = conformer_ensemble_free_energy([a, b], T, ss)
        ref = conformer_ensemble_free_energy([a.free_energy(T, ss), b.free_energy(T, ss)], T)
        assert_allclose(G, ref, rtol=1e-14)
        self.assertLess(G, min(a.free_energy(T, ss), b.free_energy(T, ss)))


class TransitionStateSymmetryTests(unittest.TestCase):

    def test_real_ts_symmetry(self):
        import warnings
        expected = {'butadiene+ethylene': ('C2', 2, True), 'cyclopentadiene_dimerization_endo': ('C1', 1, True)}
        for key, (name, sigma, chiral) in expected.items():
            with self.subTest(ts=key):
                mol = ts_molecule(key)
                with warnings.catch_warnings():
                    warnings.simplefilter('error')  # no near-symmetry warning
                    ts = IdealGasThermochemistry.from_molecule(mol, energy=0., hessian=model_ts_hessian(mol),
                                                               transition_state=True)
                self.assertEqual(ts.point_group.name, name)
                self.assertEqual(ts.symmetry_number, sigma)
                self.assertEqual(ts.chiral, chiral)
                self.assertEqual(len(ts.imaginary_frequencies), 1)

    def test_near_symmetric_ts(self):
        # the UMA endo cyclopentadiene + ethylene TS is Cs to ~0.05 Bohr: C1 (chiral) at the default
        # tolerance, which would double its rate, so a warning is raised
        mol = ts_molecule('cyclopentadiene+ethylene')
        H = model_ts_hessian(mol)
        with self.assertWarns(UserWarning):
            strict = IdealGasThermochemistry.from_molecule(mol, energy=0., hessian=H, transition_state=True)
        self.assertEqual(strict.point_group.name, 'C1')
        self.assertTrue(strict.chiral)
        self.assertEqual(strict.diagnostics()['loose_point_group'], 'Cs')
        loose = IdealGasThermochemistry.from_molecule(mol, energy=0., hessian=H, transition_state=True,
                                                      point_group_tolerances=dict(tol=.1, grouping_tol=.1))
        self.assertEqual(loose.point_group.name, 'Cs')
        self.assertFalse(loose.chiral)
        kT = RigidRotor.thermal_energy(T)
        assert_allclose(loose.free_energy(T) - strict.free_energy(T), kT * np.log(2), rtol=1e-8)
        IdealGasThermochemistry.from_molecule(mol, energy=0., hessian=H, transition_state=True,
                                              symmetry_check_tolerance=False)  # check disabled


class ReactionThermochemistryTests(unittest.TestCase):

    def test_reaction_species(self):
        r = Reaction.from_smiles('C=CC=C.C=C>>C1=CCCCC1', energy_evaluator='rdkit')
        reactants = r.get_reactant_thermochemistry(optimize=True)
        products = r.get_product_thermochemistry(optimize=True)
        self.assertEqual([t.label for t in reactants], ['reactant 0', 'reactant 1'])
        self.assertEqual([(t.point_group.name, t.symmetry_number, t.chiral) for t in reactants],
                         [('C2h', 2, False), ('D2h', 4, False)])
        self.assertEqual((products[0].point_group.name, products[0].symmetry_number, products[0].chiral),
                         ('C2', 2, True))  # half-chair cyclohexene
        for t in reactants + products:
            self.assertFalse(t.transition_state)
            self.assertEqual(len(t.imaginary_frequencies), 0)
        # the same as building the thermochemistry directly from the optimized molecule
        mol = r.reactants[1].optimize(evaluator='rdkit')
        direct = IdealGasThermochemistry.from_molecule(mol, evaluator='rdkit')
        assert_allclose(reactants[1].free_energy(T), direct.free_energy(T), rtol=1e-10)
        assert_allclose(reactants[1].frequencies, direct.frequencies, rtol=1e-8)

    def test_reaction_transition_state(self):
        r = Reaction.from_smiles('C=CC=C.C=C>>C1=CCCCC1', energy_evaluator='rdkit')
        reactants = r.get_reactant_thermochemistry(optimize=True)
        ts_mol = ts_molecule('butadiene+ethylene')
        e_ts = sum(t.energy for t in reactants) + .04
        ts = r.get_transition_state_thermochemistry(ts_mol, energy=e_ts, hessian=model_ts_hessian(ts_mol))
        self.assertTrue(ts.transition_state)
        self.assertEqual(ts.label, 'transition state')
        self.assertEqual(len(ts.imaginary_frequencies), 1)
        lnks = [tst_ln_rate(reactants, ts, T, ss) for ss in (StandardState(), StandardState(molar=1.))]
        assert_allclose(lnks[0], lnks[1], atol=1e-8)
        with self.assertRaises(ValueError):  # a minimum is not a transition state
            r.get_transition_state_thermochemistry(r.reactants[1].optimize(evaluator='rdkit'))


def hand_frequencies(mol, hessian):
    """Independent harmonic analysis: mass-weight, project translations/rotations, diagonalize"""
    w, _ = _hand_eig(mol, hessian)
    return np.sort(np.sign(w) * np.sqrt(np.abs(w)))


def _vib_projector(mol):
    """Projector onto the mass-weighted vibrational subspace, and its rank"""
    m = np.asarray(mol.atomic_masses)
    c = np.asarray(mol.coords)
    c = c - (m[:, None] * c).sum(0) / m.sum()
    basis = []
    for k in range(3):
        v = np.zeros_like(c); v[:, k] = np.sqrt(m); basis.append(v.ravel())
        e = np.zeros(3); e[k] = 1
        basis.append((np.cross(e, c) * np.sqrt(m)[:, None]).ravel())
    q, r = np.linalg.qr(np.array(basis).T)
    q = q[:, np.abs(np.diag(r)) > 1e-8 * np.abs(np.diag(r)).max()]
    return np.eye(len(m) * 3) - q @ q.T, len(m) * 3 - q.shape[1]


def _vib_basis(mol):
    p, n_vib = _vib_projector(mol)
    w, v = np.linalg.eigh(p)
    return v[:, -n_vib:]


def _hand_eig(mol, hessian):
    inv = np.repeat(1 / np.sqrt(np.asarray(mol.atomic_masses)), 3)
    hm = .5 * (hessian + hessian.T) * inv[:, None] * inv[None, :]
    p, n_vib = _vib_projector(mol)
    w, v = np.linalg.eigh(p @ hm @ p)
    keep = np.argsort(np.abs(w))[len(w) - n_vib:]
    keep = keep[np.argsort(w[keep])]
    return w[keep], v[:, keep]


def flip_modes(mol, hessian, which, scale=1.):
    """Cartesian Hessian with the given (ascending) vibrational eigenvalues made negative and scaled"""
    w, v = _hand_eig(mol, hessian)
    w = w.copy()
    w[which] = -scale * w[which]
    sq = np.repeat(np.sqrt(np.asarray(mol.atomic_masses)), 3)
    hm = v @ np.diag(w) @ v.T
    return hm * sq[:, None] * sq[None, :]


if __name__ == '__main__':
    unittest.main()
