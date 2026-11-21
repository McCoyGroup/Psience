"""
Rigid rotors (`Psience.Roto`): classification, rotational constants, symmetry numbers, and the
classical partition function against SI expressions. Run only this file.
"""
import unittest

import numpy as np
import scipy.constants as sc
from numpy.testing import assert_allclose

from McUtils.Data import UnitsData
from McUtils.Symmetry import RotorTypes
from Psience.Molecools import Molecule
from Psience.Roto import RigidRotor

ANG = 1 / 0.529177210903
AMU_A2 = UnitsData.convert("AtomicMassUnits", "ElectronMass") * ANG ** 2  # amu Å^2 -> m_e Bohr^2


class RotoTests(unittest.TestCase):

    def test_classification(self):
        expected = {'O': RotorTypes.Asymmetric, 'N': RotorTypes.Oblate, 'CF': RotorTypes.Prolate,
                    'C': RotorTypes.Spherical, 'O=C=O': RotorTypes.Linear}
        for smi, kind in expected.items():
            with self.subTest(smiles=smi):
                mol = Molecule.from_string(smi, 'smi').optimize(evaluator='rdkit')
                self.assertEqual(RigidRotor.from_molecule(mol).rotor_type, kind)
        ar = RigidRotor.from_molecule(Molecule(['Ar'], [[0., 0., 0.]]))
        self.assertTrue(ar.atom)
        self.assertEqual(ar.degrees_of_freedom, 0)
        self.assertEqual(ar.partition_function(300.), 0.)
        self.assertIsNone(ar.point_group)

    def test_rotational_constants(self):
        r = RigidRotor([3., 1., 2.])
        assert_allclose(r.moments, [1., 2., 3.])
        assert_allclose(r.rotational_constants, [.5, .25, 1 / 6])
        # water, in cm^-1, from I = 0.6, 1.2, 1.8 amu Å^2 (B = h / (8 π² c I))
        I = np.array([.6, 1.2, 1.8])
        r = RigidRotor(I * AMU_A2)
        B_si = sc.h / (8 * np.pi ** 2 * sc.c * 100 * I * sc.m_u * 1e-20)
        assert_allclose(r.rotational_constants * UnitsData.hartrees_to_wavenumbers, np.sort(B_si)[::-1], rtol=1e-7)
        lin = RigidRotor([0., 40., 40.])
        self.assertTrue(lin.linear)
        assert_allclose(lin.rotational_constants, [1 / 80])

    def test_partition_functions(self):
        T = 500.
        kT = sc.k * T
        I = np.array([.6, 1.2, 1.8])
        r = RigidRotor(I * AMU_A2, symmetry_number=2)
        I_si = I * sc.m_u * 1e-20
        q = np.sqrt(np.pi) / 2 * np.prod(np.sqrt(8 * np.pi ** 2 * I_si * kT / sc.h ** 2))
        assert_allclose(r.partition_function(T), np.log(q), rtol=1e-8)
        terms = r.thermo_terms(T)
        hartree = sc.physical_constants['Hartree energy'][0]
        assert_allclose(terms['energy'] * hartree, 1.5 * kT, rtol=1e-8)
        assert_allclose(terms['entropy'] * hartree, sc.k * (np.log(q) + 1.5), rtol=1e-8)
        lin = RigidRotor([0., 40. * AMU_A2, 40. * AMU_A2], symmetry_number=2)
        q_lin = 8 * np.pi ** 2 * 40 * sc.m_u * 1e-20 * kT / (2 * sc.h ** 2)
        assert_allclose(lin.partition_function(T), np.log(q_lin), rtol=1e-8)
        assert_allclose(lin.thermo_terms(T)['energy'] * hartree, kT, rtol=1e-8)

    def test_symmetry_number_sources(self):
        mol = Molecule.from_string('C', 'smi').optimize(evaluator='rdkit')
        r = RigidRotor.from_molecule(mol)
        self.assertEqual(r.symmetry_number, 12)
        self.assertEqual(r.point_group.name, 'Td')
        self.assertFalse(r.chiral)
        r = RigidRotor.from_molecule(mol, symmetry_number=1)  # explicit: no point group identified
        self.assertEqual(r.symmetry_number, 1)
        self.assertIsNone(r.point_group)
        self.assertIsNone(r.chiral)
        r = RigidRotor.from_molecule(mol, tol=1e-3)  # tolerances go to the point-group identifier
        self.assertEqual(r.symmetry_number, 12)
        with self.assertRaises(ValueError):
            RigidRotor([1., 2., 3.], symmetry_number=0)


if __name__ == '__main__':
    unittest.main()
