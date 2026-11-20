"""Hessian resolution for ASE-calculator backends.

Stub calculators share one harmonic surface, E = x.K.x / 2 in eV and Angstrom, and
differ only in how (or whether) they expose its Hessian: a `get_hessian` method (MACE),
a committee list (MACE with several models), a `'hessian'` property (FAIRChem/UMA with
Hessian prediction on), a custom method name, or nothing (Orb, UMA by default), where
the evaluator must finite-difference the forces. Run only this file.
"""
import unittest

import numpy as np
from numpy.testing import assert_allclose
from ase.calculators.calculator import Calculator, all_changes

from McUtils.ExternalPrograms import ASEMolecule
from Psience.Molecools import Molecule
from Psience.ElectronicStructure import ASECalculatorBackend

ATOMS = ['O', 'H', 'H']
COORDS = np.array([[0., 0., 0.117], [0., 0.757, -0.467], [0., -0.757, -0.467]])  # Angstrom
NCOORD = 3 * len(ATOMS)
_rng = np.random.default_rng(1729)
_a = _rng.normal(size=(NCOORD, NCOORD))
K = _a @ _a.T / NCOORD + np.eye(NCOORD)  # eV / Angstrom^2


class HarmonicCalculator(Calculator):
    """Energy and forces only."""
    implemented_properties = ['energy', 'forces']

    def calculate(self, atoms=None, properties=('energy',), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        x = self.atoms.positions.reshape(-1)
        self.results['energy'] = .5 * x @ K @ x
        self.results['forces'] = -(K @ x).reshape(-1, 3)


class MethodCalculator(HarmonicCalculator):
    def get_hessian(self, atoms=None):
        return K.reshape(len(ATOMS), 3, len(ATOMS), 3)


class CommitteeCalculator(HarmonicCalculator):
    def get_hessian(self, atoms=None):
        return [.9 * K, 1.1 * K]


class PropertyCalculator(HarmonicCalculator):
    implemented_properties = ['energy', 'forces', 'hessian']

    def calculate(self, atoms=None, properties=('energy',), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.results['hessian'] = K.copy()


class CustomCalculator(HarmonicCalculator):
    def second_derivatives(self, atoms):
        return K


class ResolveHessianFunctionTests(unittest.TestCase):

    def test_defaults(self):
        self.assertIsNotNone(ASEMolecule.resolve_hessian_function(MethodCalculator()))
        self.assertIsNotNone(ASEMolecule.resolve_hessian_function(PropertyCalculator()))
        self.assertIsNone(ASEMolecule.resolve_hessian_function(HarmonicCalculator()))
        self.assertIsNone(ASEMolecule.resolve_hessian_function(CustomCalculator()))

    def test_explicit(self):
        calc = CustomCalculator()
        self.assertIsNotNone(ASEMolecule.resolve_hessian_function(calc, 'second_derivatives'))
        self.assertIsNotNone(ASEMolecule.resolve_hessian_function(calc, ['get_hessian', 'second_derivatives']))
        self.assertIsNotNone(ASEMolecule.resolve_hessian_function(calc, lambda c, a: K))
        self.assertIsNone(ASEMolecule.resolve_hessian_function(MethodCalculator(), False))
        self.assertIsNone(ASEMolecule.resolve_hessian_function(calc, 'get_hessian'))

    def test_calculate_energy(self):
        cases = [
            (MethodCalculator(), None),
            (CommitteeCalculator(), None),
            (PropertyCalculator(), None),
            (CustomCalculator(), 'second_derivatives'),
            (HarmonicCalculator(), lambda calc, atoms: K),
        ]
        for calc, method in cases:
            with self.subTest(calc=type(calc).__name__):
                mol = ASEMolecule.from_coords(ATOMS, COORDS, calculator=calc)
                e, g, h = mol.calculate_energy(order=2, hessian_func_attr=method)
                assert_allclose(h, K, rtol=1e-12)
                assert_allclose(g, K @ COORDS.reshape(-1), rtol=1e-12)
                geoms = np.array([COORDS, 1.01 * COORDS])
                e, g, h = mol.calculate_energy(geoms, order=2, hessian_func_attr=method)
                self.assertEqual(h.shape, (2, NCOORD, NCOORD))

    def test_missing_hessian_raises(self):
        mol = ASEMolecule.from_coords(ATOMS, COORDS, calculator=HarmonicCalculator())
        with self.assertRaises(ValueError):
            mol.calculate_energy(order=2)


class ASEBackendHessianTests(unittest.TestCase):

    def test_analytic_order(self):
        cases = [
            (MethodCalculator(), {}, 2),
            (PropertyCalculator(), {}, 2),
            (HarmonicCalculator(), {}, 1),
            (CustomCalculator(), {}, 1),
            (CustomCalculator(), {'hessian_method': 'second_derivatives'}, 2),
            (MethodCalculator(), {'hessian_method': False}, 1),
        ]
        for calc, opts, order in cases:
            with self.subTest(calc=type(calc).__name__, opts=opts):
                backend = ASECalculatorBackend(ATOMS, calculator=calc, **opts)
                self.assertEqual(backend.get_analytic_derivative_order('energy'), order)

    def test_explicit_missing_method_raises(self):
        with self.assertRaises(ValueError):
            ASECalculatorBackend(ATOMS, calculator=HarmonicCalculator(), hessian_method='get_hessian')

    def test_evaluator_hessians_agree(self):
        """Analytic routes and the finite-difference fallback give the same Hessian."""
        mol = Molecule(ATOMS, COORDS, coord_units='Angstroms')
        cases = [
            (MethodCalculator(), {}),
            (CommitteeCalculator(), {}),
            (PropertyCalculator(), {}),
            (CustomCalculator(), {'hessian_method': 'second_derivatives'}),
            (HarmonicCalculator(), {}),  # finite differences of the forces
            (MethodCalculator(), {'hessian_method': False}),
        ]
        hessians = []
        for calc, opts in cases:
            with self.subTest(calc=type(calc).__name__, opts=opts):
                ev = mol.get_energy_evaluator('ase', calculator=calc, **opts)
                hessians.append(np.asarray(mol.calculate_energy(evaluator=ev, order=2)[2]))
        ref = hessians[0]
        self.assertEqual(ref.shape, (NCOORD, NCOORD))
        for h in hessians[1:]:
            assert_allclose(h, ref, rtol=1e-5, atol=1e-6 * np.abs(ref).max())


if __name__ == '__main__':
    unittest.main()
