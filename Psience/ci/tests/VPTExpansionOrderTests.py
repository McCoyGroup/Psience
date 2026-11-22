"""VPT expansion errors must explain input coverage before transformations."""
import inspect
from types import SimpleNamespace
import unittest

import numpy as np

from McUtils.Scaffolding import NullCheckpointer, NullLogger
from Psience.VPT2 import PotentialTerms, DipoleTerms


TERMS = inspect.getmodule(PotentialTerms)


class VPTExpansionOrderTests(unittest.TestCase):
    def potential(self, basis="mixed", allow_higher=False):
        # Canonicalized one-mode tensors keep the conversion independent of
        # molecular parsing and expensive coordinate Jacobians.
        potential = PotentialTerms.__new__(PotentialTerms)
        self.configure(potential)
        potential.freqs = np.ones(1)
        potential.allow_higher_potential_terms = allow_higher
        potential.grad_tolerance = potential.hessian_tolerance = potential.freq_tolerance = None
        potential._terms = None
        dimension = 1 if basis == "mode" else 2
        derivatives = [np.zeros((dimension,) * r) for r in range(1, 5)]
        if basis == "mixed":
            derivatives[2] = np.zeros((1, 2, 2))
            derivatives[3] = np.zeros((1, 1, 2, 2))
        for value, tensor in zip((0., 1., 3., 4.), derivatives):
            tensor[(0,) * tensor.ndim] = value
        potential.v_derivs = derivatives
        potential.mixed_derivs = basis == "mixed"
        return potential

    def configure(self, terms):
        terms.logger, terms.checkpointer = NullLogger(), NullCheckpointer()
        terms._modes = SimpleNamespace(coords_by_modes=np.array([[1., 0.]]))
        terms.internal_coordinates = None
        terms.direct_propagate_cartesians = terms.backpropagate_internals = False
        terms.mixed_derivative_handling_mode = TERMS.MixedDerivativeHandlingModes.Analytical
        terms.mixed_derivative_warning_threshold = -1
        terms.mixed_derivative_handle_zeros = False

    def dipole(self, basis="mixed"):
        dipole = DipoleTerms.__new__(DipoleTerms)
        self.configure(dipole)
        dipole._pretf_dim = 1
        dipole.mixed_derivs = basis == "mixed"
        dimension = 1 if basis == "mode" else 2
        dipole.derivs = [np.zeros((dimension,) * r + (3,)) for r in range(4)]
        if basis == "mixed":
            dipole.derivs[2] = np.ones((1, 2, 3))
            dipole.derivs[3] = np.ones((1, 1, 2, 3))
        return dipole

    def test_potential_missing_order_reports_input_limit_and_expansion_setting(self):
        for basis in ("mixed", "cartesian", "mode"):
            with self.subTest(basis=basis):
                potential = self.potential(basis)
                with self.assertRaises(TERMS.PerturbationTheoryException) as caught:
                    potential.get_terms(order=3)
                for text in ("Potential expansion order 3", "derivatives through order 5",
                             "stop at order 4", "expansion_order={'potential': 2}",
                             "retaining the requested perturbation order"):
                    self.assertIn(text, str(caught.exception))
                self.assertEqual(len(potential.v_derivs), 4)

    def test_lazy_potential_index_reports_missing_order(self):
        with self.assertRaisesRegex(TERMS.PerturbationTheoryException, "derivatives through order 5"):
            self.potential("mode")[3]

    def test_available_potential_orders_and_default_are_unchanged(self):
        for basis in ("mixed", "cartesian", "mode"):
            for order in (2, None):
                with self.subTest(basis=basis, order=order):
                    result = self.potential(basis).get_terms(order=order)
                    np.testing.assert_allclose([float(np.asarray(t).reshape(-1)[0]) for t in result],
                                               [1., 3., 4.])

    def test_explicit_higher_potential_option_preserves_zero_padding(self):
        for basis in ("mixed", "cartesian"):
            with self.subTest(basis=basis):
                result = self.potential(basis, allow_higher=True).get_terms(order=3)
                np.testing.assert_allclose([float(np.asarray(t).reshape(-1)[0]) for t in result[:4]],
                                           [1., 3., 4., 0.])

    def test_explicit_zero_fifth_potential_tensor_is_accepted(self):
        potential = self.potential("mode")
        potential.v_derivs.append(np.zeros((1,) * 5))
        self.assertEqual(len(potential.get_terms(order=3)), 4)

    def test_dipole_missing_order_reports_derivative_not_expansion_order(self):
        for basis in ("mixed", "cartesian", "mode"):
            with self.subTest(basis=basis):
                with self.assertRaises(TERMS.PerturbationTheoryException) as caught:
                    self.dipole(basis).get_terms(order=3)
                for text in ("Dipole expansion order 3", "derivatives through order 4",
                             "stop at order 3", "expansion_order={'dipole': 2}"):
                    self.assertIn(text, str(caught.exception))

    def test_available_mixed_dipole_orders_and_default_are_unchanged(self):
        for order in (2, None):
            with self.subTest(order=order):
                result = self.dipole().get_terms(order=order)
                self.assertEqual(len(result), 3)
                self.assertTrue(all(len(axis) == 4 for axis in result))

    def test_potential_and_dipole_offsets_are_distinct(self):
        potential, dipole = self.potential("mode"), self.dipole("mode")
        with self.assertRaisesRegex(TERMS.PerturbationTheoryException, "derivatives through order 6"):
            potential.get_terms(order=4)
        with self.assertRaisesRegex(TERMS.PerturbationTheoryException, "derivatives through order 5"):
            dipole.get_terms(order=4)
