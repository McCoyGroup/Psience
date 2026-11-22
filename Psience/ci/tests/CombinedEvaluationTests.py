"""One evaluator call for energy and gradient where optimizers need both (batched-order evaluators)."""
import unittest
from unittest import mock

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from Psience.Molecools import Molecule
from Psience.Molecools.Evaluator import PotentialFunctionEnergyEvaluator
from Psience.Reactions import IRCProfileGenerator


def batched_bond_potential(calls):
    """A double-well H-He stretch returning every order up to `order` from one call, like the
    electronic-structure backends (`batched_orders=True`); `calls` records the requested orders."""
    def evaluate(coords, order=0):
        calls.append(order)
        delta = coords[..., 1, :] - coords[..., 0, :]
        radius = np.linalg.norm(delta, axis=-1)
        unit = delta / radius[..., None]
        stretch = radius - 2
        terms = [(stretch ** 2 - 1) ** 2]
        if order >= 1:
            first = 4 * stretch * (stretch ** 2 - 1)
            grad = first[..., None] * unit
            terms.append(np.concatenate([-grad, grad], axis=-1))
        if order >= 2:
            first = 4 * stretch * (stretch ** 2 - 1)
            second = 12 * stretch ** 2 - 4
            block = ((second - first / radius)[..., None, None] * unit[..., :, None] * unit[..., None, :]
                     + (first / radius)[..., None, None] * np.eye(3))
            terms.append(np.concatenate([np.concatenate([block, -block], axis=-1),
                                         np.concatenate([-block, block], axis=-1)], axis=-2))
        return terms
    return evaluate


def molecule(calls, distance=2.):
    return Molecule(
        ['H', 'He'], [[-distance / 2, 0., 0.], [distance / 2, 0., 0.]],
        masses=[1., 4.], bonds=[[0, 1, 1]], guess_bonds=False,
        energy_evaluator=dict(
            potential_function=batched_bond_potential(calls), batched_orders=True,
            distance_units='BohrRadius', property_units='Hartrees',
            analytic_derivative_order=2, reembed_cartesians=False
        )
    )


class CombinedEvaluationTests(unittest.TestCase):

    def test_minimizer_func_and_jacobian(self):
        calls = []
        ev = PotentialFunctionEnergyEvaluator(batched_bond_potential(calls), batched_orders=True,
                                              analytic_derivative_order=2)
        crd = np.array([-1.3, .1, 0., 1.2, 0., .2])
        fj = ev.minimizer_func_and_jacobian()
        value, grad = fj(crd, None)
        self.assertEqual(calls, [1])
        assert_array_equal(value, ev.minimizer_func()(crd, None))
        assert_array_equal(grad, ev.minimizer_jacobian()(crd, None))

    def test_unbatched_evaluators_have_no_combined_function(self):
        ev = PotentialFunctionEnergyEvaluator(lambda c, order=0: None, analytic_derivative_order=2)
        self.assertIsNone(ev.minimizer_func_and_jacobian())
        ev = PotentialFunctionEnergyEvaluator(lambda c, order=0: None, batched_orders=True,
                                              analytic_derivative_order=0)
        self.assertIsNone(ev.minimizer_func_and_jacobian())

    def separate_value_and_gradient(self):
        """IRCProfileGenerator._value_and_gradient as two evaluator calls (the previous behaviour)"""
        def factory(gen, energy_evaluator):
            value, gradient = gen._derivative(energy_evaluator, 0), gen._derivative(energy_evaluator, 1)
            return lambda coords, mask: (value(coords, mask), gradient(coords, mask))
        return mock.patch.object(IRCProfileGenerator, '_value_and_gradient', factory)

    def test_irc_path_unchanged_with_fewer_calls(self):
        runs = {}
        for combined in (True, False):
            calls = []
            gen = IRCProfileGenerator(molecule(calls))
            if combined:
                images, info = gen.generate(return_info=True, tol=1e-5, logger=False)
            else:
                with self.separate_value_and_gradient():
                    images, info = gen.generate(return_info=True, tol=1e-5, logger=False)
            runs[combined] = (np.array([i.coords for i in images]), info, list(calls))
        (a, ia, ca), (b, ib, cb) = runs[True], runs[False]
        self.assertTrue(ia['converged'] and ib['converged'])
        assert_allclose(a, b, rtol=0, atol=1e-12)
        # every gradient call became a combined one (the backend returns the energy with the
        # gradient), and the energies the GS2 steps need at those points need no extra calls
        self.assertEqual(ca.count(1), cb.count(1))
        self.assertLess(ca.count(0), cb.count(0) // 2)

    def test_native_optimizer_uses_one_call_per_point(self):
        runs = {}
        for combined in (True, False):
            calls = []
            mol = molecule(calls, distance=2.6)
            if combined:
                opt = mol.optimize(max_iterations=100, method='quasi-newton')
            else:
                with mock.patch.object(PotentialFunctionEnergyEvaluator, 'minimizer_func_and_jacobian',
                                       return_value=None):
                    opt = mol.optimize(max_iterations=100, method='quasi-newton')
            runs[combined] = (np.asarray(opt.coords), list(calls))
        (a, ca), (b, cb) = runs[True], runs[False]
        assert_allclose(a, b, rtol=0, atol=1e-12)
        self.assertLess(len(ca), len(cb))
        assert_allclose(np.linalg.norm(a[1] - a[0]), 3., atol=1e-4)


if __name__ == "__main__":
    unittest.main()
