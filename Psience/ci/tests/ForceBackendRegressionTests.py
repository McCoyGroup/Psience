"""AIMNet graph setup and PySCF result contracts; no model downloads or SCF runs."""
import importlib.util
import inspect
import types
import unittest
from unittest import mock

import numpy as np
from Psience.ElectronicStructure import AIMNet2Backend, PySCFBackend


class _LegacyCalculator:
    """Small differentiable calculator fixture with the legacy preparation API."""
    device = 'cpu'

    def __init__(self):
        self._saved_for_grad = {}
        self.prepared_hessian = None
        self.external_calls = []

    def prepare_input(self, data):
        return data

    def set_grad_tensors(self, data, forces=False, stress=False, hessian=False):
        data['coord'].requires_grad_(bool(forces or hessian))
        self._saved_for_grad['coord'] = data['coord']
        return data

    def model(self, data):
        data['energy'] = data['coord'].square().sum()
        return data

    def get_derivatives(self, data, forces=False, hessian=False, **opts):
        import torch
        self.derivative_options = opts
        if forces or hessian:
            gradient, = torch.autograd.grad(data['energy'], data['coord'],
                                           create_graph=bool(hessian), retain_graph=True)
            data['forces'] = -gradient
            if hessian:
                rows = [torch.autograd.grad(g, data['coord'], retain_graph=True)[0].reshape(-1)
                        for g in gradient.reshape(-1)]
                data['hessian'] = torch.stack(rows)
        return data


class _ExternalCalculator(_LegacyCalculator):
    def prepare_input(self, data, *, hessian=False):
        self.prepared_hessian = hessian
        return data

    def _run_external_modules(self, data, *, forces=False, stress=False, hessian=False):
        self.external_calls.append(dict(forces=forces, stress=stress, hessian=hessian))
        data['energy'] = data['energy'] + 1.5 * data['coord'].square().sum()
        return data, self


@unittest.skipUnless(importlib.util.find_spec('torch'), 'needs torch')
class AIMNetForceBackendRegressionTests(unittest.TestCase):
    coords = np.array([[[.1, -.2, .3], [1.2, .4, -.1]]])

    def evaluate(self, calculator, order, **opts):
        with mock.patch.object(AIMNet2Backend, 'setup_model', return_value=calculator):
            backend = AIMNet2Backend(['H', 'H'], model=calculator, multiplicity=1)
        return backend.prep_eval(self.coords, order, **opts)[2]

    def test_external_energy_gradient_and_hessian(self):
        for order in (0, 1, 2):
            with self.subTest(order=order):
                calculator = _ExternalCalculator()
                data = self.evaluate(calculator, order)
                self.assertIs(calculator.prepared_hessian, order == 2)
                self.assertEqual(calculator.external_calls, [dict(
                    forces=order > 0, stress=False, hessian=order == 2)])
                self.assertIs(calculator.derivative_options['coulomb_terms'], calculator)
                self.assertAlmostEqual(float(data['energy'].detach()),
                                       2.5 * np.sum(self.coords ** 2), places=5)
                if order > 0:
                    np.testing.assert_allclose(data['forces'].detach().numpy(),
                                               -5 * self.coords.reshape(-1, 3), atol=1e-6)
                if order == 2:
                    np.testing.assert_allclose(data['hessian'].detach().numpy(), 5 * np.eye(6))

    def test_retained_energy_graph_requests_external_second_derivatives(self):
        import torch
        calculator = _ExternalCalculator()
        data = self.evaluate(calculator, 0, keep_graph=True)
        self.assertIs(calculator.prepared_hessian, True)
        self.assertEqual(calculator.external_calls, [dict(forces=True, stress=False, hessian=True)])
        gradient, = torch.autograd.grad(data['energy'], data['coord'], create_graph=True)
        diagonal = [torch.autograd.grad(g, data['coord'], retain_graph=True)[0].reshape(-1)[i]
                    for i, g in enumerate(gradient.reshape(-1))]
        np.testing.assert_allclose(torch.stack(diagonal).detach().numpy(), 5.)

    def test_legacy_calculator_keeps_its_original_preparation_signature(self):
        data = self.evaluate(_LegacyCalculator(), 2)
        np.testing.assert_allclose(data['hessian'].detach().numpy(), 2 * np.eye(6))


class PySCFForceBackendRegressionTests(unittest.TestCase):
    def backend(self, **kw):
        return PySCFBackend(['H', 'H'], level_of_theory='hf', basis_set='sto-3g',
                            multiplicity=1, **kw)

    def test_molecule_uses_bohr_and_two_s_spin(self):
        backend = self.backend(molecule_options={'verbose': 0})
        module = inspect.getmodule(PySCFBackend)

        class Mole:
            def __init__(self, **kw):
                self.__dict__.update(kw)

            def build(self):
                return self

        coords = np.array([[0., 0., 0.], [1.4, .1, -.2]])
        with mock.patch.object(module, 'import_or_explain', return_value=types.SimpleNamespace(Mole=Mole)):
            molecule = backend.get_molecule(coords)
        self.assertEqual(molecule.unit, 'Bohr')
        self.assertEqual(molecule.spin, 0)
        np.testing.assert_allclose([p for _, p in molecule.atom], coords)

    def test_numerical_results_hessian_layout_and_batch_shapes(self):
        backend = self.backend(analytic_hessian=True)
        hessian = np.diag(np.arange(1., 7.)) + .1

        def calculation(coords, **opts):
            x = coords.reshape(-1)
            return types.SimpleNamespace(
                e_tot=float(x @ hessian @ x / 2),
                nuc_grad_method=lambda: types.SimpleNamespace(kernel=lambda: (hessian @ x).reshape(2, 3)),
                Hessian=lambda: types.SimpleNamespace(kernel=lambda: hessian.reshape(2, 3, 2, 3).transpose(0, 2, 1, 3)))

        coords = np.arange(12., dtype=float).reshape(2, 2, 3) / 10
        self.assertEqual(backend.get_analytic_derivative_order('energy'), 2)
        with mock.patch.object(backend, 'run_calculation', side_effect=calculation):
            shaped = backend.evaluate_property(coords, 'energy', 2)
            flat = backend.evaluate_property(coords.reshape(2, 6), 'energy', 2)
        for a, b in zip(shaped, flat):
            np.testing.assert_array_equal(a, b)
        self.assertEqual([a.shape for a in shaped], [(2,), (2, 6), (2, 6, 6)])
        np.testing.assert_allclose(shaped[1], coords.reshape(2, 6) @ hessian)
        np.testing.assert_allclose(shaped[2], np.broadcast_to(hessian, (2, 6, 6)))

    def test_failed_scf_is_rejected(self):
        backend = self.backend(soscf_fallback=False)
        calc = types.SimpleNamespace(converged=False, kernel=mock.Mock())
        with self.assertRaisesRegex(RuntimeError, 'did not converge'):
            backend._converge(calc)


if __name__ == '__main__':
    unittest.main()
