"""
Convergence checks for molecular optimizations: per-Evaluator default checks,
Evaluator-owned unit conversion, and their use by the IRC, external optimizer back
ends and native optimizations.

  - ``EnergyEvaluator.default_convergence_check``: class attribute, a preset name / dict /
    ``ConvergenceCheck`` / callable. ``EnergyEvaluator`` sets ``'geometric_gau_verytight'``;
    subclasses (UMA, AIMNet2, MACE, xTB, PySCF, ...) override it independently.
  - ``EnergyEvaluator(..., convergence_check=...)``: per-instance override.
  - ``evaluator.get_convergence_check(convergence_check=None, has_energy=True)``: resolves
    call > instance > class and returns a ``ConvergenceCheck`` whose
    ``coordinate_transform`` converts the optimizer state to atomic units.
  - ``evaluator.convergence_state_transform()``: that conversion on its own. The
    optimizer works in ``distance_units`` with Hartree energies (``minimizer_jacobian()``
    of an eV/Angstrom function takes Angstrom and returns Hartree/Angstrom), so the
    transform multiplies gradients by Bohr->Angstrom and divides steps by it.

All thresholds are atomic units; ``ConvergenceCheck`` itself never converts.
"""
import inspect
import unittest

import numpy as np
from numpy.testing import assert_allclose

from McUtils.Numputils import ConvergenceCheck
from Psience.Molecools import Molecule

# the evaluator classes are not flat exports; locate their defining module from a public symbol
_evaluators = inspect.getmodule(inspect.getmodule(Molecule).EnergyEvaluator)
EnergyEvaluator = _evaluators.EnergyEvaluator
PotentialFunctionEnergyEvaluator = _evaluators.PotentialFunctionEnergyEvaluator
UMAEnergyEvaluator = _evaluators.UMAEnergyEvaluator
AIMNet2EnergyEvaluator = _evaluators.AIMNet2EnergyEvaluator

BOHR_IN_ANGSTROM = 0.529177210903
HARTREE_IN_EV = 27.211386245988

X0 = np.array([[0., 0., 0.], [1.0, 0., 0.]])
K = 2.0  # eV / Angstrom^2


def harmonic(coords, order=0, **kw):
    c = np.asarray(coords)
    d = c.reshape(c.shape[:-2] + (-1,)) - X0.reshape(-1)
    if order == 0:
        return K / 2 * np.sum(d ** 2, axis=-1)
    if order == 1:
        return K * d
    raise ValueError(order)


def thresholds(check):
    return {k: c["abs"] for k, c in check.criteria.items()}


class EvaluatorConvergenceTests(unittest.TestCase):

    def make(self, **kw):
        return PotentialFunctionEnergyEvaluator(harmonic, energy_units="ElectronVolts",
                                                distance_units="Angstroms", **kw)

    def test_base_default_is_geometric_gau_verytight(self):
        self.assertEqual(EnergyEvaluator.default_convergence_check, "geometric_gau_verytight")
        chk = self.make().get_convergence_check()
        self.assertEqual(thresholds(chk), thresholds(ConvergenceCheck.molecular_default()))

    def test_backend_defaults_are_independent(self):
        base = EnergyEvaluator.default_convergence_check
        aimnet = AIMNet2EnergyEvaluator.default_convergence_check

        class LooseUMA(UMAEnergyEvaluator):
            default_convergence_check = {"preset": "geometric_gau_verytight",
                                         "noise_floor": {"gradient": 1e-5, "factor": 3}}

        self.assertEqual(EnergyEvaluator.default_convergence_check, base)
        self.assertEqual(AIMNet2EnergyEvaluator.default_convergence_check, aimnet)
        self.assertEqual(UMAEnergyEvaluator.default_convergence_check,
                         UMAEnergyEvaluator.__dict__.get("default_convergence_check", base))
        self.assertIsNot(LooseUMA.default_convergence_check, UMAEnergyEvaluator.default_convergence_check)

    def test_precedence_call_over_instance_over_class(self):
        ev = self.make(convergence_check="gau_tight")
        self.assertEqual(thresholds(ev.get_convergence_check()),
                         thresholds(ConvergenceCheck.resolve("gau_tight")))
        self.assertEqual(thresholds(ev.get_convergence_check(convergence_check="qchem")),
                         thresholds(ConvergenceCheck.resolve("qchem")))
        self.assertEqual(thresholds(self.make().get_convergence_check()),
                         thresholds(ConvergenceCheck.molecular_default()))

    def test_no_energy_fallback(self):
        chk = self.make().get_convergence_check(has_energy=False)
        self.assertNotIn("energy_change", chk.criteria)
        with self.assertRaises(ValueError):
            self.make().get_convergence_check(convergence_check="qchem", has_energy=False)

    def test_state_is_converted_to_atomic_units(self):
        ev = self.make()
        start = X0 + np.array([[0.1, 0., 0.], [0., 0.05, 0.]])  # Angstrom
        g_working = ev.minimizer_jacobian()(start.reshape(1, -1), None)  # Hartree / Angstrom
        step_working = np.full((1, 6), 1e-3)  # Angstrom
        st = ev.convergence_state_transform()(dict(gradient=g_working, step=step_working))
        g_au = K * (start - X0).reshape(1, -1) / HARTREE_IN_EV * BOHR_IN_ANGSTROM  # Hartree / Bohr
        assert_allclose(st["gradient"], g_au, rtol=1e-10)
        assert_allclose(st["step"], step_working / BOHR_IN_ANGSTROM, rtol=1e-12)
        # and the resolved check carries the same transform
        chk = ev.get_convergence_check(convergence_check={"criteria": {"grad_max": 1.0}})
        rep = chk(dict(gradient=g_working, step=step_working))
        assert_allclose(rep.values["grad_max"], np.max(np.abs(g_au)), rtol=1e-10)

    def test_thresholds_are_never_rescaled(self):
        ev = self.make()
        chk = ev.get_convergence_check(convergence_check="gau_verytight")
        self.assertEqual(thresholds(chk), thresholds(ConvergenceCheck.resolve("gau_verytight")))


def _bond_molecule(convergence_check=None):
    """H-He double well in the bond length (minima at 1 and 3 Bohr, saddle at 2), atomic units."""
    from McUtils.Data import UnitsData

    def evaluate(coords, order=0):
        delta = coords[..., 1, :] - coords[..., 0, :]
        radius = np.linalg.norm(delta, axis=-1)
        unit = delta / radius[..., None]
        stretch = radius - 2
        if order == 0:
            return (stretch ** 2 - 1) ** 2
        first = 4 * stretch * (stretch ** 2 - 1)
        if order == 1:
            grad = first[..., None] * unit
            return np.concatenate([-grad, grad], axis=-1)
        second = 12 * stretch ** 2 - 4
        block = ((second - first / radius)[..., None, None] * unit[..., :, None] * unit[..., None, :]
                 + (first / radius)[..., None, None] * np.eye(3))
        return np.concatenate([np.concatenate([block, -block], axis=-1),
                               np.concatenate([-block, block], axis=-1)], axis=-2)

    evaluator = dict(potential_function=evaluate, distance_units='BohrRadius', property_units='Hartrees',
                     analytic_derivative_order=2, reembed_cartesians=False)
    if convergence_check is not None:
        evaluator['convergence_check'] = convergence_check
    return Molecule(['H', 'He'], [[-1., 0., 0.], [1., 0., 0.]], masses=[1., 4.], bonds=[[0, 1, 1]],
                    guess_bonds=False, energy_evaluator=evaluator)


class EvaluatorHookTests(unittest.TestCase):
    """Molecular optimizers take their convergence checks from the evaluator."""

    def irc(self, convergence_check=None, **opts):
        from Psience.Reactions import ProfileGenerator
        generator = ProfileGenerator.resolve(_bond_molecule(convergence_check), profile_generator='irc')
        return generator.generate(return_info=True, logger=False, **opts)

    def test_irc_endpoints_use_the_evaluator_check(self):
        images, info = self.irc()
        self.assertTrue(info['converged'])
        for branch in info['branches'].values():
            report = branch['convergence_report']
            self.assertEqual(set(report.thresholds), set(ConvergenceCheck.molecular_default().criteria))
            self.assertTrue(report.converged[0])
        coords = np.asarray([image.coords for image in images])
        radii = np.linalg.norm(coords[:, 1] - coords[:, 0], axis=-1)
        assert_allclose(sorted(radii[[0, -1]]), [1., 3.], atol=1e-5)

    def test_irc_thresholds_follow_an_evaluator_noise_floor(self):
        images, info = self.irc({'preset': 'gau', 'noise_floor': {'gradient': 1e-3, 'factor': 1}})
        report = info['branches']['forward']['convergence_report']
        assert_allclose(report.thresholds['grad_max'], [1e-3])
        self.assertTrue(report.floored['grad_max'][0])

    def test_irc_legacy_tol_keeps_the_old_test(self):
        images, info = self.irc(tol=1e-5)
        self.assertTrue(info['converged'])
        self.assertEqual(set(info['branches']['forward']['convergence_report'].thresholds), {'grad_max'})

    def test_external_backends_map_or_raise(self):
        ev = PotentialFunctionEnergyEvaluator(harmonic, energy_units="ElectronVolts", distance_units="Angstroms")
        opts = ev.get_external_convergence_options
        # a legacy tol passes through in the backend's own units
        self.assertEqual(opts('ase', tol=.05), dict(tol=.05))
        self.assertEqual(opts('pysis', tol=1e-4), dict(tol=1e-4))
        # the default comes from the evaluator's check, in the backend's units
        default = ConvergenceCheck.molecular_default()
        g = default.criteria['grad_max']['abs']  # Hartree / Bohr
        assert_allclose(opts('ase')['tol'], g * HARTREE_IN_EV / BOHR_IN_ANGSTROM)  # eV / Angstrom
        assert_allclose(opts('scipy', method='bfgs')['tol'], g / BOHR_IN_ANGSTROM)  # Hartree / Angstrom
        self.assertEqual(opts('pysis'), dict(thresh='gau_vtight', use_max_for_error=False))
        self.assertEqual(opts('scipy', method='nelder-mead'), dict(tol=ConvergenceCheck.legacy_tolerance))
        # an instance default with a noise floor raises the thresholds it hands on
        noisy = PotentialFunctionEnergyEvaluator(harmonic, energy_units="ElectronVolts", distance_units="Angstroms",
                                                 convergence_check={'preset': 'geometric_gau_verytight',
                                                                    'noise_floor': {'gradient': 1e-4, 'factor': 1}})
        assert_allclose(noisy.get_external_convergence_options('ase')['tol'], 1e-4 * HARTREE_IN_EV / BOHR_IN_ANGSTROM)
        self.assertEqual(noisy.get_external_convergence_options('pysis'), dict(tol=1e-4, use_max_for_error=False))
        # explicit checks must match the backend exactly
        assert_allclose(opts('ase', {'criteria': {'grad_max': 1e-3}, 'reduction': 'atom'})['tol'],
                        1e-3 * HARTREE_IN_EV / BOHR_IN_ANGSTROM)
        assert_allclose(opts('scipy', {'criteria': {'grad_max': 1e-3}}, method='bfgs')['tol'], 1e-3 / BOHR_IN_ANGSTROM)
        self.assertEqual(opts('pysis', 'gau_tight'), dict(thresh='gau_tight', use_max_for_error=False))
        for mode, spec in [('ase', 'gau'), ('ase', {'criteria': {'grad_max': 1e-3}}),
                           ('scipy', 'geometric_gau_verytight'), ('pysis', {'criteria': {'grad_max': 1e-3}}),
                           ('pysis', 'geometric_gau_tight'), ('pysis', {'preset': 'gau', 'criteria': {'grad_max': 1e-4}}),
                           ('scipy', {'criteria': {'grad_max': {'abs': 1e-3, 'rel': .1}}})]:
            with self.subTest(mode=mode, spec=spec):
                with self.assertRaises(ValueError):
                    opts(mode, spec, method='bfgs')
        with self.assertRaises(ValueError):
            opts('scipy', {'criteria': {'grad_max': 1e-3}}, method='nelder-mead')

    def test_backend_evaluators_accept_an_instance_check(self):
        try:
            from ase.calculators.emt import EMT
        except ImportError:
            self.skipTest("ase is not installed")
        ev = _evaluators.ASECalcEnergyEvaluator(["Cu", "Cu"], calc=EMT(), convergence_check="gau_tight")
        self.assertEqual(ev.convergence_check, "gau_tight")
        self.assertEqual(thresholds(ev.get_convergence_check()), thresholds(ConvergenceCheck.resolve("gau_tight")))

    def test_native_optimize_uses_the_evaluator_default(self):
        ev = PotentialFunctionEnergyEvaluator(harmonic, energy_units="ElectronVolts", distance_units="Angstroms",
                                              convergence_check="gau_tight")
        start = X0 + np.array([[0.1, 0., 0.], [0., 0.05, 0.]])
        conv, coords, info = ev.optimize(start, use_internals=False, max_iterations=200)
        self.assertTrue(conv)
        g_au = K * (coords - X0).reshape(-1) / HARTREE_IN_EV * BOHR_IN_ANGSTROM
        self.assertLess(np.max(np.abs(g_au)), 1.5e-5)


if __name__ == "__main__":
    unittest.main()
