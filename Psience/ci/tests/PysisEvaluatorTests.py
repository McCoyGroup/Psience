"""Pysisyphus calculators built by `EnergyEvaluator.to_pysis` agree with the evaluators they wrap.

pysisyphus works in Bohr and Hartree; evaluators work in their own `distance_units` and `property_units`.
Each check compares the calculator's energy, forces and Hessian at a geometry given in Bohr with
`evaluator.evaluate`, which returns Hartree, Hartree/Bohr and Hartree/Bohr^2.
"""
import importlib.util
import inspect
import unittest
import tempfile
from types import SimpleNamespace
from unittest import mock
import McUtils.ExternalPrograms as external

import numpy as np
from numpy.testing import assert_allclose

from McUtils.Data import UnitsData
from Psience.Molecools import Molecule

HAS_PYSIS = importlib.util.find_spec("pysisyphus") is not None
_evaluators = inspect.getmodule(inspect.getmodule(Molecule).EnergyEvaluator)

X0 = np.array([[0., 0., 0.], [1.4, 0.1, -.2], [-.3, 1.2, .25]])
_A = np.array([[2., .3, 0., .1, 0., 0., 0., .2, 0.]] * 9)
_M = (_A + _A.T) / 2 + 3 * np.eye(9)


def anharmonic(coords, order=0):
    """A coupled anharmonic surface in whatever units the evaluator declares (orders 0-2)."""
    d = np.asarray(coords).reshape(np.shape(coords)[:-2] + (-1,)) - X0.reshape(-1)
    if order == 0:
        return .5 * np.einsum('...i,ij,...j->...', d, _M, d) + .1 * np.sum(d ** 3, axis=-1)
    if order == 1:
        return d @ _M + .3 * d ** 2
    return _M + np.vectorize(np.diag, signature='(n)->(n,n)')(.6 * d)


@unittest.skipUnless(HAS_PYSIS, "pysisyphus is not installed")
class PysisEvaluatorTests(unittest.TestCase):
    def check(self, evaluator, coords, atoms, hessian=True):
        calc = evaluator.to_pysis()
        x = (np.asarray(coords) * UnitsData.convert(evaluator.distance_units, "BohrRadius")).reshape(-1)
        orders = [0, 1, 2] if hessian else [0, 1]
        ref = evaluator.evaluate(np.asarray(coords), order=orders)
        energy = float(np.reshape(ref[0], -1)[0])
        gradient = np.reshape(ref[1], -1)
        assert_allclose(np.reshape(calc.get_energy(atoms, x)["energy"], -1)[0], energy, rtol=1e-10)
        forces = calc.get_forces(atoms, x)
        assert_allclose(np.reshape(forces["energy"], -1)[0], energy, rtol=1e-10)
        assert_allclose(-np.reshape(forces["forces"], -1), gradient, rtol=1e-8, atol=1e-12)
        if hessian:
            assert_allclose(np.reshape(calc.get_hessian(atoms, x)["hessian"], (len(x), len(x))),
                            np.reshape(ref[2], (len(x), len(x))), rtol=1e-8, atol=1e-12)

    def test_function_evaluators_in_any_units(self):
        for du, eu in [("BohrRadius", "Hartrees"), ("Angstroms", "ElectronVolts"), ("Angstroms", "Kilocalories/Mole")]:
            with self.subTest(distance_units=du, energy_units=eu):
                ev = _evaluators.PotentialFunctionEnergyEvaluator(anharmonic, distance_units=du, energy_units=eu,
                                                                  analytic_derivative_order=2)
                self.check(ev, X0 + .05, ["H"] * 3)

    def test_ase_backend(self):
        try:
            from ase.calculators.emt import EMT
        except ImportError:
            self.skipTest("ase is not installed")
        cu = np.array([[0., 0., 0.], [2.45, .1, 0.], [1.3, 2.2, .15], [1.2, .75, 2.1]])  # Angstrom
        self.check(_evaluators.ASECalcEnergyEvaluator(["Cu"] * 4, calc=EMT()), cu, ["Cu"] * 4, hessian=False)

    def test_rdkit_backend(self):
        if importlib.util.find_spec("rdkit") is None:
            self.skipTest("rdkit is not installed")
        mol = Molecule.from_string("O", "smi")
        ev = mol.get_energy_evaluator("rdkit")
        coords = np.asarray(mol.coords) * UnitsData.convert("BohrRadius", ev.distance_units)
        self.check(ev, coords, list(mol.atoms), hessian=False)



    def test_pysis_native_optimizer_settings_are_forwarded(self):
        ev = _evaluators.PotentialFunctionEnergyEvaluator(anharmonic,
            distance_units="BohrRadius", energy_units="Hartrees", analytic_derivative_order=2)
        mol = Molecule(["H"] * 3, X0, energy_evaluator=ev)
        ev.atoms = mol.atoms  # atomic metadata supplied by molecular backends
        with tempfile.TemporaryDirectory() as work:
            settings = dict(thresh="gau_tight", hessian_init="calc", hessian_recalc=7,
                            max_force_only=False, out_dir=work)
            original = settings.copy()
            def run(*args, **kwargs):
                self.assertEqual(kwargs["out_dir"], work)
                self.assertEqual(kwargs["optimizer_settings"],
                                 {k: v for k, v in original.items() if k != "out_dir"})
                return kwargs["geom"], SimpleNamespace(is_converged=True), None
            with mock.patch.object(external, "run_pysisyphus", side_effect=run) as runner:
                result = mol.optimize(mode="pysis", method="rfo", tol=1e-5,
                                      optimizer_settings=settings, reembed=False)
            self.assertEqual(runner.call_count, 1)
            self.assertEqual(settings, original)
            self.assertTrue(result.metadata["meta"]["optimized"])




if __name__ == "__main__":
    unittest.main()
