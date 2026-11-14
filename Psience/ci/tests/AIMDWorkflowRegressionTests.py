"""AIMD ensemble, constraints, integration and restart regressions."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose
from McUtils.Data import UnitsData
from Psience.AIMD import AIMDSimulator, RMSDBiasPotential, CoarseGrainedMapping
from Psience.AIMD.Simulator import MDThermostat
from Psience.Molecools import Molecule

KB = UnitsData.convert('Kelvins', 'Hartrees', equivalences=('thermal',))
PAIR = np.array([[-1., 0., 0.], [1., 0., 0.]])
WATER = np.array([[0., 0., 0.], [1.8, 0., 0.], [-.45, 1.75, 0.]])


class AIMDWorkflowRegressionTests(unittest.TestCase):
    def sim(self, **kw):
        opts = dict(atoms=[1., 2.], coordinates=PAIR, force_function=np.zeros_like,
                    velocities=np.array([[[.01, .02, .03], [-.02, .01, -.01]]]), timestep=.1)
        opts.update(kw)
        return AIMDSimulator(**opts)

    def test_initial_and_thermostatted_momentum_is_zero_when_recentered(self):
        for thermostat in (None, 'rescale', 'berendsen', dict(type='langevin', seed=2)):
            s = self.sim(thermostat=thermostat, target_temperature=300.)
            for _ in range(4):
                assert_allclose(np.sum(s._mass*s.velocities, axis=-2), 0., atol=2.e-16)
                s.step()

    def test_recenter_false_retains_initial_translation(self):
        v = np.full((1, 2, 3), .1)
        s = self.sim(velocities=v, recenter=False)
        s.step()
        assert_allclose(s.velocities, v)
        assert_allclose(s.coords, PAIR[None]+.01)

    def test_exact_langevin_conditional_moments_and_damping(self):
        s = self.sim(recenter=False, thermostat=dict(type='langevin', friction=4., seed=64),
                     target_temperature=300.)
        random = np.random.default_rng(64).normal(size=s.velocities.shape)
        expected = np.exp(-.4)*s.velocities + np.sqrt(-np.expm1(-.8)*300.*KB/s._mass)*random
        _, actual = s.thermostat.apply_thermostat(s.coords, s.velocities, s)
        assert_allclose(actual, expected, atol=1.e-16)

    def test_langevin_stationary_temperature_and_fluctuations(self):
        # Independent walkers give a known chi-square distribution, avoiding
        # treating serially correlated time samples as independent observations.
        for recenter, dofs in ((False, 6), (True, 3)):
            s = self.sim(coordinates=np.broadcast_to(PAIR, (10000, 2, 3)), velocities=0.,
                         recenter=recenter, timestep=.1,
                         thermostat=dict(type='langevin', friction=4., seed=163), target_temperature=300.)
            for _ in range(40):
                s.step()
            temperatures = s._temperature(s.velocities)
            self.assertEqual(temperatures.shape, (10000,))
            self.assertLess(abs(temperatures.mean()/300.-1), .025)
            self.assertLess(abs(temperatures.var()/(2*300.**2/dofs)-1), .06)

    def test_integer_coords_do_not_truncate_velocities(self):
        s = self.sim(coordinates=PAIR.astype(int), velocities=.25, recenter=False)
        assert_allclose(s.velocities, .25)
        self.assertTrue(np.issubdtype(s.coords.dtype, np.floating))

    def test_normal_coordinate_kinetic_energy_is_per_walker(self):
        s = self.sim(atoms=[2., 3.], coordinates=np.zeros((4, 2)),
                     velocities=np.ones((4, 2)), atomic_structures=False)
        assert_allclose(s._ke(s._mass, s.velocities), np.full(4, 2.5))
        assert_allclose(s._temperature(s.velocities), np.full(4, 2.5/KB))

    def test_rotation_removed_for_linear_and_nonlinear_geometries(self):
        for coords, masses, expected in ((PAIR, [1., 2.], 1), (WATER, [16., 1., 1.], 3)):
            v = np.random.default_rng(19).normal(size=(1, len(coords), 3))
            for recenter in (False, True):
                s = self.sim(atoms=masses, coordinates=coords, velocities=v,
                             remove_rotation=True, recenter=recenter)
                centered = s.coords - np.sum(s._mass*s.coords, axis=-2, keepdims=True)/sum(masses)
                self.assertEqual(np.asarray(s._n_dof).item(), expected+(0 if recenter else 3))
                for _ in range(2):
                    centered = s.coords - np.sum(s._mass*s.coords, axis=-2, keepdims=True)/sum(masses)
                    assert_allclose(np.cross(centered, s._mass*s.velocities).sum(axis=-2), 0., atol=2.e-13)
                    s.step()

    def test_zero_kinetic_rescaling_fails_clearly(self):
        for thermostat in ('rescale', 'berendsen'):
            s = self.sim(velocities=0., thermostat=thermostat, target_temperature=300.)
            with self.assertRaisesRegex(ValueError, 'zero|kinetic'):
                s.step()

    def test_zero_temperature_target_is_finite(self):
        for thermostat in ('rescale', 'berendsen', 'langevin'):
            s = self.sim(velocities=0., thermostat=thermostat, target_temperature=0.)
            s.step()
            assert_allclose(s.velocities, 0.)

    def test_invalid_parameters_are_rejected(self):
        for kw in (dict(atoms=[0., 1.]), dict(atoms=[1., np.nan]), dict(timestep=0.),
                   dict(timestep=np.nan), dict(sampling_rate=0), dict(sampling_rate=1.5),
                   dict(velocities=np.full((1, 2, 3), np.nan)),
                   dict(velocities=np.ones((4, 3))), dict(flush_every=0)):
            with self.subTest(kw=kw), self.assertRaises(ValueError):
                self.sim(**kw)
        for spec in (dict(type='langevin', friction=-1.), dict(type='langevin', friction=np.inf),
                     dict(type='berendsen', tau=0.), dict(type='rescale', target_temperature=-1.)):
            with self.subTest(spec=spec), self.assertRaises(ValueError):
                MDThermostat.from_spec(spec, target_temperature=300.)

    def test_single_atom_with_no_thermal_dofs_fails_clearly(self):
        with self.assertRaisesRegex(ValueError, 'degree'):
            self.sim(atoms=[1.], coordinates=[[0., 0., 0.]], velocities=0.,
                     thermostat='langevin', target_temperature=300.)

    def test_predictors_conserve_harmonic_energy_and_report_endpoint_forces(self):
        for predictor in ('velocity-verlet', 'position-verlet', 'beeman'):
            s = self.sim(force_function=lambda c: -.01*c, recenter=False, step_predictor=predictor)
            energies = []
            for _ in range(500):
                energies.append(.005*np.sum(s.coords**2)+np.sum(s._ke(s._mass, s.velocities)))
                c, v, f = s.step()
                assert_allclose(f, -.01*c, atol=1.e-15)
            self.assertLess(np.ptp(energies)/np.mean(energies), .001)

    def test_restart_does_not_reuse_a_stale_force_after_bias_deposition(self):
        def make_bias():
            return RMSDBiasPotential(lambda c: -.02*c, k=2, height=.01, stride=2, width=.3)
        whole = self.sim(force_function=make_bias())
        whole.propagate(12)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'bias.nptar'
            split = self.sim(force_function=make_bias(), trajectory_file=path)
            split.propagate(3); split.flush()  # saves a force cache
            split.propagate(1); split.flush()  # deposits, invalidating that cache
            restarted = AIMDSimulator.restart(path, make_bias())
            restarted.propagate(8)
            assert_allclose(restarted.coords, whole.coords, atol=1.e-15)
            assert_allclose(restarted.velocities, whole.velocities, atol=1.e-15)
            assert_allclose(restarted.force_function._histories, whole.force_function._histories)

    def test_displacement_setup_passes_options_and_uses_atomic_masses(self):
        mol = Molecule(['O', 'H', 'H'], WATER, guess_bonds=False)
        def potential(c, order=1):
            return [np.sum(c*c, axis=(-2,-1)), 2*np.asarray(c)]
        with patch.object(mol, 'get_displaced_coordinates', return_value=WATER[None]):
            s = mol.setup_AIMD(potential, initial_displacements=np.zeros((1, 3, 3)),
                               thermostat=dict(type='langevin', seed=1), target_temperature=300.,
                               recenter=False, sampling_rate=3)
        self.assertIsNotNone(s.thermostat)
        self.assertEqual(s.sampling_rate, 3)
        self.assertFalse(s._recenter_positions)
        assert_allclose(s.masses, mol.atomic_masses)

    def test_mode_initialization_preserves_requested_total_energy(self):
        mol = Molecule(['O', 'H', 'H'], WATER, guess_bonds=False)
        def potential(c, order=0):
            c = np.asarray(c); dx = c-WATER
            values = [.5*np.sum(dx*dx, axis=(-2,-1)), dx.reshape(c.shape[:-2]+(9,)),
                      np.broadcast_to(np.eye(9), c.shape[:-2]+(9,9))]
            return values[:order+1]
        s = mol.setup_AIMD(potential, total_energy=.005, trajectories=4, seed=7)
        assert_allclose(s._ke(s._mass, s.velocities), .005, atol=2.e-16)

    def test_rescaling_measures_only_unconstrained_motion(self):
        for thermostat in ('rescale', dict(type='berendsen', tau=.1)):
            s = self.sim(thermostat=thermostat, target_temperature=300.)
            s.step()
            assert_allclose(s._temperature(s.velocities), 300., atol=1.e-11)

    def test_internal_predictor_does_not_run_unvalidated_equations(self):
        with self.assertRaisesRegex((ValueError, NotImplementedError), 'internal|Cartesian'):
            self.sim(step_predictor='internal-verlet')

    def test_internal_force_chain_rule_for_single_and_multiple_walkers(self):
        zmatrix = [[0, -1, -1, -1], [1, 0, -1, -1], [2, 0, 1, -1]]
        mask = np.array([[0.,0.,0.], [1.,0.,0.], [1.,1.,0.]])
        for count in (1, 2):
            coords = np.broadcast_to(WATER, (count,3,3)).copy()
            s = self.sim(atoms=[16.,1.,1.], coordinates=coords, velocities=0.,
                         force_function=lambda q: -.01*np.asarray(q)*mask, internals=zmatrix)
            ccs, ics = s._internals
            def energy(c):
                q = ccs.convert_coords(c, ics)
                if not isinstance(q, np.ndarray):
                    q = q[0]
                return .005*np.sum(np.asarray(q)**2*mask)
            expected = np.zeros_like(coords)
            for index in np.ndindex(coords.shape):
                dx = np.zeros_like(coords); dx[index] = 2.e-5
                expected[index] = -(energy(coords+dx)-energy(coords-dx))/(4.e-5)
            assert_allclose(s.get_forces(coords), expected, atol=2.e-8)

    def test_bad_force_shape_and_nonfinite_values_fail_before_propagation(self):
        for force in (lambda c: np.zeros(3), lambda c: np.full_like(c, np.nan)):
            s = self.sim(force_function=force)
            with self.assertRaisesRegex(ValueError, 'force'):
                s.step()
            self.assertEqual(s.steps, 0)

    def test_beeman_discards_force_history_when_bias_changes(self):
        bias = RMSDBiasPotential(lambda c: -.02*c, k=2, stride=1)
        s = self.sim(force_function=bias, step_predictor='beeman')
        s.step()
        self.assertIsNone(s.step_predictor._f_prev)

    def test_beeman_restart_discards_obsolete_archived_history(self):
        def bias():
            return RMSDBiasPotential(lambda c: -.02*c, k=2, stride=2)
        whole = self.sim(force_function=bias(), step_predictor='beeman')
        whole.propagate(10)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'beeman_bias.nptar'
            split = self.sim(force_function=bias(), step_predictor='beeman', trajectory_file=path)
            split.propagate(1); split.flush()  # archives f_prev
            split.propagate(1); split.flush()  # deposition invalidates f_prev
            resumed = AIMDSimulator.restart(path, bias(), step_predictor='beeman')
            self.assertIsNone(resumed.step_predictor._f_prev)
            resumed.propagate(8)
            assert_allclose(resumed.coords, whole.coords, atol=1.e-15)
            assert_allclose(resumed.velocities, whole.velocities, atol=1.e-15)

    def test_interpolation_includes_streamed_frames(self):
        class Capture:
            def __init__(self, coords, *values, **kw):
                self.coords, self.values = coords, values
        force = lambda c: -.02*c
        with tempfile.TemporaryDirectory() as tmp:
            sim = self.sim(force_function=force, trajectory_file=Path(tmp)/'frames.nptar', flush_every=3)
            sim.propagate(8)
            sim.flush()  # no frames remain in the in-memory deque
            interp = sim.build_interpolation(lambda c: .01*np.sum(c*c, axis=(-2,-1)),
                interpolation_order=1, eckart_embed=False, interpolator_class=Capture)
            self.assertEqual(len(interp.coords), 9)
            assert_allclose(interp.values[1], .02*interp.coords, atol=1.e-15)

    def test_rigid_thermal_motion_stays_constrained(self):
        mapping = CoarseGrainedMapping([[0, 1, 2]], [16., 1., 1.], reference_coordinates=WATER,
                                       rigid=True)
        s = mapping.setup_AIMD(np.broadcast_to(WATER, (200, 3, 3)), np.zeros_like, timestep=.01,
                               thermostat=dict(type='langevin', friction=2., seed=3), target_temperature=300.)
        initial = np.linalg.norm(s.coords[:, 1]-s.coords[:, 0], axis=-1)
        for _ in range(20):
            s.step()
        assert_allclose(np.linalg.norm(s.coords[:, 1]-s.coords[:, 0], axis=-1), initial, atol=1.e-12)
        assert_allclose(np.sum(s._mass*s.velocities, axis=-2), 0., atol=2.e-15)


if __name__ == '__main__':
    unittest.main()
