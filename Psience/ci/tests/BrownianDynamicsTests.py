"""Focused motion checks against Gaussian increments and harmonic equilibrium.

Imports use the public AIMD module. Run only this selected file; no test-suite
discovery is needed. These checks do not establish reactive kinetics.
"""
import copy
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.stats import chi2, norm
from McUtils.Scaffolding import IndexedNumPyCheckpointer

from Psience.AIMD import AIMDSimulator, MDStepPredictor, BrownianStepPredictor, PairwisePotential, PropagationCoordinates


class BrownianPredictorTests(unittest.TestCase):
    # Per-comparison tail probability. All statistical samples below are
    # independent walkers/components, not correlated trajectory frames.
    alpha = 1.e-5

    def simulator(self, coords=None, diffusion=1., thermal_energy=1., seed=514,
                  force=np.zeros_like, **options):
        if coords is None:
            coords = np.zeros((2, 3))
        return AIMDSimulator(None, coords, force,
                             step_predictor=BrownianStepPredictor(
                                 diffusion, thermal_energy=thermal_energy, seed=seed),
                             **options)

    def assert_gaussian_moments(self, samples, mean, variance):
        samples = np.asarray(samples)
        count = samples.shape[0]
        mean = np.broadcast_to(mean, samples.shape[1:])
        variance = np.broadcast_to(variance, samples.shape[1:])
        fixed = variance == 0
        if np.any(fixed):
            assert_array_equal(samples[:, fixed], np.broadcast_to(mean[fixed], samples[:, fixed].shape))
        moving = ~fixed
        z = norm.ppf(1-self.alpha/2)
        self.assertTrue(np.all(np.abs(samples.mean(axis=0)[moving]-mean[moving]) <=
                               z*np.sqrt(variance[moving]/count)), 'Gaussian mean')
        observed = samples.var(axis=0, ddof=1)[moving]
        lo, hi = chi2.ppf([self.alpha/2, 1-self.alpha/2], count-1)/(count-1)
        self.assertTrue(np.all((observed >= lo*variance[moving]) &
                               (observed <= hi*variance[moving])), 'Gaussian variance')

    def test_public_registry_and_positions_only_state(self):
        predictor = MDStepPredictor.from_spec(dict(type='brownian', diffusion=.3, thermal_energy=2.))
        self.assertIsInstance(predictor, BrownianStepPredictor)
        sim = AIMDSimulator(None, np.zeros((2, 3)), np.zeros_like, step_predictor=predictor)
        self.assertIsNone(sim.masses)
        self.assertIsNone(sim.velocities)
        self.assertFalse(sim._recenter_positions)
        coords, velocities, forces = sim.step()
        self.assertEqual(coords.shape, (1, 2, 3))
        self.assertIsNone(velocities)
        assert_array_equal(forces, 0.)
        self.assertEqual(sim.steps, 1)
        sim.propagate(2)
        # Existing API: step() advances without recording; propagate() records.
        self.assertEqual(sim.extract_trajectory(flatten=False).shape, (3, 1, 2, 3))
        self.assertEqual(sim.extract_trajectory(embed=np.bool_(False), flatten=False).shape, (3, 1, 2, 3))

    def test_physical_masses_do_not_change_brownian_motion(self):
        no_masses = self.simulator(diffusion=[.2, .7])
        physical_masses = AIMDSimulator(
            [100., 3.], np.zeros((2, 3)), np.zeros_like,
            step_predictor=BrownianStepPredictor([.2, .7], thermal_energy=1., seed=514))
        for _ in range(5):
            no_masses.step()
            physical_masses.step()
        assert_array_equal(no_masses.coords, physical_masses.coords)

    def test_free_diffusion_with_heterogeneous_and_immobile_particles(self):
        diffusion = np.array([.2, 1., 0.])
        dt, steps, walkers = .03, 30, 20000
        sim = self.simulator(np.zeros((walkers, 3, 3)), diffusion, timestep=dt)
        for _ in range(steps):
            sim.step()
        variance = np.broadcast_to((2*diffusion*dt*steps)[:, None], (3, 3))
        self.assert_gaussian_moments(sim.coords, np.zeros((3, 3)), variance)
        # Center-of-mass subtraction would introduce cross-particle correlations.
        cross = np.mean(sim.coords[:, 0, :]*sim.coords[:, 1, :], axis=0)
        bound = norm.ppf(1-self.alpha/2)*np.sqrt(variance[0]*variance[1]/walkers)
        self.assertTrue(np.all(np.abs(cross) < bound))
        print('free diffusion observed variances:', sim.coords.var(axis=0).tolist())

    def test_force_drift_uses_diffusion_over_thermal_energy(self):
        diffusion = np.array([0., .2, .8])
        dt, energy = .1, 2.
        force = np.array([[1., -2., 3.], [1., -2., 3.], [1., -2., 3.]])
        sim = self.simulator(np.zeros((30000, 3, 3)), diffusion, energy,
                             force=lambda x: np.broadcast_to(force, x.shape), timestep=dt)
        sim.step()
        mean = diffusion[:, None]*force*dt/energy
        variance = np.broadcast_to((2*diffusion*dt)[:, None], (3, 3))
        self.assert_gaussian_moments(sim.coords, mean, variance)

    def test_existing_periodic_pair_potential_and_endpoint_force_cache(self):
        k, radius = 2., 1.
        potential = PairwisePotential(
            lambda r: .5*k*np.maximum(radius-r, 0.)**2,
            lambda r: -k*np.maximum(radius-r, 0.), cutoff=radius, box=4., skin=.1)
        coords = np.array([[.1, 0., 0.], [3.7, 0., 0.]])
        diffusion, energy, dt = np.array([.3, .7]), 2., .01
        interacting = self.simulator(coords, diffusion, energy, force=potential.forces, timestep=dt)
        free = self.simulator(coords, diffusion, energy, timestep=dt)
        interacting.step()
        free.step()
        expected_force = np.array([[1.2, 0., 0.], [-1.2, 0., 0.]])
        assert_allclose(interacting.coords-free.coords,
                        diffusion[None, :, None]*expected_force*dt/energy, atol=1.e-15)
        assert_allclose(interacting._prev_forces, potential.forces(interacting.coords), atol=1.e-15)

    def test_harmonic_stationary_variance_and_timestep_convergence(self):
        # dx=-x dt+sqrt(2dt)dW has canonical variance 1. Euler-Maruyama's
        # stationary variance is 1/(1-dt/2); its finite-step bias is measured,
        # rather than silently interpreting that bias as a thermostat failure.
        variances = []
        for index, dt in enumerate((.4, .2, .1, .05)):
            sim = self.simulator(np.zeros((20000, 1, 3)), force=lambda x: -x,
                                 timestep=dt, seed=100+index)
            for _ in range(round(20/dt)):
                sim.step()
            samples = sim.coords.reshape((-1, 1))
            expected = 1/(1-dt/2)
            self.assert_gaussian_moments(samples, [0.], [expected])
            variances.append(float(samples.var()))
        self.assertTrue(all(a > b for a, b in zip(variances, variances[1:])))
        self.assertLess(abs(variances[-1]-1), .04)
        print('harmonic variances for dt=.4,.2,.1,.05:', variances)

    def test_checkpoint_restart_reproduces_trajectory_exactly(self):
        diffusion = [.2, .7]
        force = lambda x: -.2*x
        whole = self.simulator(diffusion=diffusion, force=force, timestep=.03)
        whole.propagate(12)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'brownian.nptar'
            split = self.simulator(diffusion=diffusion, force=force, timestep=.03,
                                   trajectory_file=path, flush_every=3)
            split.propagate(5)
            split.flush()
            resumed = AIMDSimulator.restart(
                path, force, step_predictor=BrownianStepPredictor(diffusion, thermal_energy=1., seed=999))
            resumed.propagate(7)
            assert_array_equal(resumed.coords, whole.coords)
            assert_array_equal(resumed._prev_forces, whole._prev_forces)
            self.assertIsNone(resumed.velocities)
            assert_array_equal(resumed.extract_trajectory(flatten=False),
                               whole.extract_trajectory(flatten=False))
            self.assertEqual(resumed.steps, whole.steps)

    def test_checkpoint_rejects_changed_diffusion_or_thermal_energy(self):
        predictor = BrownianStepPredictor([.2, .7], thermal_energy=1., seed=12)
        state = predictor.get_state()
        for diffusion, thermal in (([.3, .7], 1.), ([.2, .7], 2.)):
            with self.subTest(diffusion=diffusion, thermal=thermal), self.assertRaisesRegex(ValueError, 'diffusion|thermal'):
                BrownianStepPredictor(diffusion, thermal_energy=thermal).set_state(state)

    def test_legacy_inertial_checkpoint_without_velocity_flag(self):
        force = lambda x: -.2*x
        options = dict(atoms=[1., 2.], coordinates=np.zeros((2, 3)), force_function=force,
                       velocities=.1, timestep=.03, recenter=False)
        whole = AIMDSimulator(**options)
        whole.propagate(12)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'legacy.nptar'
            split = AIMDSimulator(**options, trajectory_file=path)
            split.propagate(5)
            split.flush()
            # Repack a synthetic format-1 fixture with raw state/frame arrays,
            # independently of the current structured checkpoint format.
            with IndexedNumPyCheckpointer(path) as ck:
                keys = list(ck.keys())
                config = json.loads(np.asarray(ck['config'], dtype=np.uint8).tobytes().decode())
                config['format'] = 1
                config.pop('has_velocities')
                data = {k: np.array(ck[k]) for k in keys if '/coordinates/' not in k}
                data['config'] = np.frombuffer(json.dumps(config).encode(), dtype=np.uint8).copy()
                data['state/coords'] = split.coords.coords
                data['state/velocities'] = split.velocities
                data['state/forces'] = split._prev_forces
                for i in range(split._chunks):
                    prefix = f'frames/{i:06d}/'
                    frame = PropagationCoordinates.from_checkpoint({
                        k[len(prefix+'coordinates/'):]: np.array(ck[k]) for k in keys
                        if k.startswith(prefix+'coordinates/')})
                    data[prefix+'coords'] = frame.coords
            legacy = Path(directory)/'legacy_raw.nptar'
            with IndexedNumPyCheckpointer(legacy) as ck:
                for name, value in data.items():
                    ck[name] = value
            resumed = AIMDSimulator.restart(legacy, force)
            resumed.propagate(7)
            assert_array_equal(resumed.coords, whole.coords)
            assert_array_equal(resumed.velocities, whole.velocities)

    def test_predictor_state_is_an_independent_snapshot(self):
        sim = self.simulator()
        state = copy.deepcopy(sim.step_predictor.get_state())
        before = sim.coords.copy()
        sim.step()
        expected = sim.coords.copy()
        sim.coords = before
        sim._prev_forces = None
        sim.step_predictor.set_state(state)
        sim.step()
        assert_array_equal(sim.coords, expected)

    def test_kinetic_observables_and_incompatible_options_fail_clearly(self):
        for opts in (dict(velocities=0.), dict(track_velocities=True), dict(track_kinetic_energy=True),
                     dict(thermostat='langevin', target_temperature=300.),
                     dict(recenter=True), dict(remove_rotation=True), dict(internals=[])):
            with self.subTest(options=opts), self.assertRaises(ValueError):
                self.simulator(**opts)
        sim = self.simulator()
        with self.assertRaisesRegex(ValueError, 'velocity|velocities|kinetic'):
            sim._temperature(sim.velocities)
        with self.assertRaisesRegex(ValueError, 'velocity|velocities'):
            sim.extract_trajectory(extract_velocities=True)
        with self.assertRaisesRegex(ValueError, 'mass|embedding'):
            sim.extract_trajectory(embed=True)
        with self.assertRaisesRegex(ValueError, 'mass|atoms'):
            AIMDSimulator(None, np.zeros((2, 3)), np.zeros_like)

    def test_invalid_parameters_fail_clearly(self):
        for diffusion in (-1., np.nan, [1., np.inf], [[1.]], []):
            with self.subTest(diffusion=diffusion), self.assertRaises(ValueError):
                BrownianStepPredictor(diffusion, thermal_energy=1.)
        for energy in (0., -1., np.nan, [1.]):
            with self.subTest(energy=energy), self.assertRaises(ValueError):
                BrownianStepPredictor(1., thermal_energy=energy)
        with self.assertRaisesRegex(ValueError, 'diffusion'):
            self.simulator(diffusion=[.1, .2, .3])

    def test_statistical_check_catches_wrong_noise_normalization(self):
        samples = np.random.default_rng(21).normal(size=(20000, 3))
        for wrong in (samples/np.sqrt(2), samples*np.sqrt(2), samples+1.):
            with self.assertRaises(AssertionError):
                self.assert_gaussian_moments(wrong, np.zeros(3), np.ones(3))


if __name__ == '__main__':
    unittest.main()
