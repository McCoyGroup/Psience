import tempfile
from pathlib import Path
import unittest
import numpy as np
from scipy.integrate import solve_ivp
from scipy.spatial.transform import Rotation

from McUtils.Data import UnitsData
from Psience.AIMD import AIMDSimulator, CoarseGrainedMapping, PairwisePotential, RigidBodyStepPredictor, RMSDBiasPotential


class RigidBodyMDTests(unittest.TestCase):
    reference = np.array([[0., 0., 0.], [1.2, .1, 0.], [-.2, .8, .2], [.1, -.2, 1.1]])
    masses = np.array([2., 3., 4., 5.])

    def mapping(self):
        return CoarseGrainedMapping([range(4)], self.masses, reference_coordinates=self.reference)

    @staticmethod
    def zeros(centers):
        return np.zeros_like(centers)

    @staticmethod
    def invariant_momenta(coords, velocities, masses):
        momentum = masses[:, None]*velocities
        return momentum.sum(axis=-2), np.cross(coords, momentum).sum(axis=-2)

    def test_rigid_orientation_round_trip_batched_planar_and_chiral(self):
        planar = self.reference[:3].copy()
        planar[:, 2] = 0
        for reference in (self.reference, planar):
            mapping = CoarseGrainedMapping([range(len(reference))], self.masses[:len(reference)],
                                          reference_coordinates=reference)
            rotations = Rotation.from_rotvec([[.2, -.3, .4], [-.8, .1, .5], [0., 0., 0.]]).as_matrix()
            coords = reference @ np.swapaxes(rotations, -1, -2) + np.array([2., -1., 3.])
            orientations = mapping.map_orientations(coords)
            np.testing.assert_allclose(np.linalg.det(orientations), 1., atol=2.e-14)
            np.testing.assert_allclose(mapping.reconstruct_positions(mapping.map_positions(coords), orientations),
                                       coords, atol=2.e-14)
        mirrored = self.reference.copy()
        mirrored[:, 0] *= -1
        with self.assertRaisesRegex(ValueError, 'rigid transform'):
            self.mapping().map_orientations(mirrored)

    def test_linear_and_point_bodies_and_null_torque(self):
        coords = np.array([[-1., 0., 0.], [2., 0., 0.], [5., 1., 2.]])
        mapping = CoarseGrainedMapping([[0, 1], [2]], [2., 1., 4.], reference_coordinates=coords)
        np.testing.assert_array_equal(mapping.rotational_dofs, [2, 0])
        rotation = Rotation.from_rotvec([0., 0., np.pi]).as_matrix()
        rotated = coords @ rotation.T
        np.testing.assert_allclose(mapping.reconstruct_positions(mapping.map_positions(rotated), mapping.map_orientations(rotated)),
                                   rotated, atol=2.e-14)
        with self.assertRaisesRegex(ValueError, 'unobservable'):
            mapping.pullback_wrenches(coords, np.zeros((2, 3)), [[1., 0, 0], [0, 0, 0]])
        with self.assertRaisesRegex(ValueError, 'unobservable'):
            mapping.pullback_wrenches(coords, np.zeros((2, 3)), [[0., 0, 0], [0, 1., 0]])

    def test_wrench_pullback_and_virtual_work(self):
        mapping = self.mapping()
        rng = np.random.default_rng(318)
        coords = self.reference @ Rotation.from_rotvec([.3, -.4, .7]).as_matrix().T
        force, torque = rng.normal(size=(1, 3)), rng.normal(size=(1, 3))
        site_forces = mapping.pullback_wrenches(coords, force, torque)
        actual_force, actual_torque = mapping.map_wrenches(coords, site_forces)
        np.testing.assert_allclose(actual_force, force, atol=1.e-14)
        np.testing.assert_allclose(actual_torque, torque, atol=1.e-14)
        linear, angular = rng.normal(size=(1, 3)), rng.normal(size=(1, 3))
        velocities = mapping.reconstruct_velocities(coords, linear, angular)
        np.testing.assert_allclose(np.sum(site_forces*velocities), np.sum(force*linear+torque*angular), atol=1.e-14)

    def test_mass_metric_velocity_projection_preserves_momenta(self):
        mapping = self.mapping()
        rng = np.random.default_rng(73)
        original = rng.normal(size=(7, 4, 3))
        projected = mapping.project_velocities(self.reference, original)
        for before, after in zip(self.invariant_momenta(self.reference, original, self.masses),
                                 self.invariant_momenta(self.reference, projected, self.masses)):
            np.testing.assert_allclose(after, before, atol=2.e-14)
        for i in range(4):
            for j in range(i+1, 4):
                np.testing.assert_allclose(np.sum((projected[:, i]-projected[:, j])*(self.reference[i]-self.reference[j]), axis=-1),
                                           0., atol=2.e-14)

    def test_free_linear_rotor_matches_analytic_motion(self):
        reference = np.array([[-1., 0., 0.], [1., 0., 0.]])
        mapping = CoarseGrainedMapping([[0, 1]], [2., 2.], reference_coordinates=reference)
        sim = mapping.setup_AIMD(reference, self.zeros, angular_velocities=[[0., 0., .7]],
                                 velocities=np.broadcast_to([.1, -.2, .3], reference.shape),
                                 timestep=.01, recenter=False)
        sim.propagate(200)
        expected = reference @ Rotation.from_rotvec([0., 0., 1.4]).as_matrix().T + np.array([.2, -.4, .6])
        np.testing.assert_allclose(sim.coords[0], expected, atol=2.e-12)
        np.testing.assert_allclose(mapping.map_angular_velocities(sim.coords, sim.velocities), [[[0., 0., .7]]], atol=2.e-12)
        self.assertEqual(sim._n_dof, 5)

    def test_asymmetric_free_rotor_converges_to_independent_euler_ode(self):
        reference = self.reference - np.average(self.reference, axis=0, weights=self.masses)
        omega = np.array([.4, .7, 1.1])
        inertia = sum(m*(np.dot(r, r)*np.eye(3)-np.outer(r, r)) for r, m in zip(reference, self.masses))
        def rhs(t, y):
            matrix, w = y[:9].reshape(3, 3), y[9:]
            wx = np.array([[0., -w[2], w[1]], [w[2], 0., -w[0]], [-w[1], w[0], 0.]])
            return np.concatenate([(matrix @ wx).ravel(), np.linalg.solve(inertia, np.cross(inertia @ w, w))])
        solution = solve_ivp(rhs, [0., .6], np.concatenate([np.eye(3).ravel(), omega]),
                             method='DOP853', rtol=2.e-13, atol=2.e-14)
        expected = reference @ solution.y[:9, -1].reshape(3, 3).T
        errors = []
        for dt, steps in ((.02, 30), (.01, 60)):
            mapping = CoarseGrainedMapping([range(4)], self.masses, reference_coordinates=reference)
            sim = mapping.setup_AIMD(reference, self.zeros, angular_velocities=omega[None], timestep=dt, recenter=False)
            before = self.invariant_momenta(sim.coords, sim.velocities, self.masses)
            sim.propagate(steps)
            errors.append(np.linalg.norm(sim.coords[0]-expected))
            after = self.invariant_momenta(sim.coords, sim.velocities, self.masses)
            for actual, target in zip(after, before):
                np.testing.assert_allclose(actual, target, atol=2.e-11)
        self.assertLess(errors[1], .3*errors[0])
        self.assertLess(errors[1], 2.e-5)

    def interacting(self, *, timestep=.005, **options):
        reference = np.concatenate([self.reference+[-2.5, 0., 0.], self.reference+[2.5, .1, -.2]])
        masses = np.tile(self.masses, 2)
        mapping = CoarseGrainedMapping([range(4), range(4, 8)], masses, reference_coordinates=reference)
        potential = PairwisePotential(lambda r: .015*(r-4.)**2, lambda r: .03*(r-4.),
                                      pairs=[(i, j) for i in range(4) for j in range(4, 8)])
        sim = mapping.setup_AIMD(reference, site_force_function=potential.forces,
                                 angular_velocities=[[.1, .2, -.1], [-.2, .1, .15]],
                                 timestep=timestep, recenter=False, track_kinetic_energy=True,
                                 track_velocities=True, **options)
        return sim, mapping, potential

    def test_interacting_bodies_energy_momenta_and_reversibility(self):
        sim, mapping, potential = self.interacting()
        initial_coords, initial_velocities = sim.coords.copy(), sim.velocities.copy()
        initial_energy = potential.energy(sim.coords) + sim._ke(sim._mass, sim.velocities)
        before = self.invariant_momenta(sim.coords, sim.velocities, sim.masses)
        reference_distances = [np.linalg.norm(sim.coords[..., g, None, :] - sim.coords[..., None, g, :], axis=-1)
                               for g in mapping.groups]
        sim.propagate(300)
        final_energy = potential.energy(sim.coords) + sim._ke(sim._mass, sim.velocities)
        np.testing.assert_allclose(final_energy, initial_energy, rtol=2.e-5)
        for actual, target in zip(self.invariant_momenta(sim.coords, sim.velocities, sim.masses), before):
            np.testing.assert_allclose(actual, target, atol=3.e-11)
        for group, distances in zip(mapping.groups, reference_distances):
            np.testing.assert_allclose(np.linalg.norm(sim.coords[..., group, None, :] - sim.coords[..., None, group, :], axis=-1),
                                       distances, atol=2.e-13)
        sim.dt = -sim.dt
        sim.propagate(300)
        np.testing.assert_allclose(sim.coords, initial_coords, atol=3.e-11)
        np.testing.assert_allclose(sim.velocities, initial_velocities, atol=3.e-11)

    def test_body_torque_callback_matches_rotational_energy_gradient(self):
        mapping = self.mapping()
        direction, field = np.array([1., .2, -.4]), np.array([.1, .7, -.2])
        def callback(centers, rotations):
            vector = (rotations @ direction[:, None])[..., 0]
            return np.zeros_like(centers), np.cross(vector, field)
        sim = mapping.setup_AIMD(self.reference, body_force_function=callback, recenter=False)
        _, torque = mapping.map_wrenches(sim.coords, sim.get_forces(sim.coords))
        rotations = mapping.map_orientations(sim.coords)
        h = 1.e-6
        for axis in range(3):
            delta = np.eye(3)[axis]*h
            plus = Rotation.from_rotvec(delta).as_matrix() @ rotations
            minus = Rotation.from_rotvec(-delta).as_matrix() @ rotations
            energy_plus = -np.sum((plus @ direction[:, None])[..., 0]*field, axis=-1)
            energy_minus = -np.sum((minus @ direction[:, None])[..., 0]*field, axis=-1)
            np.testing.assert_allclose(torque[..., axis], -(energy_plus-energy_minus)/(2*h), atol=2.e-10)
        sim.propagate(20)
        mapping.map_orientations(sim.coords)

    def test_orientation_dependent_energy_is_conserved(self):
        mapping = self.mapping()
        direction, field = np.array([1., .2, -.4]), np.array([.1, .7, -.2])
        def callback(centers, rotations):
            vector = (rotations @ direction[:, None])[..., 0]
            return np.zeros_like(centers), np.cross(vector, field)
        errors = []
        for dt, steps in ((.02, 50), (.01, 100)):
            sim = mapping.setup_AIMD(self.reference, body_force_function=callback,
                                     angular_velocities=[[.1, .2, .3]], timestep=dt, recenter=False)
            def energy():
                vector = (mapping.map_orientations(sim.coords) @ direction[:, None])[..., 0]
                return float((sim._ke(sim._mass, sim.velocities)-np.sum(vector*field, axis=(-1, -2))).item())
            before = energy()
            sim.propagate(steps)
            errors.append(abs(energy()-before))
        self.assertLess(errors[1], .3*errors[0])
        self.assertLess(errors[1], 1.e-5)

    def test_point_limit_reduces_to_velocity_verlet(self):
        reference = np.array([[-1., .1, 0.], [1., -.2, .1]])
        mapping = CoarseGrainedMapping([[0], [1]], [2., 3.], reference_coordinates=reference)
        potential = PairwisePotential(lambda r: .5*r*r, lambda r: r)
        rigid = mapping.setup_AIMD(reference, potential.forces, timestep=.01, recenter=False)
        ordinary = AIMDSimulator([2., 3.], reference, potential.forces, timestep=.01, recenter=False)
        rigid.propagate(80)
        ordinary.propagate(80)
        np.testing.assert_allclose(rigid.coords, ordinary.coords, atol=2.e-14)
        np.testing.assert_allclose(rigid.velocities, ordinary.velocities, atol=2.e-14)

    def test_multiple_batch_axes_and_mixed_rotational_dimensions(self):
        reference = np.concatenate([self.reference, [[3., 0., 0.], [4., 0., 0.], [5., 1., 0.]]])
        masses = np.concatenate([self.masses, [2., 3., 1.]])
        mapping = CoarseGrainedMapping([range(4), [4, 5], [6]], masses, reference_coordinates=reference)
        transform = Rotation.from_rotvec([.3, -.2, .6]).as_matrix()
        coords = np.broadcast_to(reference @ transform.T, (2, 3, 7, 3))
        angular = np.broadcast_to([[.1, .2, .3], [0., .2, .1], [0., 0., 0.]], (2, 3, 3, 3))
        sim = mapping.setup_AIMD(coords, self.zeros, angular_velocities=angular, recenter=False, timestep=.01)
        sim.propagate(5)
        self.assertEqual(sim.coords.shape, (2, 3, 7, 3))
        self.assertEqual(sim._n_dof, 14)
        mapping.map_orientations(sim.coords)

    def test_langevin_projection_and_constrained_thermal_degrees(self):
        mapping = self.mapping()
        temperature, gamma, dt = 250., .1, .001
        sim = mapping.setup_AIMD(np.broadcast_to(self.reference, (3000, 4, 3)), self.zeros,
                                 thermostat={'type': 'langevin', 'target_temperature': temperature,
                                             'friction': gamma, 'seed': 93},
                                 timestep=dt, recenter=False)
        self.assertEqual(sim._n_dof, 6)
        sim.step()
        expected = 6*gamma*dt*temperature*UnitsData.convert('Kelvins', 'Hartrees', equivalences=('thermal',))
        self.assertAlmostEqual(float(np.mean(sim._ke(sim._mass, sim.velocities)))/expected, 1., delta=.04)
        projected = mapping.project_velocities(sim.coords, sim.velocities)
        np.testing.assert_allclose(projected, sim.velocities, atol=1.e-16)

    def test_checkpoint_restart_and_reference_validation(self):
        full, mapping, potential = self.interacting()
        full.propagate(35)
        with tempfile.TemporaryDirectory(prefix='rigid-md-') as folder:
            filename = str(Path(folder)/'rigid.npz')
            split, _, _ = self.interacting(trajectory_file=filename, flush_every=3)
            split.propagate(13)
            split.close()
            resumed = AIMDSimulator.restart(filename, potential.forces,
                                            step_predictor=RigidBodyStepPredictor(mapping))
            resumed.propagate(22)
            np.testing.assert_array_equal(resumed.coords, full.coords)
            np.testing.assert_array_equal(resumed.velocities, full.velocities)
            self.assertEqual(resumed._n_dof, 12)
            self.assertFalse(resumed._recenter_positions)
            resumed.close()
            changed = CoarseGrainedMapping(mapping.groups, mapping.atom_masses,
                                           reference_coordinates=mapping.reference_coordinates+[.01, 0., 0.])
            with self.assertRaisesRegex(ValueError, 'same rigid'):
                AIMDSimulator.restart(filename, potential.forces, step_predictor=RigidBodyStepPredictor(changed))

    def test_rigid_site_bias_keeps_step_based_deposition(self):
        mapping = self.mapping()
        bias = RMSDBiasPotential(lambda c: np.zeros_like(c), height=0., stride=2)
        with self.assertRaisesRegex(ValueError, 'site_force_function'):
            mapping.setup_AIMD(self.reference, bias)
        sim = mapping.setup_AIMD(self.reference, site_force_function=bias,
                                 angular_velocities=[[.1, .2, .3]], recenter=False, timestep=.01)
        for _ in range(3):
            sim.get_forces(sim.coords)
        self.assertEqual(bias._call_count, 0)
        sim.propagate(7)
        self.assertEqual(bias._call_count, 7)
        self.assertEqual(bias._history_pointer, 3)
        mapping.map_orientations(sim.coords)

    def test_flexible_mode_and_rigid_validation(self):
        mapping = self.mapping()
        flexible = mapping.setup_AIMD(self.reference, self.zeros, rigid=False)
        self.assertEqual(flexible.coords.shape, (1, 1, 3))
        rigid = CoarseGrainedMapping([range(4)], self.masses).setup_AIMD(self.reference, self.zeros, rigid=True)
        self.assertEqual(rigid._n_dof, 3)
        for options in ({'remove_rotation': True}, {'internals': []}, {'step_predictor': 'velocity-verlet'}):
            with self.assertRaises((ValueError, IndexError)):
                mapping.setup_AIMD(self.reference, self.zeros, **options)
        distorted = self.reference.copy()
        distorted[1, 0] += .01
        with self.assertRaisesRegex(ValueError, 'rigid transform'):
            mapping.setup_AIMD(distorted, self.zeros)
        with self.assertRaises(ValueError):
            mapping.reconstruct_positions(mapping.map_positions(self.reference), np.diag([-1., 1., 1.])[None])


if __name__ == '__main__':
    unittest.main()
