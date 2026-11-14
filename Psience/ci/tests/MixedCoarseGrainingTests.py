import tempfile
from pathlib import Path
import unittest
import numpy as np
from McUtils.Data import UnitsData
from Psience.AIMD import AIMDSimulator, CoarseGrainedMapping, PairwisePotential, RigidBodyStepPredictor
from Psience.Molecools import Molecule


class MixedCoarseGrainingTests(unittest.TestCase):
    source = np.array([[-2.5, 0., 0.], [-1.3, .1, 0.], [-2.7, .8, .2],
                       [2.1, -.5, .4], [2.3, -.4, .4], [2.6, -.7, .3],
                       [.9, 2.1, -.1], [1.1, 2.3, .1]])
    source_masses = np.array([2., 3., 4., 1., 2., 3., 4., 5.])
    groups = ([0, 1, 2], [3, 4, 5], [6, 7])

    def mapping(self):
        return CoarseGrainedMapping(self.groups, self.source_masses,
                                   reference_coordinates=self.source, rigid=[True, False, False])

    def simulation(self, **options):
        mapping = self.mapping()
        pairs = [(int(i), int(j)) for a, g in enumerate(mapping.site_groups)
                 for h in mapping.site_groups[a+1:] for i in g for j in h]
        potential = PairwisePotential(lambda r: .015*(r-3.)**2, lambda r: .03*(r-3.), pairs=pairs)
        velocities = np.array([[.02, -.01, 0.]]*3 + [[-.01, .02, .01]]*3 + [[.01, -.02, -.01]]*2)
        sim = mapping.setup_AIMD(self.source, site_force_function=potential.forces,
                                 velocities=velocities, angular_velocities=[[.1, .2, -.15], [0., 0., 0.], [0., 0., 0.]],
                                 timestep=.005, recenter=False, track_velocities=True,
                                 track_kinetic_energy=True, **options)
        return sim, mapping, potential

    @staticmethod
    def momenta(sim):
        p = sim.masses[:, None]*sim.velocities
        return p.sum(axis=-2), np.cross(sim.coords, p).sum(axis=-2)

    def test_multi_atom_beads_are_actually_collapsed_in_the_same_simulation(self):
        sim, mapping, potential = self.simulation()
        self.assertEqual(sim.coords.shape, (1, 5, 3))  # 3 rigid sites + 2 beads, from 8 atoms
        np.testing.assert_array_equal(mapping.rigid_groups, [True, False, False])
        np.testing.assert_allclose(sim.masses, [2., 3., 4., 6., 9.])
        np.testing.assert_array_equal(mapping.site_sources, [0, 1, 2, -1, -1])
        np.testing.assert_allclose(mapping.map_positions(sim.coords)[0], mapping.map_positions(self.source))
        np.testing.assert_allclose(mapping.map_velocities(sim.velocities)[0],
                                   mapping.map_velocities(np.array([[.02, -.01, 0.]]*3 + [[-.01, .02, .01]]*3 + [[.01, -.02, -.01]]*2)), atol=1.e-14)
        self.assertEqual(sim._n_dof, 12)
        forces, torques = mapping.map_wrenches(sim.coords, potential.forces(sim.coords))
        self.assertGreater(np.linalg.norm(torques[0, 0]), 1.e-5)
        np.testing.assert_allclose(torques[0, 1:], 0.)
        np.testing.assert_allclose(forces.sum(axis=-2), 0., atol=1.e-14)

    def test_coupled_motion_preserves_rigid_shape_while_bead_distances_change(self):
        sim, mapping, potential = self.simulation()
        initial_coords, initial_velocities = sim.coords.copy(), sim.velocities.copy()
        energy = potential.energy(sim.coords)+sim._ke(sim._mass, sim.velocities)
        momenta = self.momenta(sim)
        before = mapping.map_positions(sim.coords)
        rigid = mapping.site_groups[0]
        distances = np.linalg.norm(sim.coords[..., rigid, None, :]-sim.coords[..., None, rigid, :], axis=-1)
        sim.propagate(300)
        after = mapping.map_positions(sim.coords)
        self.assertGreater(abs(np.linalg.norm(after[0, 1]-after[0, 2])-np.linalg.norm(before[0, 1]-before[0, 2])), 1.e-4)
        np.testing.assert_allclose(np.linalg.norm(sim.coords[..., rigid, None, :]-sim.coords[..., None, rigid, :], axis=-1), distances, atol=2.e-13)
        np.testing.assert_allclose(potential.energy(sim.coords)+sim._ke(sim._mass, sim.velocities), energy, rtol=2.e-5)
        for actual, expected in zip(self.momenta(sim), momenta):
            np.testing.assert_allclose(actual, expected, atol=2.e-11)
        sim.dt = -sim.dt
        sim.propagate(300)
        np.testing.assert_allclose(sim.coords, initial_coords, atol=3.e-11)
        np.testing.assert_allclose(sim.velocities, initial_velocities, atol=3.e-11)

    def test_bead_body_orientation_dependent_force_and_torque_exchange(self):
        mapping = self.mapping()
        k, a = .03, .02
        def callback(centers, orientations):
            r, u = centers[..., 1, :]-centers[..., 0, :], orientations[..., 0, :, 0]
            f = -k*r+a*u
            forces = np.stack([-f, f, np.zeros_like(f)], axis=-2)
            torques = np.stack([a*np.cross(u, r), np.zeros_like(f), np.zeros_like(f)], axis=-2)
            return forces, torques
        sim = mapping.setup_AIMD(self.source, body_force_function=callback, recenter=False,
                                 timestep=.01, angular_velocities=[[.1, .2, .05], [0., 0., 0.], [0., 0., 0.]])
        def energy():
            centers, rotations = mapping.map_positions(sim.coords), mapping.map_orientations(sim.coords)
            r, u = centers[..., 1, :]-centers[..., 0, :], rotations[..., 0, :, 0]
            return sim._ke(sim._mass, sim.velocities)+.5*k*np.sum(r*r, axis=-1)-a*np.sum(u*r, axis=-1)
        before, momenta = energy(), self.momenta(sim)
        sim.propagate(150)
        np.testing.assert_allclose(energy(), before, rtol=2.e-5)
        for actual, expected in zip(self.momenta(sim), momenta):
            np.testing.assert_allclose(actual, expected, atol=2.e-11)
        with self.assertRaisesRegex(ValueError, 'point-bead'):
            mapping.pullback_wrenches(sim.coords, np.zeros((3, 3)), [[0., 0., 0.], [0., 0., 1.], [0., 0., 0.]])

    def test_mixed_checkpoint_restart_preserves_both_representations(self):
        full, mapping, potential = self.simulation()
        full.propagate(31)
        with tempfile.TemporaryDirectory(prefix='mixed-md-') as folder:
            filename = str(Path(folder)/'mixed.npz')
            split, _, _ = self.simulation(trajectory_file=filename, flush_every=3)
            split.propagate(12)
            split.close()
            resumed = AIMDSimulator.restart(filename, potential.forces, step_predictor=RigidBodyStepPredictor(mapping))
            resumed.propagate(19)
            np.testing.assert_array_equal(resumed.coords, full.coords)
            np.testing.assert_array_equal(resumed.velocities, full.velocities)
            self.assertEqual(len(resumed.masses), 5)
            resumed.close()

    def test_reordered_groups_and_bead_only_runs_use_consistent_layouts(self):
        mapping = CoarseGrainedMapping([[6, 7], [2, 0, 1], [5, 3, 4]], self.source_masses,
                                       reference_coordinates=self.source, rigid=[False, True, False])
        sim = mapping.setup_AIMD(self.source, lambda centers: -.03*centers, recenter=False, timestep=.01)
        np.testing.assert_allclose(mapping.map_positions(sim.coords)[0], mapping.map_positions(self.source))
        expected_force = mapping.pullback_forces(-.03*mapping.map_positions(sim.coords), representation='simulation')
        np.testing.assert_allclose(sim.get_forces(sim.coords), expected_force)
        sim.propagate(3)
        mapping.map_orientations(sim.coords)
        beads = CoarseGrainedMapping([[6, 7], [0, 1, 2], [3, 4, 5]], self.source_masses)
        ordinary = beads.setup_AIMD(self.source, lambda centers: -.03*centers, recenter=False, timestep=.01)
        self.assertEqual(ordinary.coords.shape, (1, 3, 3))
        x = ordinary.coords.copy()
        force = ordinary.get_forces(x)
        ordinary.step()
        np.testing.assert_allclose(ordinary.coords, x+.5*.01**2*force/ordinary.masses[:, None], atol=1.e-14)

    def test_mixed_langevin_counts_and_projects_only_physical_degrees(self):
        mapping = self.mapping()
        temperature, gamma, dt = 250., .1, .001
        for recenter, dofs in ((False, 12), (True, 9)):
            sim = mapping.setup_AIMD(np.broadcast_to(self.source, (1200, 8, 3)), lambda c: np.zeros_like(c),
                                     timestep=dt, recenter=recenter,
                                     thermostat={'type': 'langevin', 'target_temperature': temperature,
                                                 'friction': gamma, 'seed': 93})
            sim.step()
            self.assertEqual(sim._n_dof, dofs)
            expected = dofs*gamma*dt*temperature*UnitsData.convert('Kelvins', 'Hartrees', equivalences=('thermal',))
            self.assertAlmostEqual(float(np.mean(sim._ke(sim._mass, sim.velocities)))/expected, 1., delta=.05)
            np.testing.assert_allclose(mapping.project_velocities(sim.coords, sim.velocities), sim.velocities, atol=1.e-16)
            self.assertGreater(np.var(sim.velocities[:, 3]-sim.velocities[:, 4]), 0.)

    def test_rigidity_selector_and_reduced_inputs(self):
        mapping = self.mapping()
        molecule = Molecule(['H']*8, self.source, guess_bonds=False)
        molecular_mapping = CoarseGrainedMapping.from_molecule(molecule, self.groups, rigid=[True, False, False])
        np.testing.assert_array_equal(molecular_mapping.rigid_groups, mapping.rigid_groups)
        self.assertEqual(len(molecular_mapping.site_masses), 5)
        np.testing.assert_allclose(molecular_mapping.site_masses.sum(), molecule.atomic_masses.sum())
        sites = mapping.to_simulation(self.source)
        np.testing.assert_allclose(mapping.to_simulation(sites), sites)
        sim = mapping.setup_AIMD(sites, lambda c: np.zeros_like(c), velocities=np.zeros_like(sites), recenter=False)
        self.assertEqual(sim.coords.shape, (1, 5, 3))
        for flags in ([True, False], [1, 0, 0], 'rigid'):
            with self.assertRaises(ValueError):
                CoarseGrainedMapping(self.groups, self.source_masses, reference_coordinates=self.source, rigid=flags)


if __name__ == '__main__':
    unittest.main()
