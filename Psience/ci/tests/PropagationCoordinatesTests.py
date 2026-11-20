"""Layout, particle-edit and propagation checks using public AIMD interfaces."""
import tempfile
import unittest
import json
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from McUtils.Data import AtomData, UnitsData
from McUtils.Scaffolding import IndexedNumPyCheckpointer
from Psience.AIMD import PropagationCoordinates, AIMDSimulator, BrownianStepPredictor, PairwisePotential, MDThermostat


class PropagationCoordinatesTests(unittest.TestCase):
    def state(self, n=2, *, masses=None, types=None, diffusion=None, velocities=None, offset=0.):
        coords = np.arange(n*3, dtype=float).reshape(n, 3)/10+offset
        return PropagationCoordinates(coords, masses=masses, particle_types=types,
                                      diffusion=diffusion, velocities=velocities, atomic_structures=True)

    def assert_same_walkers(self, left, right):
        self.assertEqual(left.batch_shape, right.batch_shape)
        assert_array_equal(left.walker_ids, right.walker_ids)
        for i in range(left.n_walkers):
            a, b = left.select_walkers([i]), right.select_walkers([i])
            assert_array_equal(a.coords, b.coords)
            assert_array_equal(a.particle_ids, b.particle_ids)
            for name in ('atoms', 'masses', 'particle_types', 'diffusion', 'velocities', 'forces'):
                x, y = getattr(a, name), getattr(b, name)
                if x is None or y is None:
                    self.assertIsNone(x)
                    self.assertIsNone(y)
                else:
                    assert_array_equal(x, y)
            self.assertEqual(set(a.get_history()), set(b.get_history()))
            for key in a.get_history():
                assert_array_equal(a.get_history()[key], b.get_history()[key])

    def test_homogeneous_storage_is_one_regular_array(self):
        state = PropagationCoordinates(np.zeros((8, 2, 3)), masses=[1., 2.])
        self.assertTrue(state.is_homogeneous)
        self.assertEqual(len(state.chunks), 1)
        self.assertIs(state.chunks[0], state)
        self.assertIsInstance(state.coords, np.ndarray)
        self.assertEqual(state.coords.shape, (8, 2, 3))
        self.assertEqual(state.mass.shape, (1, 2, 1))
        with self.assertRaises(ValueError):
            state.coords[0, 0, 0] = 1.

    def test_atom_symbols_and_explicit_isotope_masses_are_preserved(self):
        state = PropagationCoordinates(np.zeros((2, 3)), atoms=['H', 'Cl'])
        conversion = UnitsData.convert('AtomicMassUnits', 'ElectronMass')
        assert_allclose(state.masses, [AtomData['H', 'Mass']*conversion, AtomData['Cl', 'Mass']*conversion])
        isotope = PropagationCoordinates(np.zeros((2, 3)), atoms=['H', 'Cl'], masses=[4., 8.])
        assert_array_equal(isotope.atoms, ['H', 'Cl'])
        assert_array_equal(isotope.masses, [4., 8.])

    def test_equal_count_different_layouts_are_separate_chunks(self):
        a = self.state(masses=[1., 2.], types=['A', 'B'])
        b = self.state(masses=[3., 2.], types=['A', 'B'], offset=10)
        c = self.state(masses=[1., 2.], types=['A', 'B'], offset=20)
        state = PropagationCoordinates.from_walkers([a, b, c])
        self.assertFalse(state.is_homogeneous)
        self.assertEqual(len(state.chunks), 2)
        assert_array_equal(state.chunks[0].walker_indices, [0, 2])
        assert_array_equal(state.chunks[1].walker_indices, [1])
        assert_array_equal(state.select_walkers([2]).coords, c.coords)
        with self.assertRaisesRegex(ValueError, 'inhomogeneous'):
            np.asarray(state)

    def test_particle_count_and_type_layout_both_control_chunking(self):
        state = PropagationCoordinates.from_walkers([
            self.state(types=['A', 'B']), self.state(1, types=['A']),
            self.state(types=['B', 'A'])])
        self.assertEqual(len(state.chunks), 3)
        self.assertEqual([c.n_particles for c in state.chunks], [2, 1, 2])

    def test_retyping_can_split_and_recombine_compatible_walkers(self):
        state = PropagationCoordinates.from_walkers([self.state(types=['A', 'B']) for _ in range(3)])
        changed = state.replace_particles(1, retype={'particle_types': ([0], ['LongType'])})
        self.assertEqual(len(changed.chunks), 2)
        self.assertEqual(changed.select_walkers([1]).particle_types[0], 'LongType')
        restored = changed.replace_particles(1, retype={'particle_types': ([0], ['A'])})
        self.assertTrue(restored.is_homogeneous)
        assert_array_equal(restored.walker_ids, [0, 1, 2])

    def test_remove_insert_keeps_all_fields_and_particle_identity_aligned(self):
        state = self.state(types=['A', 'B'], diffusion=[.2, .7], velocities=[[1., 2., 3.], [4., 5., 6.]])
        new = PropagationCoordinates([[9., 8., 7.]], particle_types=['C'], diffusion=[.9], velocities=[[7., 8., 9.]])
        changed = state.replace_particles(0, remove=[1], insert=new)
        assert_array_equal(changed.coords[0], [state.coords[0, 0], [9., 8., 7.]])
        assert_array_equal(changed.particle_types, ['A', 'C'])
        assert_array_equal(changed.diffusion, [.2, .9])
        assert_array_equal(changed.velocities[0], [[1., 2., 3.], [7., 8., 9.]])
        assert_array_equal(changed.particle_ids, [[0, 2]])
        assert_array_equal(state.particle_ids, [[0, 1]])

    def test_failed_edit_is_transactional(self):
        state = self.state(types=['A', 'B'], diffusion=[.2, .7])
        state.forces = np.ones_like(state.coords)
        state.set_history({'f_prev': np.full_like(state.coords, 3.)})
        before = state.copy()
        with self.assertRaisesRegex(ValueError, 'diffusion'):
            state.replace_particles(0, insert=PropagationCoordinates([[1., 1., 1.]], particle_types=['A']))
        self.assert_same_walkers(state, before)

    def test_only_edited_walkers_lose_force_and_predictor_history(self):
        state = PropagationCoordinates(np.zeros((3, 2, 3)), masses=[1., 2.], velocities=.1)
        state.forces = np.ones(state.shape)
        state.set_history({'f_prev': np.full(state.shape, 2.)})
        changed = state.replace_particles(1, remove=[1])
        self.assertIsNone(changed.select_walkers([1]).forces)
        self.assertEqual(changed.select_walkers([1]).get_history(), {})
        for i in (0, 2):
            assert_array_equal(changed.select_walkers([i]).forces, 1.)
            assert_array_equal(changed.select_walkers([i]).get_history()['f_prev'], 2.)

    def test_atomic_retyping_updates_element_mass_and_allows_explicit_override(self):
        state = PropagationCoordinates(np.zeros((2, 3)), atoms=['H', 'H'])
        changed = state.replace_particles(0, retype={'atoms': ([0], ['Cl'])})
        self.assertEqual(changed.atoms[0], 'Cl')
        expected = AtomData['Cl', 'Mass']*UnitsData.convert('AtomicMassUnits', 'ElectronMass')
        self.assertAlmostEqual(changed.masses[0], expected)
        override = state.replace_particles(0, retype={'atoms': ([0], ['Cl']), 'masses': ([0], [99.])})
        self.assertEqual(override.masses[0], 99.)

    def test_empty_walker_and_nonreused_ids(self):
        state = self.state(diffusion=[.2, .7])
        empty = state.replace_particles(0, remove=[0, 1])
        self.assertEqual(empty.shape, (1, 0, 3))
        restored = empty.replace_particles(0, insert=self.state(1, diffusion=[.4]))
        assert_array_equal(restored.particle_ids, [[2]])

    def test_invalid_particle_indices_are_rejected(self):
        state = self.state()
        for indices in ([.5], [-1], [2], [0, 0]):
            with self.subTest(indices=indices), self.assertRaises(ValueError):
                state.replace_particles(0, remove=indices)

    def test_chunk_values_and_selection_restore_logical_walker_order(self):
        state = PropagationCoordinates.from_walkers([self.state(2, offset=0), self.state(1, offset=10), self.state(2, offset=20)])
        values = state.map_values(lambda c: c.coords.sum(axis=(-2, -1)))
        assert_allclose(values, [1.5, 30.3, 121.5])
        selected = state.select_walkers([2, 0])
        assert_array_equal(selected.walker_ids, [2, 0])
        assert_array_equal(selected.coords[0], state.select_walkers([2]).coords[0])

    def test_snapshot_and_stacking_keep_historical_topology(self):
        state = self.state(diffusion=[.2, .7])
        before = state.snapshot()
        after = state.replace_particles(0, remove=[1]).snapshot()
        trajectory = PropagationCoordinates.stack([before, after])
        self.assertEqual(trajectory.batch_shape, (2, 1))
        self.assertFalse(trajectory.is_homogeneous)
        self.assertEqual([f.n_particles for f in trajectory.frames()], [2, 1])

    def test_checkpoint_roundtrip_keeps_ragged_metadata_fields_and_allocator(self):
        state = PropagationCoordinates.from_walkers([
            self.state(types=['A', 'B'], diffusion=[.2, .7]), self.state(1, types=['C'], diffusion=[.4])])
        state = state.map_chunks(lambda c: self._with_force_and_history(c))
        restored = PropagationCoordinates.from_checkpoint(state.to_checkpoint())
        self.assert_same_walkers(state, restored)
        addition = self.state(1, types=['A'], diffusion=[.1])
        changed = restored.replace_particles(0, remove=[1], insert=addition)
        assert_array_equal(changed.select_walkers([0]).particle_ids, [[0, 2]])

    @staticmethod
    def _with_force_and_history(chunk):
        out = chunk.copy()
        out.forces = np.ones(out.shape)
        out.set_history({'f_prev': 2*np.ones(out.shape)})
        return out


class ChunkedPropagationTests(unittest.TestCase):
    state = PropagationCoordinatesTests.state
    assert_same_walkers = PropagationCoordinatesTests.assert_same_walkers
    def test_brownian_chunks_use_aligned_diffusion_and_regular_force_inputs(self):
        walkers = [self.state(diffusion=[.2, .7]), self.state(1, diffusion=[.4]), self.state(diffusion=[.3, .8])]
        coords = PropagationCoordinates.from_walkers(walkers)
        seen = []
        def force(array):
            self.assertIsInstance(array, np.ndarray)
            seen.append(array.shape)
            return np.ones_like(array)
        def simulation(callback):
            return AIMDSimulator(None, coords, callback, timestep=.03,
                step_predictor=BrownianStepPredictor(1., thermal_energy=2., seed=7))
        driven, free = simulation(force), simulation(np.zeros_like)
        driven.step(); free.step()
        for i, old in enumerate(walkers):
            displacement = driven.coords.select_walkers([i]).coords-free.coords.select_walkers([i]).coords
            assert_allclose(displacement, np.broadcast_to(old.diffusion[None, :, None]*.03/2, old.shape), atol=1.e-15)
        self.assertTrue(seen)

    def test_diffusion_can_live_only_on_the_coordinate_structure(self):
        coords = PropagationCoordinates.from_walkers([self.state(diffusion=[.2, .7]), self.state(1, diffusion=[.4])])
        sim = AIMDSimulator(None, coords, np.zeros_like,
                           step_predictor=BrownianStepPredictor(thermal_energy=1., seed=5))
        sim.step()
        for i in range(coords.n_walkers):
            assert_array_equal(sim.coords.select_walkers([i]).diffusion, coords.select_walkers([i]).diffusion)

    def test_binding_missing_fields_recovers_the_homogeneous_fast_path(self):
        coords = PropagationCoordinates.from_walkers([
            self.state(diffusion=[.2, .2]), self.state()])
        self.assertFalse(coords.is_homogeneous)
        sim = AIMDSimulator(None, coords, np.zeros_like,
                           step_predictor=BrownianStepPredictor(.2, thermal_energy=1.))
        self.assertTrue(sim.coords.is_homogeneous)
        self.assertEqual(len(sim.coords.chunks), 1)

    def test_verlet_and_beeman_chunks_match_independent_walkers(self):
        for predictor in ('velocity-verlet', 'position-verlet', 'beeman'):
            walkers = [self.state(masses=[1., 2.], velocities=.1), self.state(1, masses=[3.], velocities=.2)]
            force = lambda x: -.2*x
            batch = AIMDSimulator(None, PropagationCoordinates.from_walkers(walkers), force,
                                  step_predictor=predictor, timestep=.03, recenter=False)
            independent = [AIMDSimulator(None, w, force, step_predictor=predictor, timestep=.03, recenter=False) for w in walkers]
            for _ in range(7):
                batch.step()
                for sim in independent:
                    sim.step()
            for i, sim in enumerate(independent):
                assert_array_equal(batch.coords.select_walkers([i]).coords, sim.coords.coords)
                assert_array_equal(batch.coords.select_walkers([i]).velocities, sim.velocities)

    def test_beeman_edit_preserves_unedited_walkers_force_history(self):
        a = self.state(masses=[1., 2.], velocities=.1)
        b = self.state(masses=[1., 2.], velocities=.2, offset=.7)
        force = lambda x: -.2*x
        batch = AIMDSimulator(None, PropagationCoordinates.from_walkers([a, b]), force,
                              step_predictor='beeman', timestep=.03, recenter=False)
        reference = AIMDSimulator(None, b, force, step_predictor='beeman', timestep=.03, recenter=False)
        for _ in range(6):
            batch.step(); reference.step()
        batch.coords = batch.coords.replace_particles(0, remove=[1])
        for _ in range(4):
            batch.step(); reference.step()
        assert_array_equal(batch.coords.select_walkers([1]).coords, reference.coords.coords)
        assert_array_equal(batch.coords.select_walkers([1]).velocities, reference.velocities)

    def test_fixed_indexed_pair_topology_requires_explicit_rebuild(self):
        potential = PairwisePotential(lambda r: .5*r*r, lambda r: r, pairs=[[0, 1]])
        coords = self.state(diffusion=[.2, .7])
        sim = AIMDSimulator(None, coords, potential.forces,
                           step_predictor=BrownianStepPredictor(1., thermal_energy=1.))
        with self.assertRaisesRegex(ValueError, 'topology'):
            sim.coords = sim.coords.replace_particles(0, remove=[0])
        self.assertEqual(sim.coords.n_particles, 2)

    def test_retyping_uses_current_types_without_mutating_shared_potential(self):
        potential = PairwisePotential(lambda r, k: .5*k*r*r, lambda r, k: k*r,
            pair_parameters={('A', 'A'): {'k': 1.}, ('A', 'B'): {'k': 3.}, ('B', 'B'): {'k': 5.}})
        state = PropagationCoordinates(np.array([[[0., 0., 0.], [1., 0., 0.]]]*2),
                                       particle_types=['A', 'A'], diffusion=0.)
        state = state.replace_particles(1, retype={'particle_types': ([1], ['B'])})
        sim = AIMDSimulator(None, state, potential.forces,
                           step_predictor=BrownianStepPredictor(0., thermal_energy=1.))
        forces = sim.get_forces(sim.coords)
        assert_array_equal(forces[0, :, 0], [1., -1.])
        assert_array_equal(forces[1, :, 0], [3., -3.])
        self.assertIsNone(potential.particle_types)
        assert_allclose(potential.energy(state), [.5, 1.5])

    def test_ragged_checkpoint_and_trajectory_restart_after_particle_edit(self):
        initial = PropagationCoordinates.from_walkers([
            self.state(types=['A', 'B'], diffusion=[.2, .7]), self.state(1, types=['C'], diffusion=[.4])])
        force = lambda x: -.2*x
        def make(path=None):
            return AIMDSimulator(None, initial, force, timestep=.03,
                step_predictor=BrownianStepPredictor(1., thermal_energy=1., seed=77), trajectory_file=path)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'ragged.nptar'
            whole, split = make(), make(path)
            for sim in (whole, split):
                sim.propagate(3)
                sim.coords = sim.coords.replace_particles(0, remove=[1])
            split.flush()  # One walker's force/history cache is intentionally absent.
            resumed = AIMDSimulator.restart(path, force,
                step_predictor=BrownianStepPredictor(1., thermal_energy=1., seed=999))
            whole.propagate(4); resumed.propagate(4)
            self.assert_same_walkers(whole.coords, resumed.coords)
            a = whole.extract_trajectory(flatten=False)
            b = resumed.extract_trajectory(flatten=False)
            self.assertEqual(a.batch_shape, (8, 2))
            self.assert_same_walkers(a, b)
            self.assertEqual(a.frames()[0].select_walkers([0]).n_particles, 2)
            self.assertEqual(a.frames()[-1].select_walkers([0]).n_particles, 1)

    def test_mass_dependent_thermostat_uses_each_chunks_dofs(self):
        coords = PropagationCoordinates.from_walkers([
            self.state(2, masses=[1., 2.], velocities=.1), self.state(1, masses=[3.], velocities=.2)])
        sim = AIMDSimulator(None, coords, np.zeros_like, recenter=False,
                            thermostat='rescale', target_temperature=300.)
        sim.step()
        kb = UnitsData.convert('Kelvins', 'Hartrees', equivalences=('thermal',))
        for chunk in sim.coords.chunks:
            assert_allclose(chunk.temperature(chunk.velocities, kb), 300.)

    def test_array_returning_position_hook_preserves_metadata_and_refreshes_forces(self):
        class PositionHook(MDThermostat):
            def apply_thermostat(self, positions, velocities, sim=None):
                return np.asarray(positions)+.1, velocities
        coords = self.state(masses=[1., 2.], types=['A', 'B'], velocities=.1)
        sim = AIMDSimulator(None, coords, lambda x: -x, recenter=False,
                            thermostat=PositionHook(target_temperature=1.))
        sim.step()
        self.assertIsInstance(sim.coords, PropagationCoordinates)
        assert_array_equal(sim.coords.particle_types, ['A', 'B'])
        assert_array_equal(sim.coords.forces, -sim.coords.coords)

    def test_empty_brownian_walker_remains_propagatable(self):
        coords = self.state(diffusion=[.2, .7]).replace_particles(0, remove=[0, 1])
        sim = AIMDSimulator(None, coords, np.zeros_like,
                           step_predictor=BrownianStepPredictor(1., thermal_energy=1.))
        sim.propagate(2)
        self.assertEqual(sim.coords.shape, (1, 0, 3))

    def test_regular_coordinate_trajectories_do_not_use_molecular_embedding(self):
        sim = AIMDSimulator([2., 3.], np.zeros((4, 2)), np.zeros_like,
                            atomic_structures=False, velocities=.1)
        sim.propagate(2)
        trajectory = sim.extract_trajectory(flatten=False)
        self.assertIsInstance(trajectory, PropagationCoordinates)
        self.assertEqual(trajectory.shape, (3, 4, 2))
        with self.assertRaisesRegex(ValueError, 'Cartesian'):
            sim.extract_trajectory(embed=True)

    def test_legacy_brownian_format2_recovers_diffusion_and_trajectory(self):
        diffusion, dt = [.2, .7], .03
        force = lambda x: -.2*x
        def make(seed):
            return AIMDSimulator(None, np.zeros((2, 3)), force, timestep=dt,
                step_predictor=BrownianStepPredictor(diffusion, thermal_energy=1., seed=seed))
        whole, split = make(42), make(42)
        whole.propagate(9); split.propagate(4)
        config = dict(format=2, masses=None, has_velocities=False, atomic_structures=True,
            timestep=dt, sampling_rate=1, track_kinetic_energy=False, track_velocities=False,
            target_temperature=None, remove_rotation=False, recenter=False,
            thermostat=None, step_predictor='brownian')
        predictor = split.step_predictor.get_state()
        meta = dict(steps=4, chunks=1, frames=5, forces_valid=True,
                    predictor_keys=list(predictor), bias=None, thermostat=None)
        def packed(value):
            return np.frombuffer(json.dumps(value).encode(), dtype=np.uint8).copy()
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'brownian_v2.nptar'
            with IndexedNumPyCheckpointer(path) as ck:
                ck['config'], ck['state/meta'] = packed(config), packed(meta)
                ck['state/coords'], ck['state/forces'] = split.coords.coords, split.coords.forces
                ck['frames/000000/coords'] = np.array(split.trajectory)
                for name, value in predictor.items():
                    ck['state/predictor/'+name] = value
            resumed = AIMDSimulator.restart(path, force,
                step_predictor=BrownianStepPredictor(diffusion, thermal_energy=1., seed=999))
            resumed.propagate(5)
            self.assert_same_walkers(whole.coords, resumed.coords)
            self.assert_same_walkers(whole.extract_trajectory(flatten=False), resumed.extract_trajectory(flatten=False))


if __name__ == '__main__':
    unittest.main()
