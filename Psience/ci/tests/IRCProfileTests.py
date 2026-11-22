"""Reaction-profile integration, molecular projection, and evaluator unit checks."""
import unittest
import warnings

import numpy as np
from numpy.testing import assert_allclose

from McUtils.Data import UnitsData
from Psience.Molecools import Molecule
from Psience.Reactions import (IRCProfileGenerator, QRCProfileGenerator,
                               ProfileGenerator, Reaction, ReactionPathOptimizer)


def bond_potential(distance_units='BohrRadius', energy_units='Hartrees', orders=None):
    to_bohr = UnitsData.convert(distance_units, 'BohrRadius')
    energy_factor = UnitsData.convert('Hartrees', energy_units)

    def evaluate(coords, order=0):
        if orders is not None:
            orders.append(order)
        points = coords * to_bohr
        delta = points[..., 1, :] - points[..., 0, :]
        radius = np.linalg.norm(delta, axis=-1)
        unit = delta / radius[..., None]
        stretch = radius - 2
        if order == 0:
            return (stretch ** 2 - 1) ** 2 * energy_factor
        first = 4 * stretch * (stretch ** 2 - 1)
        if order == 1:
            grad = first[..., None] * unit
            return np.concatenate([-grad, grad], axis=-1) * energy_factor * to_bohr
        if order == 2:
            second = 12 * stretch ** 2 - 4
            block = ((second - first / radius)[..., None, None]
                     * unit[..., :, None] * unit[..., None, :]
                     + (first / radius)[..., None, None] * np.eye(3))
            return np.concatenate([
                np.concatenate([block, -block], axis=-1),
                np.concatenate([-block, block], axis=-1)
            ], axis=-2) * energy_factor * to_bohr ** 2
        raise ValueError(order)
    return evaluate


def molecule(distance=2., distance_units='BohrRadius', energy_units='Hartrees', orders=None):
    return Molecule(
        ['H', 'He'], [[-distance / 2, 0., 0.], [distance / 2, 0., 0.]],
        masses=[1., 4.], bonds=[[0, 1, 1]], guess_bonds=False,
        energy_evaluator=dict(
            potential_function=bond_potential(distance_units, energy_units, orders),
            distance_units=distance_units, property_units=energy_units,
            analytic_derivative_order=2, reembed_cartesians=False
        )
    )


def bond_lengths(images):
    coords = np.asarray([image.coords for image in images])
    return np.linalg.norm(coords[:, 1] - coords[:, 0], axis=-1)


class IRCProfileTests(unittest.TestCase):
    def test_flat_exports_registry_and_both_branches(self):
        ts = molecule()
        generator = ProfileGenerator.resolve(ts, profile_generator='irc')
        self.assertIsInstance(generator, IRCProfileGenerator)
        self.assertIs(ProfileGenerator.get_profile_generators()['gs2'], IRCProfileGenerator)
        self.assertIs(ProfileGenerator.get_profile_generators()['reaction-path'], ReactionPathOptimizer)
        images, info = generator.generate(return_info=True, tol=1e-5, logger=False)
        self.assertTrue(info['converged'])
        self.assertEqual(info['method'], 'gs2')
        self.assertTrue(all(isinstance(image, Molecule) for image in images))
        radii = bond_lengths(images)
        assert_allclose(sorted(radii[[0, -1]]), [1., 3.], atol=1e-5)
        ts_index = info['transition_state_index']
        assert_allclose(np.asarray(images[ts_index].coords), np.asarray(ts.coords))
        self.assertEqual(np.count_nonzero(np.isclose(radii, 2., atol=1e-10)), 1)
        self.assertLess(info['distances'][0], 0)
        self.assertGreater(info['distances'][-1], 0)
        assert_allclose(info['distances'][ts_index], 0)
        energies = generator.evaluate_profile_energies(images)
        self.assertTrue(np.all(np.diff(energies[:ts_index + 1]) >= -1e-12))
        self.assertTrue(np.all(np.diff(energies[ts_index:]) <= 1e-12))
        assert_allclose(generator.evaluate_profile_distances(images)[[0, -1]], [0., 1.])
        # The molecular projector removes translation without changing the COM.
        centers = np.average(np.asarray([image.coords for image in images]), axis=1, weights=[1., 4.])
        assert_allclose(centers, np.broadcast_to([.6, 0., 0.], centers.shape), atol=1e-10)

    def test_initial_hessian_is_shared_by_both_branches(self):
        orders = []
        generator = ProfileGenerator.resolve(molecule(orders=orders), profile_generator='irc')
        generator.generate(return_info=True, max_iterations=2, logger=False)
        self.assertEqual(orders.count(2), 1)

    def test_gs2_is_preconditioned_with_the_saddle_hessian(self):
        from unittest import mock
        from McUtils.Numputils import SphericalGradientFollowingStepFinder
        init = SphericalGradientFollowingStepFinder.__init__
        paths = {}
        for name, finder_options in [('default', None), ('off', dict(initial_hessian=None))]:
            seen = []

            def record(self, *args, **kwargs):
                seen.append(kwargs.get('initial_hessian'))
                init(self, *args, **kwargs)
            with mock.patch.object(SphericalGradientFollowingStepFinder, '__init__', record):
                generator = ProfileGenerator.resolve(molecule(), profile_generator='irc')
                images, info = generator.generate(return_info=True, step_finder_options=finder_options,
                                                  logger=False)
            self.assertTrue(info['converged'])
            self.assertEqual(len(seen), 2)  # one finder, and one carried Hessian, per branch
            if name == 'off':
                self.assertTrue(all(h is None for h in seen))
            else:
                for hess in seen:
                    # mass-weighted and projected: only the stretch survives, with negative curvature
                    assert_allclose(hess, hess.T)
                    vals = np.linalg.eigvalsh(hess)
                    self.assertEqual(np.count_nonzero(vals < -1e-8), 1)
                    self.assertEqual(np.count_nonzero(np.abs(vals) > 1e-8), 1)
            paths[name] = np.asarray([image.coords for image in images])
        self.assertEqual(paths['default'].shape, paths['off'].shape)
        assert_allclose(paths['default'], paths['off'], atol=1e-8)

    def test_generate_resolves_evaluator_specifications(self):
        ts = molecule()
        generator = ProfileGenerator.resolve(ts, profile_generator='irc')
        evaluator = dict(potential_function=bond_potential(),
                         distance_units='BohrRadius', property_units='Hartrees',
                         analytic_derivative_order=2, reembed_cartesians=False)
        images, info = generator.generate(energy_evaluator=evaluator, max_iterations=1,
                                          return_info=True, logger=False)
        energy = generator.evaluate_profile_energies(images, energy_evaluator=evaluator)
        self.assertTrue(np.all(np.isfinite(energy)))
        self.assertFalse(info['converged'])

    def test_evaluator_distance_and_energy_units_give_same_path(self):
        paths = []
        energies = []
        for distance_units, energy_units in [('BohrRadius', 'Hartrees'), ('Angstroms', 'Kilocalories/Mole')]:
            ts = molecule(distance_units=distance_units, energy_units=energy_units)
            generator = ProfileGenerator.resolve(ts, profile_generator='irc')
            images, info = generator.generate(return_info=True, logger=False)
            self.assertTrue(info['converged'])
            paths.append(np.asarray([image.coords for image in images]))
            energies.append(generator.evaluate_profile_energies(images))
        assert_allclose(paths[0], paths[1], atol=1e-9)
        assert_allclose(energies[0], energies[1], atol=1e-11)

    def test_reaction_profile_entry_point(self):
        ts = molecule()
        reaction = Reaction([molecule(1.)], [molecule(3.)])
        generator = reaction.get_profile_generator('irc', transition_state=ts)
        self.assertIsInstance(generator, IRCProfileGenerator)
        self.assertIs(generator.transition_state, ts)
        images, info = generator.generate(direction='forward', return_info=True,
                                          max_iterations=1, logger=False)
        self.assertEqual(set(info['branches']), {'forward'})
        self.assertEqual(len(images), 3)
        with self.assertRaisesRegex(ValueError, 'requires transition_state'):
            reaction.get_profile_generator('irc')

    def test_explicit_mode_and_reverse_orientation(self):
        orders = []
        ts = molecule(orders=orders)
        mode = np.array([[-1., 0., 0.], [.25, 0., 0.]])
        generator = ProfileGenerator.resolve(ts, profile_generator='irc', initial_direction=mode)
        for direction, sign in [('forward', 1), ('reverse', -1), ('backward', -1)]:
            images, info = generator.generate(direction=direction, return_info=True,
                                              max_iterations=1, logger=False)
            self.assertEqual(info['transition_state_index'], 0)
            self.assertEqual(np.sign(bond_lengths(images)[1] - 2), sign)
            self.assertEqual(np.sign(info['distances'][-1]), sign)
            expected = sign * .01 * mode / np.linalg.norm(mode * np.sqrt([[1.], [4.]]))
            assert_allclose(np.asarray(images[1].coords) - np.asarray(ts.coords), expected, atol=1e-14)
        self.assertNotIn(2, orders)

    def test_saddle_initialization_belongs_to_the_molecular_generator(self):
        generator = ProfileGenerator.resolve(molecule(2.2), profile_generator='irc')
        with self.assertRaisesRegex(ValueError, 'not stationary'):
            generator.generate()
        ts = molecule()
        generator = ProfileGenerator.resolve(ts, profile_generator='irc')
        for options in (dict(initial_direction=np.zeros((2, 3))),
                        dict(initial_direction=np.zeros((1, 3))),
                        dict(initial_step=0), dict(saddle_tolerance=0),
                        dict(eigenvalue_tolerance=0), dict(max_iterations=0)):
            with self.subTest(options=options), self.assertRaises(ValueError):
                generator.generate(**options)
        base_potential = bond_potential()
        for sign in (1., -1.):
            def wrong_hessian(coords, order=0):
                if order == 2:
                    return np.broadcast_to(sign * np.eye(6), coords.shape[:-2] + (6, 6))
                return base_potential(coords, order=order)
            evaluator = dict(potential_function=wrong_hessian, distance_units='BohrRadius',
                             property_units='Hartrees', analytic_derivative_order=2,
                             reembed_cartesians=False)
            unprojected = ProfileGenerator.resolve(ts, profile_generator='irc',
                                                   remove_translation_rotations=False)
            with self.assertRaisesRegex(ValueError, 'exactly one negative'):
                unprojected.generate(energy_evaluator=evaluator)

    def test_profile_status_checks_the_actual_last_geometry(self):
        generator = ProfileGenerator.resolve(molecule(2.2), profile_generator='irc',
                                             mass_weighted=False, direction='forward')
        # the legacy gradient-only tol is checked at the final geometry; the
        # evaluator's default check would also test the last step's energy change
        images, info = generator.generate(
            start_from_saddle=False, max_iterations=1, tol=1e-6,
            step_size=.8 / np.sqrt(2), return_info=True, logger=False
        )
        self.assertTrue(info['converged'])
        self.assertEqual(len(images), 2)
        assert_allclose(bond_lengths(images)[-1], 3., atol=1e-12)
        self.assertLess(info['branches']['forward']['error'], 1e-6)

    def test_nonstationary_cartesian_path_and_overrides(self):
        generator = ProfileGenerator.resolve(
            molecule(2.2), profile_generator='irc', mass_weighted=False,
            direction='forward', optimizer_settings=dict(max_iterations=1)
        )
        images, info = generator.generate(
            start_from_saddle=False, return_info=True,
            optimizer_settings=dict(max_iterations=3), max_iterations=4, logger=False
        )
        self.assertEqual(len(images), 5)
        self.assertFalse(info['converged'])
        self.assertEqual(info['branches']['forward']['iterations'], 4)
        displacement = np.asarray(images[1].coords) - np.asarray(images[0].coords)
        assert_allclose(displacement[0], -displacement[1], atol=1e-12)

    def test_unfinished_profile_warns_or_returns_status(self):
        generator = ProfileGenerator.resolve(molecule(), profile_generator='irc')
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            images = generator.generate(max_iterations=1, logger=False)
        self.assertEqual(len(images), 5)
        self.assertTrue(any('iteration limit' in str(w.message) for w in caught))
        images, info = generator.generate(max_iterations=1, return_info=True, logger=False)
        self.assertFalse(info['converged'])
        self.assertFalse(info['branches']['reverse']['converged'])
        self.assertGreater(info['branches']['forward']['error'], 0)

    def test_transition_state_selection_and_invalid_options(self):
        ts = molecule()
        generator = ProfileGenerator.resolve(
            molecule(1.), molecule(3.), profile_generator='irc', ts_guesses=[ts]
        )
        self.assertIs(generator.transition_state, ts)
        for options in (dict(ts_guesses=[]), dict(transition_state=ts, ts_guesses=[ts]),
                        dict(internals=[])):
            with self.subTest(options=options), self.assertRaises(ValueError):
                ProfileGenerator.resolve(ts, profile_generator='irc', **options)
        with self.assertRaisesRegex(ValueError, 'direction'):
            generator.generate(direction='sideways')
        with self.assertRaisesRegex(ValueError, 'nonstationary'):
            generator.generate(start_from_saddle=False)

    def test_gs2_alias_and_explicit_euler_heun_method(self):
        ts = molecule()
        generator = ProfileGenerator.resolve(ts, profile_generator='gs2')
        for method in ('gs2', 'gonzalez-schlegel', 'gradient-following'):
            images, info = generator.generate(method=method, return_info=True, logger=False)
            self.assertTrue(info['converged'])
            self.assertEqual(info['profile_type'], 'irc')
            assert_allclose(sorted(bond_lengths(images)[[0, -1]]), [1., 3.], atol=1e-5)

    def test_corrector_options_are_separate_from_runner_settings(self):
        generator = ProfileGenerator.resolve(
            molecule(), profile_generator='gs2',
            step_finder_options=dict(step_size=.02, correction_tolerance=1e-7),
            optimizer_settings=dict(max_iterations=2)
        )
        images, info = generator.generate(return_info=True, logger=False)
        self.assertFalse(info['converged'])
        self.assertEqual(info['branches']['forward']['iterations'], 2)
        self.assertEqual(len(images), 7)

    def test_seed_must_leave_the_saddle_stopping_neighborhood(self):
        for name in ('gs2', 'qrc'):
            generator = ProfileGenerator.resolve(molecule(), profile_generator=name)
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, 'seed is still within'):
                generator.generate(tol=.1, return_info=True, logger=False)

    def test_norm_error_metric_matches_the_final_reported_gradient(self):
        generator = ProfileGenerator.resolve(molecule(), profile_generator='gs2')
        images, info = generator.generate(
            direction='forward', return_info=True, use_max_for_error=False,
            max_iterations=1, logger=False
        )
        coords = np.asarray(images[-1].coords).reshape(1, -1)
        gradient = np.asarray(generator.energy_evaluator.evaluate(
            coords.reshape(1, 2, 3), order=[1]
        )[0]).reshape(1, -1)
        weighted = gradient / np.sqrt(np.repeat([1., 4.], 3))
        assert_allclose(info['branches']['forward']['error'], np.linalg.norm(weighted), atol=1e-12)

    def test_profile_distances_handle_empty_and_single_image(self):
        ts = molecule()
        generator = ProfileGenerator.resolve(ts, profile_generator='irc')
        self.assertEqual(len(generator.evaluate_profile_distances([])), 0)
        self.assertEqual(len(generator.evaluate_profile_energies([])), 0)
        assert_allclose(generator.evaluate_profile_distances([ts]), [0.])
        # The distances use sqrt(AMU)*Bohr rather than electron-mass units.
        displaced = ts.modify(coords=np.asarray(ts.coords) + [[.1, 0., 0.], [0., 0., 0.]])
        assert_allclose(generator.evaluate_profile_distances([ts, displaced], normalize=False), [0., .1])


class QRCProfileTests(unittest.TestCase):
    def test_public_dispatch_and_two_endpoint_relaxations(self):
        generator = ProfileGenerator.resolve(molecule(), profile_generator='qrc')
        self.assertIsInstance(generator, QRCProfileGenerator)
        images, info = generator.generate(return_info=True, logger=False)
        self.assertTrue(info['converged'], info)
        self.assertEqual(info['profile_type'], 'qrc')
        self.assertEqual(info['method'], 'quasi-newton')
        assert_allclose(sorted(bond_lengths(images)[[0, -1]]), [1., 3.], atol=1e-5)
        index = info['transition_state_index']
        assert_allclose(np.asarray(images[index].coords), np.asarray(generator.transition_state.coords))
        self.assertEqual(np.count_nonzero(np.isclose(bond_lengths(images), 2., atol=1e-10)), 1)
        self.assertLess(info['distances'][0], 0)
        self.assertGreater(info['distances'][-1], 0)

    def test_reaction_entry_and_existing_minimizer_selection(self):
        reaction = Reaction([molecule(1.)], [molecule(3.)])
        generator = reaction.get_profile_generator('qrc', transition_state=molecule())
        images, info = generator.generate(method='gradient-descent',
                                          return_info=True, logger=False)
        self.assertTrue(info['converged'])
        self.assertEqual(info['method'], 'gradient-descent')
        assert_allclose(sorted(bond_lengths(images)[[0, -1]]), [1., 3.], atol=1e-5)
        with self.assertRaisesRegex(ValueError, 'unknown QRC method'):
            generator.generate(method='gs2')

    def test_seed_with_explicit_mode_needs_no_hessian(self):
        orders = []
        generator = ProfileGenerator.resolve(
            molecule(orders=orders), profile_generator='qrc',
            initial_direction=[[-1., 0., 0.], [.25, 0., 0.]]
        )
        images, info = generator.generate(max_iterations=1, return_info=True, logger=False)
        self.assertNotIn(2, orders)
        self.assertFalse(info['converged'])
        self.assertEqual(len(images), 5)
        self.assertGreater(info['branches']['forward']['error'], 0)

    def test_step_finder_options_and_runner_overrides(self):
        generator = ProfileGenerator.resolve(
            molecule(), profile_generator='qrc',
            step_finder_options=dict(approximation_type='bfgs', line_search=False),
            optimizer_settings=dict(max_iterations=1)
        )
        images, info = generator.generate(
            direction='forward', optimizer_settings=dict(max_iterations=2),
            max_iterations=3, max_displacement_norm=.02,
            return_info=True, logger=False
        )
        self.assertEqual(info['branches']['forward']['iterations'], 3)
        self.assertEqual(len(images), 5)
        with self.assertRaisesRegex(ValueError, 'step_size applies to IRC'):
            generator.generate(step_size=.1)

    def test_qrc_is_only_a_molecular_workflow(self):
        import inspect
        from McUtils.Numputils import iterative_step_minimize
        optimizer_module = inspect.getmodule(iterative_step_minimize)
        self.assertIsNone(optimizer_module.lookup_method_name('qrc'))
        generator = ProfileGenerator.resolve(molecule(), profile_generator='qrc')
        with self.assertRaisesRegex(ValueError, 'requires transition_state'):
            ProfileGenerator.resolve(molecule(1.), molecule(3.), profile_generator='qrc')
        with self.assertRaisesRegex(ValueError, 'not stationary'):
            generator.generate(transition_state=molecule(2.2))


if __name__ == '__main__':
    unittest.main()
