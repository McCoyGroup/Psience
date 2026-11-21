"""Pipeline registration, stage handoffs, option inheritance, and native refinements."""
import inspect
from pathlib import Path
import tempfile
import warnings
import unittest
from types import SimpleNamespace
from unittest import mock

import numpy as np
from numpy.testing import assert_allclose

from Psience.Molecools import Molecule
from Psience.Reactions import (ProfileGenerator, CompositeProfileGenerator,
                               RelaxedScanProfileGenerator, ReactionPathOptimizer,
                               Reaction)


def potential(calls=None, shift=0.):
    def evaluate(coords, order=0):
        if calls is not None:
            calls.append(order)
        x, y, z = np.moveaxis(coords[..., 0, :], -1, 0)
        residual = y - .6 * x ** 2
        if order == 0:
            return (x ** 2 - 1) ** 2 + 2 * residual ** 2 + z ** 2 / 2 + shift
        if order == 1:
            return np.stack([4*x*(x*x - 1) - 4.8*x*residual, 4*residual, z], axis=-1)
        hessian = np.zeros(x.shape + (3, 3))
        hessian[..., 0, 0] = 12*x*x - 4 - 4.8*residual + 5.76*x*x
        hessian[..., 0, 1] = hessian[..., 1, 0] = -4.8*x
        hessian[..., 1, 1] = 4
        hessian[..., 2, 2] = 1
        return hessian
    return evaluate


def evaluator(calls=None, shift=0.):
    return dict(potential_function=potential(calls, shift), analytic_derivative_order=2,
                distance_units='BohrRadius', property_units='Hartrees', reembed_cartesians=False)


def molecule(x=-1., y=.6):
    return Molecule(['H'], [[x, y, 0.]], bonds=[], guess_bonds=False,
                    energy_evaluator=evaluator())


def scan_displacement(coords, displacement):
    result = coords.copy()
    result[..., 0, 0] += displacement[0]
    return result


def scan_projection(coords):
    return np.diag([0., 1., 1.])


def two_barriers(coords, order=0):
    x, y, z = np.moveaxis(coords[..., 0, :], -1, 0)
    if order == 0:
        return x**6/6 - 5*x**4/4 + 2*x*x + .1*x + (y*y + z*z)/2
    if order == 1:
        return np.stack([x**5 - 5*x**3 + 4*x + .1, y, z], axis=-1)
    result = np.zeros(x.shape + (3, 3))
    result[..., 0, 0] = 5*x**4 - 15*x*x + 4
    result[..., 1, 1] = result[..., 2, 2] = 1
    return result


class RecordingGenerator(ProfileGenerator):
    def __init__(self, reactant, product=None, *, converged=True, mutate=False, **options):
        super().__init__(reactant)
        self.product = product
        self.converged = converged
        self.mutate = mutate
        self.options = options

    def generate(self, base_images=None, return_info=False, **options):
        images = ([self.reactants, self.product] if base_images is None and self.product is not None
                  else [self.reactants] if base_images is None else list(base_images))
        before = CompositeProfileGenerator._copy_options(self.options)
        if self.mutate and 'optimizer_settings' in options:
            options['optimizer_settings']['tol'] = -1
        info = dict(converged=self.converged, options=before, generate_options=options)
        return (images, info) if return_info else images

    def evaluate_profile_energies(self, profile, **options):
        return np.full(len(profile), self.options.get('tag', 0))

    def evaluate_profile_distances(self, profile, **options):
        return np.arange(len(profile))


class LegacyGenerator(RecordingGenerator):
    def generate(self, base_images=None, **options):
        return list(base_images) if base_images is not None else [self.reactants]


class ObjectResultGenerator(RecordingGenerator):
    def generate(self, base_images=None):
        images = [self.reactants] if base_images is None else list(base_images)
        return SimpleNamespace(images=images, converged=True)


class RaisingGenerator(RecordingGenerator):
    def generate(self, base_images=None, return_info=False):
        raise ArithmeticError('intentional stage failure')


class CompositeProfileTests(unittest.TestCase):
    def setUp(self):
        self.registry_patch = mock.patch.dict(ProfileGenerator.profile_registry, {
            'test-record': RecordingGenerator, 'test-legacy': LegacyGenerator,
            'test-object': ObjectResultGenerator, 'test-raise': RaisingGenerator
        })
        self.registry_patch.start()
        self.pipeline_patch = mock.patch.dict(CompositeProfileGenerator.pipeline_registry, {}, clear=False)
        self.pipeline_patch.start()
        self.reactant, self.product = molecule(), molecule(1.)

    def tearDown(self):
        self.pipeline_patch.stop()
        self.registry_patch.stop()

    def make_pipeline(self, stages, **options):
        return CompositeProfileGenerator(self.reactant, self.product, stages=stages, **options)

    def test_public_exports_and_named_pipeline_dispatch(self):
        self.assertIn('scan-neb-ts-irc', ProfileGenerator.get_profile_generators())
        self.assertIs(ProfileGenerator.get_profile_generators()['reaction-path'], ReactionPathOptimizer)
        CompositeProfileGenerator.register_pipeline('test-pipeline', ['test-record'])
        generator = ProfileGenerator.resolve(self.reactant, self.product,
                                             profile_generator='test-pipeline')
        self.assertIsInstance(generator, CompositeProfileGenerator)
        images, info = generator.generate(return_info=True)
        self.assertTrue(info['completed'])
        self.assertTrue(info['converged'])
        self.assertEqual(info['pipeline'], 'test-pipeline')
        self.assertEqual(len(images), 2)

    def test_reaction_wrapper_uses_the_existing_dispatch(self):
        CompositeProfileGenerator.register_pipeline('test-reaction-pipeline', ['test-record'])
        reaction = Reaction([self.reactant], [self.product], align=False,
                            use_product_structure=False, fragment_expansion_method=None)
        generator = reaction.get_profile_generator('test-reaction-pipeline')
        self.assertIsInstance(generator, CompositeProfileGenerator)
        self.assertEqual(len(generator.generate()), 2)

    def test_stage_outputs_feed_the_next_stage_in_the_same_frame(self):
        inputs = [molecule(-.9, .7), molecule(0., .3), molecule(.9, .7)]
        generator = self.make_pipeline([
            dict(name='one', profile_generator='test-record'),
            dict(name='two', profile_generator='test-record')
        ])
        images, info = generator.generate(base_images=inputs, return_info=True)
        self.assertIs(info['stages'][1]['generator'].reactants, inputs[0])
        self.assertIs(info['stages'][1]['generator'].product, inputs[-1])
        for actual, expected in zip(images, inputs):
            self.assertIs(actual, expected)

    def test_named_option_sets_and_deep_stage_overrides(self):
        coarse, fine = object(), object()
        defaults = dict(options=dict(energy_evaluator=coarse),
                        generate_options=dict(optimizer_settings=dict(tol=1e-3, max_iterations=50)))
        sets = dict(
            fine=dict(options=dict(energy_evaluator=fine),
                      generate_options=dict(optimizer_settings=dict(tol=1e-8))),
            very_fine=dict(inherit='fine', generate_options=dict(optimizer_settings=dict(max_iterations=200)))
        )
        generator = self.make_pipeline([
            dict(name='coarse', profile_generator='test-record'),
            dict(name='refine', profile_generator='test-record', inherit='very_fine',
                 generate_options=dict(optimizer_settings=dict(max_iterations=300)))
        ], defaults=defaults, option_sets=sets)
        _, info = generator.generate(return_info=True, stage_options={
            'refine': dict(generate_options=dict(optimizer_settings=dict(tol=1e-10)))
        })
        first, second = info['stages']
        self.assertIs(first['options']['energy_evaluator'], coarse)
        self.assertIs(second['options']['energy_evaluator'], fine)
        self.assertEqual(second['generate_options']['optimizer_settings'], dict(tol=1e-10, max_iterations=300))

    def test_lists_replace_and_previous_stage_options_can_be_inherited(self):
        generator = self.make_pipeline([
            dict(name='one', profile_generator='test-record', options=dict(indices=[1, 2]),
                 generate_options=dict(optimizer_settings=dict(tol=1e-5, choices=[1, 2]))),
            dict(name='two', profile_generator='test-record', inherit='one',
                 options=dict(indices=[3]), generate_options=dict(optimizer_settings=dict(choices=[4])))
        ])
        _, info = generator.generate(return_info=True)
        second = info['stages'][1]
        self.assertEqual(second['options']['indices'], [3])
        self.assertEqual(second['generate_options']['optimizer_settings'], dict(tol=1e-5, choices=[4]))

    def test_evaluator_replacement_does_not_leak_options_between_backends(self):
        generator = self.make_pipeline([
            dict(name='one', profile_generator='test-record'),
            dict(name='two', profile_generator='test-record',
                 options=dict(energy_evaluator=dict(method='fine', basis='large')))
        ], defaults=dict(options=dict(energy_evaluator=dict(method='cheap', cheap_only=True))))
        _, info = generator.generate(return_info=True)
        self.assertEqual(info['stages'][1]['options']['energy_evaluator'], dict(method='fine', basis='large'))

    def test_stage_can_opt_out_of_shared_defaults(self):
        generator = self.make_pipeline([
            dict(name='one', profile_generator='test-record', inherit_defaults=False)
        ], defaults=dict(options=dict(shared=1)))
        _, info = generator.generate(return_info=True)
        self.assertNotIn('shared', info['stages'][0]['options'])

    def test_pipeline_inheritance_and_registration_after_dispatch_is_cached(self):
        ProfileGenerator.resolve(self.reactant, self.product, profile_generator='interpolate')
        CompositeProfileGenerator.register_pipeline('test-parent', ['test-record'], defaults=dict(
            generate_options=dict(optimizer_settings=dict(tol=1e-3, max_iterations=20))))
        CompositeProfileGenerator.register_pipeline('test-child', extends='test-parent', stage_options={
            'test-record': dict(generate_options=dict(optimizer_settings=dict(tol=1e-7)))
        })
        generator = ProfileGenerator.resolve(self.reactant, self.product, profile_generator='test-child')
        _, info = generator.generate(return_info=True)
        self.assertEqual(info['stages'][0]['generate_options']['optimizer_settings'], dict(tol=1e-7, max_iterations=20))

    def test_nested_pipelines_preserve_their_stage_results(self):
        CompositeProfileGenerator.register_pipeline('test-inner', ['test-record'])
        generator = self.make_pipeline([
            dict(name='nested', profile_generator='test-inner'),
            dict(name='finish', profile_generator='test-record')
        ])
        _, info = generator.generate(return_info=True)
        self.assertTrue(info['converged'])
        self.assertEqual(info['stages'][0]['result']['pipeline'], 'test-inner')
        self.assertEqual(len(info['stages'][0]['result']['stages']), 1)

    def test_mutating_stages_do_not_mutate_registered_or_caller_options(self):
        settings = dict(tol=1e-4, max_iterations=20)
        stages = [dict(name='mutate', profile_generator='test-record', options=dict(mutate=True),
                       generate_options=dict(optimizer_settings=settings))]
        CompositeProfileGenerator.register_pipeline('test-mutation', stages)
        generator = ProfileGenerator.resolve(self.reactant, self.product, profile_generator='test-mutation')
        for _ in range(2):
            _, info = generator.generate(return_info=True)
            self.assertEqual(info['stages'][0]['generate_options']['optimizer_settings']['tol'], 1e-4)
        self.assertEqual(settings['tol'], 1e-4)
        self.assertEqual(stages[0]['generate_options']['optimizer_settings']['tol'], 1e-4)

    def test_required_nonconvergence_stops_with_partial_results(self):
        generator = self.make_pipeline([
            dict(name='bad', profile_generator='test-record', options=dict(converged=False)),
            dict(name='later', profile_generator='test-record')
        ])
        with self.assertRaisesRegex(RuntimeError, 'bad') as failure:
            generator.generate(return_info=True)
        images, info = failure.exception.result
        self.assertEqual(info['failed_stage'], 'bad')
        self.assertEqual(len(info['stages']), 1)
        self.assertFalse(info['converged'])
        self.assertFalse(info['completed'])
        self.assertEqual(len(images), 2)
        self.assertIs(generator.last_result, failure.exception.result)

    def test_nonrequired_failure_is_retained_without_claiming_success(self):
        generator = self.make_pipeline([
            dict(name='bad', profile_generator='test-record', options=dict(converged=False), require_convergence=False),
            dict(name='later', profile_generator='test-record')
        ])
        _, info = generator.generate(return_info=True)
        self.assertTrue(info['completed'])
        self.assertFalse(info['converged'])
        self.assertEqual(len(info['stages']), 2)

    def test_checkpoint_can_reuse_a_partial_stage_only_with_explicit_acceptance(self):
        reactant = self.reactant.modify(energy_evaluator=None)
        product = self.product.modify(energy_evaluator=None)
        stages = [dict(name='seed', profile_generator='test-record', options=dict(converged=False)),
                  dict(name='refine', profile_generator='test-record')]
        with tempfile.TemporaryDirectory() as folder:
            checkpoint = Path(folder) / 'profile.nptar'
            generator = CompositeProfileGenerator(reactant, product, stages=stages)
            with self.assertRaisesRegex(RuntimeError, 'seed.*convergence'):
                generator.generate(checkpoint=checkpoint)

            resumed = CompositeProfileGenerator(reactant, product, stages=stages)
            with self.assertRaisesRegex(RuntimeError, 'seed.*convergence'):
                resumed.generate(checkpoint=checkpoint, resume_from='refine')
            _, info = resumed.generate(checkpoint=checkpoint, resume_from='refine', return_info=True,
                stage_options=dict(seed=dict(require_convergence=False)))
            self.assertTrue(info['completed'])
            self.assertFalse(info['converged'])
            self.assertTrue(info['stages'][0]['checkpoint_reused'])
            self.assertFalse(info['stages'][0]['converged'])
            self.assertFalse(info['stages'][1]['checkpoint_reused'])

    def test_resume_rejects_changed_upstream_inputs_and_options(self):
        reactant = self.reactant.modify(energy_evaluator=None)
        product = self.product.modify(energy_evaluator=None)
        stages = [dict(name='seed', profile_generator='test-record', options=dict(tag=1)),
                  dict(name='refine', profile_generator='test-record')]
        generator = CompositeProfileGenerator(reactant, product, stages=stages)
        with tempfile.TemporaryDirectory() as folder:
            checkpoint = Path(folder) / 'profile.nptar'
            with self.assertRaisesRegex(RuntimeError, 'missing stage checkpoint'):
                generator.generate(checkpoint=checkpoint, resume_from='refine')
            generator.generate(checkpoint=checkpoint)
            for changes in (
                dict(stage_options=dict(seed=dict(options=dict(tag=2)))),
                dict(base_images=[reactant.modify(coords=[[-.9, .6, 0.]])]),
                dict(checkpoint_context='new model weights')
            ):
                with self.assertRaisesRegex(RuntimeError, 'inputs or settings changed'):
                    generator.generate(checkpoint=checkpoint, resume_from='refine', **changes)

    def test_legacy_unknown_status_requires_explicit_opt_out(self):
        generator = self.make_pipeline(['test-legacy'])
        with self.assertRaisesRegex(RuntimeError, 'convergence'):
            generator.generate()
        generator = self.make_pipeline([
            dict(name='legacy', profile_generator='test-legacy', require_convergence=False)
        ])
        _, info = generator.generate(return_info=True)
        self.assertTrue(info['completed'])
        self.assertIsNone(info['converged'])

    def test_result_objects_and_stage_exceptions_are_preserved(self):
        generator = self.make_pipeline(['test-object'])
        _, info = generator.generate(return_info=True)
        self.assertIsInstance(info['stages'][0]['result'], SimpleNamespace)
        generator = self.make_pipeline([
            dict(name='start', profile_generator='test-record'),
            dict(name='error', profile_generator='test-raise')
        ])
        images, info = generator.generate(strict=False, return_info=True)
        self.assertEqual(len(images), 2)
        self.assertIsInstance(info['stages'][-1]['error'], ArithmeticError)
        self.assertEqual(info['failed_stage'], 'error')
        with self.assertRaises(RuntimeError) as failure:
            generator.generate()
        self.assertIsInstance(failure.exception.__cause__, ArithmeticError)

    def test_partial_profile_evaluation_uses_the_last_stage_that_produced_images(self):
        generator = self.make_pipeline([
            dict(name='start', profile_generator='test-record', options=dict(tag=7)),
            dict(name='error', profile_generator='test-raise', options=dict(tag=99))
        ])
        images, _ = generator.generate(strict=False, return_info=True)
        assert_allclose(generator.evaluate_profile_energies(images), [7, 7])
        assert_allclose(generator.evaluate_profile_distances(images), [0, 1])

    def test_invalid_convergence_metadata_does_not_replace_the_last_valid_output(self):
        generator = self.make_pipeline([
            dict(name='start', profile_generator='test-record'),
            dict(name='bad', profile_generator='test-record', options=dict(converged='yes'))
        ])
        images, info = generator.generate(strict=False, return_info=True)
        self.assertEqual(info['failed_stage'], 'bad')
        self.assertEqual(info['stages'][-1]['images'], ())
        self.assertEqual(info['stages'][-1]['result']['converged'], 'yes')
        self.assertEqual(images, list(info['stages'][0]['images']))

    def test_invalid_inheritance_and_registration_are_rejected(self):
        for stages, options in [
            (['test-record', 'test-record'], {}),
            ([dict(name='one', profile_generator='test-record', inherit='later'),
              dict(name='later', profile_generator='test-record')], {}),
            (['test-record'], dict(stage_options=dict(missing={}))),
            ([dict(name='one', profile_generator='test-record', inherit='a')],
             dict(option_sets=dict(a=dict(inherit='b'), b=dict(inherit='a'))))
        ]:
            with self.subTest(stages=stages), self.assertRaises(ValueError):
                self.make_pipeline(stages, **options)
        with self.assertRaises(ValueError):
            CompositeProfileGenerator.register_pipeline('neb', ['test-record'])
        CompositeProfileGenerator.register_pipeline('test-cycle', ['test-record'])
        before = CompositeProfileGenerator.pipeline_registry['test-cycle']
        with self.assertRaises(ValueError):
            CompositeProfileGenerator.register_pipeline('test-cycle', extends='test-cycle')
        self.assertEqual(CompositeProfileGenerator.pipeline_registry['test-cycle'], before)
        with self.assertRaises(ValueError):
            CompositeProfileGenerator.register_pipeline('test-cycle', ['test-cycle'])

    def test_unknown_generators_are_resolved_before_any_stage_runs(self):
        generator = self.make_pipeline([
            dict(name='one', profile_generator='test-record'),
            dict(name='unknown', profile_generator='does-not-exist')
        ])
        with mock.patch.object(RecordingGenerator, 'generate', side_effect=AssertionError('stage started')):
            with self.assertRaisesRegex(ValueError, 'unknown profile generator'):
                generator.generate()


class NativeCompositeProfileTests(unittest.TestCase):
    @staticmethod
    def internal_coordinate_fixture(x):
        reference = np.array([[0., 0., 0.], [0., 2., 0.], [0., -1., 2.]])
        def evaluate(coords, order=0):
            delta = np.asarray(coords)-reference
            x = delta[..., 0, 0]
            if order == 0:
                remainder = delta.copy()
                remainder[..., 0, 0] = 0
                return (x*x-1)**2 + np.sum(remainder**2, axis=(-1, -2))/2
            if order == 1:
                gradient = delta.copy()
                gradient[..., 0, 0] = 4*x*(x*x-1)
                return gradient.reshape(gradient.shape[:-2]+(9,))
            hessian = np.broadcast_to(np.eye(9), x.shape+(9, 9)).copy()
            hessian[..., 0, 0] = 12*x*x-4
            return hessian
        coordinates = reference.copy()
        coordinates[0, 0] = x
        molecule = Molecule(['H', 'O', 'H'], coordinates, bonds=[], guess_bonds=False,
            internals=[[0, -1, -1, -1], [1, 0, -1, -1], [2, 0, 1, -1]])
        spec = dict(potential_function=evaluate, analytic_derivative_order=2,
                    distance_units='BohrRadius', property_units='Hartrees')
        return molecule, spec, evaluate

    def test_cartesian_band_callbacks_do_not_transform_inherited_scan_internals(self):
        reactant, spec, function = self.internal_coordinate_fixture(-1.)
        product = reactant.modify(coords=np.asarray(reactant.coords)+[[2., 0., 0.], [0., 0., 0.], [0., 0., 0.]])
        shared = reactant.get_energy_evaluator(spec)
        original_flags = shared.use_internals, shared.reembed_cartesians
        optimizer = ReactionPathOptimizer(reactant, product, energy_evaluator=shared, remove_rigid_motion=False)
        points = np.asarray([reactant.coords, (reactant.coords+product.coords)/2, product.coords])
        assert_allclose(optimizer._potential(points.reshape(3, -1)), function(points), atol=1.e-12)
        assert_allclose(optimizer._gradient(points.reshape(3, -1)), function(points, order=1), atol=1.e-12)
        self.assertEqual((shared.use_internals, shared.reembed_cartesians), original_flags)
        self.assertIsNot(optimizer.energy_evaluator, shared)

    def test_band_can_relax_scan_boundaries_and_reuse_the_optimized_endpoints(self):
        left, right = molecule(-.8, .2), molecule(.8, .2)
        optimizer = ReactionPathOptimizer(left, right, energy_evaluator=evaluator(), remove_rigid_motion=False)
        original_endpoints = optimizer.endpoints.copy()
        path = [molecule(x, .2) for x in np.linspace(-.8, .8, 5)]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            result = optimizer.optimize_path(initial_images=path, relax_endpoints=True,
                endpoint_optimizer_settings=dict(tol=1.e-7, max_iterations=100),
                optimizer_settings=dict(max_iterations=1, tol=1.e-6),
                step_finder_options=dict(step_size=.01))
        self.assertTrue(result.endpoint_optimization['converged'])
        assert_allclose(result.coordinates[[0, -1], 0], [[-1., .6, 0.], [1., .6, 0.]], atol=1.e-6)
        assert_allclose(optimizer.endpoints, original_endpoints, rtol=0, atol=0)
        candidates, identification = optimizer.get_transition_state_candidates(method='energy', return_info=True)
        self.assertTrue(candidates)
        self.assertAlmostEqual(identification['criteria']['energy_reference'], max(result.energies[[0, -1]]))

    def test_failed_boundary_relaxation_stops_before_starting_a_band(self):
        optimizer = ReactionPathOptimizer(molecule(-.8, .2), molecule(.8, .2),
                                         energy_evaluator=evaluator(), remove_rigid_motion=False)
        with self.assertRaisesRegex(RuntimeError, 'endpoint relaxation') as caught:
            optimizer.optimize_path(relax_endpoints=True,
                endpoint_optimizer_settings=dict(max_iterations=1, tol=1.e-12))
        self.assertFalse(caught.exception.result['converged'])
        self.assertIsNone(optimizer.last_result)

    def test_irc_consumes_a_ts_with_scan_internals_without_changing_the_shared_evaluator(self):
        ts, spec, _ = self.internal_coordinate_fixture(0.)
        shared = ts.get_energy_evaluator(spec)
        original_flags = shared.use_internals, shared.reembed_cartesians
        generator = ProfileGenerator.resolve(ts, profile_generator='irc', energy_evaluator=shared,
            mass_weighted=False, remove_translation_rotations=False, step_size=.1, initial_step=.03)
        images, info = generator.generate(optimizer_settings=dict(tol=1.e-5, max_iterations=200), return_info=True)
        self.assertTrue(info['converged'])
        assert_allclose(sorted([images[0].coords[0, 0], images[-1].coords[0, 0]]), [-1., 1.], atol=1.e-5)
        self.assertEqual((shared.use_internals, shared.reembed_cartesians), original_flags)

    def pipeline(self, downhill='irc'):
        coarse_calls, fine_calls = [], []
        coarse, fine = evaluator(coarse_calls), evaluator(fine_calls, shift=5.)
        reactant, product = molecule(), molecule(1.)
        generator = ProfileGenerator.resolve(
            reactant, product, profile_generator=f'scan-neb-ts-{downhill}',
            defaults=dict(generate_options=dict(optimizer_settings=dict(logger=False))),
            option_sets=dict(coarse=dict(options=dict(energy_evaluator=coarse)),
                             fine=dict(options=dict(energy_evaluator=fine))),
            stage_options=dict(
                scan=dict(inherit='coarse', options=dict(scan_values=[0., 2., 9],
                    scan_coordinates=(scan_displacement, scan_projection)),
                    generate_options=dict(orthogonal_projection_generator=scan_projection,
                        method='quasi-newton', tol=1e-7, max_iterations=100,
                        prevent_oscillations=False)),
                neb=dict(inherit='coarse', options=dict(remove_rigid_motion=False),
                    generate_options=dict(step_finder_options=dict(step_size=.01),
                        optimizer_settings=dict(max_iterations=1500, tol=3e-3))),
                ts=dict(inherit='fine', options=dict(remove_rigid_motion=False),
                    generate_options=dict(optimizer_settings=dict(max_iterations=100, tol=1e-8))),
                **{downhill: dict(inherit='fine', options=dict(remove_translation_rotations=False),
                    generate_options=dict(optimizer_settings=dict(max_iterations=300, tol=1e-5)))}
            )
        )
        return generator, coarse_calls, fine_calls

    def test_real_relaxed_scan_neb_ts_irc_pipeline_with_two_evaluators(self):
        generator, coarse_calls, fine_calls = self.pipeline()
        images, info = generator.generate(return_info=True)
        self.assertTrue(info['converged'], info)
        self.assertEqual([s['name'] for s in info['stages']], ['scan', 'neb', 'ts', 'irc'])
        self.assertTrue(all(stage['converged'] for stage in info['stages']))
        self.assertEqual(info['stages'][2]['result'].saddle_order, 1)
        self.assertTrue(info['stages'][2]['result'].candidate_attempts)
        self.assertEqual(len(info['stages'][2]['images']), 1)
        self.assertIn(2, fine_calls)
        self.assertTrue(coarse_calls)
        coords = np.asarray([image.coords for image in images])[:, 0]
        assert_allclose(sorted(coords[[0, -1], 0]), [-1., 1.], atol=1e-4)
        assert_allclose(coords[[0, -1], 1], [.6, .6], atol=1e-4)
        energies = generator.evaluate_profile_energies(images)
        self.assertGreater(np.min(energies), 4.99)
        self.assertEqual(generator.last_result[0], images)

    def test_real_relaxed_scan_neb_ts_qrc_pipeline(self):
        generator, _, _ = self.pipeline('qrc')
        images, info = generator.generate(return_info=True)
        self.assertTrue(info['converged'])
        self.assertEqual(info['stages'][-1]['result']['profile_type'], 'qrc')
        assert_allclose(sorted(np.asarray([images[0].coords, images[-1].coords])[:, 0, 0]), [-1., 1.], atol=1e-4)

    def test_native_checkpoint_replays_band_and_saddle_with_typed_results(self):
        with tempfile.TemporaryDirectory() as folder:
            checkpoint = Path(folder) / 'profile.nptar'
            generator, _, _ = self.pipeline()
            # Keep the callable PES in the stage options. The checkpoint uses
            # the native serializer for molecule and result state.
            generator.reactants = generator.reactants.modify(energy_evaluator=None)
            generator.products = generator.products.modify(energy_evaluator=None)
            path, before = generator.generate(checkpoint=checkpoint, return_info=True)
            resumed, coarse_calls, fine_calls = self.pipeline()
            resumed.reactants = resumed.reactants.modify(energy_evaluator=None)
            resumed.products = resumed.products.modify(energy_evaluator=None)
            next_path, info = resumed.generate(checkpoint=checkpoint, resume_from='irc', return_info=True,
                stage_options=dict(irc=dict(generate_options=dict(
                    step_finder_options=dict(correction_options=dict(line_search=False))))))
            self.assertEqual([stage['checkpoint_reused'] for stage in info['stages']], [True, True, True, False])
            self.assertTrue(info['converged'])
            self.assertEqual(coarse_calls, [])
            self.assertTrue(fine_calls)
            previous_ts, saved_ts = before['stages'][2]['result'], info['stages'][2]['result']
            self.assertIs(type(saved_ts), type(previous_ts))
            self.assertEqual(saved_ts.saddle_order, 1)
            assert_allclose(saved_ts.coordinates, previous_ts.coordinates)
            assert_allclose([next_path[0].coords, next_path[-1].coords],
                            [path[0].coords, path[-1].coords], atol=1e-4)

    def test_second_ts_refinement_receives_the_first_ts_as_its_guess(self):
        generator = CompositeProfileGenerator(
            molecule(), molecule(1.), stages=[
                dict(name='first', profile_generator='eigenvector-following'),
                dict(name='second', profile_generator='eigenvector-following')
            ], defaults=dict(options=dict(energy_evaluator=evaluator(), remove_rigid_motion=False),
                             generate_options=dict(optimizer_settings=dict(logger=False, tol=1e-7)))
        )
        path = [molecule(-1.), molecule(0., 0.), molecule(1.)]
        images, info = generator.generate(base_images=path, return_info=True)
        self.assertTrue(info['converged'])
        self.assertEqual(len(images), 1)
        for stage in info['stages']:
            self.assertEqual(stage['result'].saddle_order, 1)

    def test_relaxed_scan_delegates_to_molecule_and_preserves_metadata(self):
        generator = RelaxedScanProfileGenerator(molecule(), scan_values=[0., 2., 3],
                                                scan_coordinates=(scan_displacement, scan_projection))
        coords = np.array([[[-1., .6, 0.]], [[0., 0., 0.]], [[1., .6, 0.]]])
        metadata = [dict(iterations=1), dict(iterations=2), dict(iterations=3)]
        with mock.patch.object(Molecule, 'relaxed_scan', return_value=([True, False, True], coords, metadata)) as scan:
            images, info = generator.generate(return_info=True)
        self.assertFalse(info['converged'])
        self.assertIs(info['metadata'], metadata)
        self.assertFalse(scan.call_args.kwargs['reembed'])
        self.assertEqual(len(images), 3)

    def test_scan_retries_preserve_targets_and_record_exhausted_attempts(self):
        generator = RelaxedScanProfileGenerator(molecule(), scan_values=[0., 2., 5],
                                                scan_coordinates=(scan_displacement, scan_projection))
        settings = dict(orthogonal_projection_generator=scan_projection, max_iterations=1,
                        tol=1e-7, method='quasi-newton', prevent_oscillations=False, return_info=True)
        _, short = generator.generate(**settings)
        self.assertFalse(short['converged'])
        images, result = generator.generate(**settings, retry_options=[dict(max_iterations=100)])
        self.assertTrue(result['converged'])
        assert_allclose([image.coords[0, 0] for image in images], np.linspace(-1., 1., 5))
        for point, original in zip(result['metadata'], short['point_converged']):
            if not original and 'retries' in point:
                self.assertTrue(point['retries'][0]['converged'])
        self.assertTrue(any('initial_attempt' in point for point in result['metadata']))

        _, exhausted = generator.generate(**settings, retry_options=[dict(max_iterations=1)])
        self.assertFalse(exhausted['converged'])
        for converged, point in zip(exhausted['point_converged'], exhausted['metadata']):
            if not converged:
                self.assertFalse(point['retries'][-1]['converged'])

    def test_irc_rejects_an_unrefined_path_instead_of_selecting_a_ts_silently(self):
        generator = CompositeProfileGenerator(molecule(), molecule(1.), stages=[
            dict(name='irc', profile_generator='irc', options=dict(remove_translation_rotations=False))
        ])
        with self.assertRaisesRegex(RuntimeError, 'one refined TS image'):
            generator.generate(base_images=[molecule(), molecule(1.)])

    def test_interpolation_stage_preserves_the_input_coordinate_frame(self):
        generator = ProfileGenerator.resolve(molecule(), molecule(1.),
                                             profile_generator='interpolate', num_images=5)
        base_images = [molecule(-1., .8), molecule(0., .8), molecule(1., .8)]
        images, info = generator.generate(base_images=base_images, return_info=True)
        self.assertTrue(info['converged'])
        assert_allclose(np.asarray([image.coords for image in images])[:, 0],
                        np.stack([np.linspace(-1., 1., 5), np.full(5, .8), np.zeros(5)], axis=-1), atol=1e-10)


class TransitionStateCandidateTests(unittest.TestCase):
    def setUp(self):
        self.path = [molecule(float(x), 0.) for x in np.linspace(-2., 2., 9)]
        spec = dict(potential_function=two_barriers, analytic_derivative_order=2,
                    distance_units='BohrRadius', property_units='Hartrees', reembed_cartesians=False)
        self.optimizer = ReactionPathOptimizer(
            self.path[0], self.path[-1], energy_evaluator=spec, remove_rigid_motion=False
        )
        self.settings = dict(tol=1e-7, max_iterations=100, logger=False)

    def test_all_peak_neighborhoods_are_available_instead_of_only_the_highest_image(self):
        guesses = self.optimizer.get_transition_state_candidates(
            self.path, image_selector='peaks', neighbor_images=1, max_candidates=6, method='energy'
        )
        self.assertEqual([g['image_index'] for g in guesses[:2]], [6, 2])
        self.assertGreater(guesses[0]['energy'], guesses[1]['energy'])
        self.assertEqual(set(g['image_index'] for g in guesses), {1, 2, 3, 5, 6, 7})
        for guess in guesses:
            self.assertAlmostEqual(np.linalg.norm(guess['target_mode']), 1.)

    def test_candidate_validation_can_select_the_lower_intended_saddle(self):
        result = self.optimizer.find_transition_state(
            initial_images=self.path, image_selector='peaks', neighbor_images=0,
            max_candidates=2, candidate_validator=lambda result: result.coordinates[0, 0, 0] < 0,
            optimizer_settings=self.settings
        )
        self.assertTrue(result.converged)
        self.assertEqual(result.candidate_index, 2)
        self.assertLess(result.coordinates[0, 0, 0], 0)
        self.assertEqual(len(result.candidate_attempts), 2)
        self.assertTrue(result.candidate_attempts[0]['converged'])
        self.assertFalse(result.candidate_attempts[0]['accepted'])
        self.assertTrue(result.candidate_attempts[1]['accepted'])

    def test_custom_selector_ranks_guesses_using_reaction_specific_information(self):
        observed = []
        def selector(images, energies):
            observed.append((images, energies))
            return [2]
        result = self.optimizer.find_transition_state(
            initial_images=self.path, image_selector=selector,
            optimizer_settings=self.settings
        )
        self.assertTrue(result.converged)
        self.assertEqual(result.candidate_index, 2)
        self.assertEqual(len(observed[0][0]), len(self.path))
        self.assertGreater(observed[0][1][6], observed[0][1][2])

    def test_explicit_continuation_seed_overrides_automatic_path_selection(self):
        images, result = self.optimizer.generate(
            method='eigenvector-following', base_images=self.path,
            initial_guess=molecule(-.98, 0.), image_selector='peaks',
            optimizer_settings=self.settings, return_info=True
        )
        self.assertTrue(result.converged)
        self.assertLess(images[0].coords[0, 0], 0)
        self.assertEqual(result.candidate_attempts, ())

    def test_failed_refinement_is_retained_and_the_next_candidate_is_tried(self):
        refine = self.optimizer.find_transition_state
        def try_seed(**options):
            if options['initial_guess'].coords[0, 0] > 0:
                raise RuntimeError('bad seed basin')
            return refine(**options)
        with mock.patch.object(self.optimizer, 'find_transition_state', side_effect=try_seed):
            result = refine(initial_images=self.path, image_selector='peaks',
                            neighbor_images=0, max_candidates=2, optimizer_settings=self.settings)
        self.assertTrue(result.converged)
        self.assertEqual(result.candidate_index, 2)
        self.assertIn('bad seed basin', result.candidate_attempts[0]['error'])

    def test_invalid_or_empty_candidate_selection_is_explicit(self):
        for selector in ('missing', lambda images, energies: [], lambda images, energies: [99]):
            with self.subTest(selector=selector), self.assertRaises(ValueError):
                self.optimizer.get_transition_state_candidates(self.path, image_selector=selector)

    def test_energy_only_identification_makes_no_derivative_calls(self):
        evaluate = self.optimizer._evaluate
        orders = []
        def energy_only(guess, order):
            orders.append(order)
            if order != 0:
                raise AssertionError('Energy-only identification requested a derivative')
            return evaluate(guess, order)
        with mock.patch.object(self.optimizer, '_evaluate', side_effect=energy_only):
            candidates, info = self.optimizer.get_transition_state_candidates(
                self.path, method='energy', neighbor_images=0, return_info=True
            )
        self.assertEqual([candidate['image_index'] for candidate in candidates], [6, 2])
        self.assertEqual(set(orders), {0})
        self.assertEqual(info['method'], 'energy')
        self.assertTrue(all(candidate['hessian_validated'] is None for candidate in candidates))

    def test_default_hessian_checks_reject_positive_curvature_neighbors(self):
        candidates, info = self.optimizer.get_transition_state_candidates(self.path, return_info=True)
        self.assertEqual(set(candidate['image_index'] for candidate in candidates), {1, 2, 6, 7})
        rejected = [candidate for candidate in info['candidates'] if not candidate['accepted']]
        self.assertEqual({candidate['image_index'] for candidate in rejected}, {3, 5})
        self.assertTrue(all(candidate['saddle_order'] == 0 for candidate in rejected))
        self.assertTrue(all(candidate['rejection_reasons'] == ('imaginary-mode-count',) for candidate in rejected))

    def test_near_maximum_regions_extend_beyond_one_neighbor(self):
        def flat_barrier(coords, order=0):
            x, y, z = np.moveaxis(coords[..., 0, :], -1, 0)
            if order == 0:
                return 1 - x**4 + (y*y + z*z)/2
            if order == 1:
                return np.stack([-4*x**3, y, z], axis=-1)
            hessian = np.zeros(x.shape + (3, 3))
            hessian[..., 0, 0] = -12*x*x
            hessian[..., 1, 1] = hessian[..., 2, 2] = 1
            return hessian
        path = [molecule(x, 0.) for x in (-1., -.3, -.2, -.1, 0., .1, .2, .3, 1.)]
        optimizer = ReactionPathOptimizer(path[0], path[-1], remove_rigid_motion=False,
            energy_evaluator=dict(potential_function=flat_barrier, analytic_derivative_order=2,
                distance_units='BohrRadius', property_units='Hartrees', reembed_cartesians=False))
        candidates, info = optimizer.get_transition_state_candidates(
            path, energy_tolerance=.01, neighbor_images=0, return_info=True
        )
        self.assertEqual({candidate['image_index'] for candidate in candidates}, {1, 2, 3, 5, 6, 7})
        peak = next(candidate for candidate in info['candidates'] if candidate['image_index'] == 4)
        self.assertFalse(peak['accepted'])  # Its exactly flat Hessian has no imaginary mode.
        self.assertTrue(all(candidate['hessian_validated'] for candidate in candidates))

    def test_plateaus_and_more_than_eight_maxima_are_kept_by_default(self):
        def periodic(coords, order=0):
            x, y, z = np.moveaxis(coords[..., 0, :], -1, 0)
            if order == 0:
                return np.cos(x) + (y*y + z*z)/2
            if order == 1:
                return np.stack([-np.sin(x), y, z], axis=-1)
            hessian = np.zeros(x.shape + (3, 3))
            hessian[..., 0, 0] = -np.cos(x)
            hessian[..., 1, 1] = hessian[..., 2, 2] = 1
            return hessian
        path = [molecule(x, 0.) for x in np.arange(-13, 14)*np.pi]
        optimizer = ReactionPathOptimizer(path[0], path[-1], remove_rigid_motion=False,
            energy_evaluator=dict(potential_function=periodic, analytic_derivative_order=2,
                distance_units='BohrRadius', property_units='Hartrees', reembed_cartesians=False))
        candidates = optimizer.get_transition_state_candidates(path, neighbor_images=0)
        self.assertEqual(len(candidates), 13)
        limited, info = optimizer.get_transition_state_candidates(
            path, neighbor_images=0, max_candidates=2, return_info=True)
        self.assertEqual(len(limited), 2)
        self.assertTrue(info['truncated'])
        self.assertEqual(len(info['candidates']), 13)
        # Equal adjacent samples on a flat top must all be available.
        with mock.patch.object(optimizer, '_potential', return_value=np.ones(len(path))):
            plateau = optimizer.get_transition_state_candidates(
                path, method='energy', energy_reference=0., neighbor_images=0)
        self.assertEqual({candidate['image_index'] for candidate in plateau}, set(range(1, len(path)-1)))

    def test_energy_window_rejects_the_higher_peak_before_hessian_evaluation(self):
        energies = self.optimizer.evaluate_profile_energies(self.path)
        reference = max(energies[0], energies[-1])
        upper = (energies[2] + energies[6])/2 - reference
        checked = []
        evaluate = self.optimizer._evaluate
        def record(guess, order):
            if order == 2:
                checked.append(np.asarray(guess).reshape(-1)[0])
            return evaluate(guess, order)
        with mock.patch.object(self.optimizer, '_evaluate', side_effect=record):
            candidates, info = self.optimizer.get_transition_state_candidates(
                self.path, neighbor_images=0, energy_window=(None, upper), max_candidates=1, return_info=True)
        self.assertEqual([candidate['image_index'] for candidate in candidates], [2])
        self.assertEqual(checked, [-1.])
        rejected = next(candidate for candidate in info['candidates'] if candidate['image_index'] == 6)
        self.assertEqual(rejected['rejection_reasons'], ('energy-window',))
        self.assertIsNone(rejected['hessian_validated'])

    def test_imaginary_frequency_cutoff_counts_only_significant_modes(self):
        evaluate = self.optimizer._evaluate
        def soft_mode(guess, order):
            return np.diag([-4., -1.e-6, 1.]) if order == 2 else evaluate(guess, order)
        with mock.patch.object(self.optimizer, '_evaluate', side_effect=soft_mode):
            rejected, info = self.optimizer.get_transition_state_candidates(
                self.path, neighbor_images=0, imaginary_frequency_cutoff=0., return_info=True)
            self.assertFalse(rejected)
            rough_seeds = self.optimizer.get_transition_state_candidates(
                self.path, neighbor_images=0, imaginary_frequency_cutoff=0., max_imaginary_modes=2)
            self.assertEqual(len(rough_seeds), 2)
            frequencies = info['candidates'][0]['frequencies']
            negative = np.abs(frequencies[frequencies < 0])
            cutoff = float(np.mean(negative))
            candidates = self.optimizer.get_transition_state_candidates(
                self.path, neighbor_images=0, imaginary_frequency_cutoff=cutoff)
            self.assertEqual(len(candidates), 2)
            self.assertTrue(all(candidate['saddle_order'] == 1 for candidate in candidates))
            none = self.optimizer.get_transition_state_candidates(
                self.path, neighbor_images=0, imaginary_frequency_cutoff=float(max(negative)*2))
            self.assertFalse(none)

    def test_frequency_cutoffs_use_masses_and_wavenumber_units(self):
        from McUtils.Data import UnitsData
        candidates = self.optimizer.get_transition_state_candidates(self.path, neighbor_images=0)
        expected = np.sqrt(6 / self.path[0].atomic_masses[0]) * UnitsData.convert('Hartrees', 'Wavenumbers')
        self.assertAlmostEqual(min(candidates[0]['frequencies']), -expected)
        deuterated = [image.modify(masses=[2.]) for image in self.path]
        other = ReactionPathOptimizer(deuterated[0], deuterated[-1],
            energy_evaluator=self.optimizer.energy_evaluator, remove_rigid_motion=False)
        isotope = other.get_transition_state_candidates(deuterated, neighbor_images=0)
        ratio = np.sqrt(self.path[0].atomic_masses[0] / deuterated[0].atomic_masses[0])
        self.assertAlmostEqual(min(isotope[0]['frequencies']) / min(candidates[0]['frequencies']), ratio)

    def test_molecular_hessian_screening_projects_rigid_motion(self):
        def radial_barrier(coords, order=0):
            displacement = coords[..., 1, :] - coords[..., 0, :]
            radius = np.linalg.norm(displacement, axis=-1)
            unit = displacement / radius[..., None]
            if order == 0:
                return 1 - (radius - 2)**2/2
            gradient = (radius - 2)[..., None] * unit
            if order == 1:
                return np.concatenate([gradient, -gradient], axis=-1)
            outer = unit[..., :, None] * unit[..., None, :]
            block = -outer - ((radius-2)/radius)[..., None, None] * (np.eye(3) - outer)
            return np.concatenate([np.concatenate([block, -block], axis=-1),
                                   np.concatenate([-block, block], axis=-1)], axis=-2)
        path = [Molecule(['H', 'Cl'], [[-radius/2, 0, 0], [radius/2, 0, 0]],
                         bonds=[], guess_bonds=False) for radius in (1.8, 2., 2.2)]
        spec = dict(potential_function=radial_barrier, analytic_derivative_order=2,
                    distance_units='BohrRadius', property_units='Hartrees', reembed_cartesians=False)
        optimizer = ReactionPathOptimizer(path[0], path[-1], energy_evaluator=spec)
        candidates = optimizer.get_transition_state_candidates(path)
        self.assertEqual(len(candidates), 1)
        self.assertEqual(candidates[0]['saddle_order'], 1)
        frequencies = candidates[0]['frequencies']
        self.assertEqual(np.count_nonzero(np.abs(frequencies) > 1), 1)

    def test_energy_only_identification_is_available_in_composite_ts_stage_options(self):
        generator = CompositeProfileGenerator(self.path[0], self.path[-1], stages=[
            dict(name='ts', profile_generator='eigenvector-following',
                 options=dict(energy_evaluator=self.optimizer.energy_evaluator, remove_rigid_motion=False),
                 generate_options=dict(identification_options=dict(method='energy'),
                                       optimizer_settings=self.settings))
        ])
        images, info = generator.generate(base_images=self.path, return_info=True)
        result = info['stages'][0]['result']
        self.assertTrue(info['converged'])
        self.assertEqual(len(images), 1)
        self.assertEqual(result.candidate_identification['method'], 'energy')
        self.assertTrue(all(candidate['hessian_validated'] is None
                            for candidate in result.candidate_identification['candidates']))

    def test_identification_failure_retains_reasons_without_running_the_optimizer(self):
        module = inspect.getmodule(ReactionPathOptimizer)
        with mock.patch.object(module.nput, 'iterative_step_minimize', side_effect=AssertionError('must not refine')):
            with self.assertRaisesRegex(RuntimeError, 'passed identification') as caught:
                self.optimizer.find_transition_state(
                    initial_images=self.path, identification_options=dict(imaginary_frequency_cutoff=1.e9))
        info = caught.exception.result['candidate_identification']
        self.assertTrue(info['candidates'])
        self.assertTrue(all(not candidate['accepted'] for candidate in info['candidates']))
        self.assertEqual(caught.exception.result['candidate_attempts'], ())

    def test_final_refinement_rechecks_the_identification_energy_window(self):
        energy = self.optimizer.evaluate_profile_energies(self.path)[6]
        with self.assertWarns(RuntimeWarning):
            result = self.optimizer.find_transition_state(
                initial_images=self.path, image_selector='highest', neighbor_images=0,
                identification_options=dict(energy_reference=energy, energy_window=(-1.e-6, 1.e-6)),
                optimizer_settings=self.settings)
        self.assertFalse(result.converged)
        final_check = result.candidate_attempts[0]['identification']
        self.assertEqual(final_check['rejection_reasons'], ('energy-window',))

    def test_hessian_failure_is_diagnostic_and_does_not_silently_fall_back_to_energy(self):
        evaluate = self.optimizer._evaluate
        def missing_hessian(guess, order):
            if order == 2:
                raise RuntimeError('Hessian unavailable')
            return evaluate(guess, order)
        with mock.patch.object(self.optimizer, '_evaluate', side_effect=missing_hessian):
            candidates, info = self.optimizer.get_transition_state_candidates(
                self.path, neighbor_images=0, return_info=True)
        self.assertFalse(candidates)
        self.assertTrue(all(candidate['error'] == 'Hessian unavailable' for candidate in info['candidates']))

    def test_invalid_identification_criteria_are_rejected(self):
        for options in (dict(method='missing'), dict(energy_tolerance=-1),
                        dict(relative_energy_tolerance=np.nan), dict(energy_window=(2, 1)),
                        dict(energy_window=1.), dict(neighbor_images=True),
                        dict(energy_reference=np.inf), dict(imaginary_frequency_cutoff=-1),
                        dict(max_imaginary_modes=True), dict(max_candidates=False)):
            with self.subTest(options=options), self.assertRaises(ValueError):
                self.optimizer.get_transition_state_candidates(self.path, **options)


if __name__ == '__main__':
    unittest.main()
