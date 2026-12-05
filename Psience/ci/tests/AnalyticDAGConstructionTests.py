import types
import unittest
import tempfile
from unittest import mock

import numpy as np
import Psience.VPT2.Analytic as Analytic


class AnalyticDAGConstructionTests(unittest.TestCase):

    def test_long_path_term_sums_remain_shallow_and_evaluable(self):
        primitive = Analytic.OperatorExpansionTerm(
            [['x']], order=0, identities=[0], logger=False
        )
        term = Analytic.PerturbationTheoryTermSum(*([primitive] * 1500))
        poly = term.get_core_poly((1,))
        self._check_long_path_sum(primitive, poly)

    def test_long_path_product_sums_remain_shallow_and_evaluable(self):
        primitive = Analytic.OperatorExpansionTerm(
            [['x']], order=0, identities=[0], logger=False
        )
        poly = primitive.get_poly_terms((1,))
        product = types.SimpleNamespace(
            changes={(1,): [((), (), [], [], [], [], [])] * 1500},
            polynomial_representation='path', gen1=primitive, gen2=primitive,
            get_poly_product_terms=lambda *args: poly
        )
        result = Analytic.PerturbationTheoryTermProduct.get_core_poly(product, (1,))
        self._check_long_path_sum(primitive, result)

    def test_prune_operators_maps_shared_nodes_once(self):
        # x -> x + x forty times: 41 distinct nodes but 2**40 root-to-leaf paths
        primitive = Analytic.OperatorExpansionTerm(
            [['x']], order=0, identities=[0], logger=False
        )
        dag = primitive.get_poly_terms((1,)).poly_obj
        self.assertIsInstance(dag, Analytic.PTTensorCoeffProductDAG)
        for _ in range(40):
            dag = Analytic.PTTensorCoeffProductDAG._from_node('add', (dag, dag), ndim=dag.ndim)
        calls = []
        original = Analytic.PTTensorCoeffProductDAG._from_node.__func__
        def counting(cls, *args, **kwargs):
            calls.append(args[0])
            return original(cls, *args, **kwargs)
        with mock.patch.object(Analytic.PTTensorCoeffProductDAG, '_from_node', classmethod(counting)):
            pruned = dag.prune_operators([(9, 9)])
        self.assertLessEqual(len(calls), 41)
        self.assertEqual(pruned.operator_keys, frozenset({(0, 0)}))

    def _check_long_path_sum(self, primitive, poly):
        # Inspect without recursively walking the very tree under test.
        depths = {}
        pending = [(poly.poly_obj, False)]
        while pending:
            node, ready = pending.pop()
            if id(node) in depths:
                continue
            children = [arg for arg in node._node[1:]
                        if isinstance(arg, Analytic.PTTensorCoeffProductDAG)]
            if ready:
                depths[id(node)] = 1 + max(
                    (depths[id(child)] for child in children), default=0
                )
            else:
                pending.append((node, True))
                pending.extend((child, False) for child in children)
        self.assertEqual(poly.poly_obj.operator_keys, frozenset({(0, 0)}))
        self.assertLess(depths[id(poly.poly_obj)], 30)
        # Pruning and streaming must remain safe too; key lookup alone is
        # insufficient to protect a linearly deep tensor DAG.
        pruned = poly.poly_obj.prune_operators([(9, 9)])
        self.assertEqual(pruned.operator_keys, poly.poly_obj.operator_keys)
        evaluator = Analytic.PerturbationTheoryExpressionEvaluator(
            primitive, poly, (1,)
        )
        result = evaluator.evaluate(
            [[np.array([0]), np.array([[0]])]],
            [[np.array([.1])]], np.array([.04]),
            evaluation_mode='dag', evaluation_backend='indexed',
            zero_cutoff=1e-30
        )[0][0]
        self.assertAlmostEqual(result, 1500 * .1 / np.sqrt(2), places=10)


class DAGResonancePruningTests(unittest.TestCase):
    @staticmethod
    def leaf(energy_keys, dimension=2):
        polynomial = Analytic.make_product_polynomial([np.ones(1)] * dimension,
                                               steps=0, representation='path')
        energy = Analytic.PTEnergyChangeProductSum({key: polynomial for key in energy_keys})
        coefficients = ((0, 0) + tuple(range(dimension)),)
        return Analytic.PTTensorCoeffProductDAG.from_sum(Analytic.PTTensorCoeffProductSum(
            {coefficients: energy}, ndim=dimension, canonicalize=False))

    @staticmethod
    def prune(expression, changes, fixed=1, permutations=None):
        if permutations is None:
            permutations = np.array([[0, 1]])
        return Analytic.PerturbationTheoryExpressionEvaluator._prune_resonant_dag(
            expression, [[np.array([1, 0]), permutations]], changes, fixed, 2)

    def test_resonant_factor_prunes_numerator_before_visiting_it(self):
        source = self.leaf([()], 2)
        factor = Analytic.PTEnergyChangeProductSum.monomial((0, 1, 0), 1)
        expression = source.mul_simple(factor)
        changes = [([0], [1])]
        with mock.patch.object(Analytic.PTTensorCoeffProductDAGEvaluationPlan, 'iter_terms',
                               side_effect=AssertionError('DAG expanded during pruning')), \
             mock.patch.object(Analytic.PTTensorCoeffProductDAG, 'to_eager',
                               side_effect=AssertionError('eager fallback during pruning')):
            pruned, key = self.prune(expression, changes)
        self.assertEqual(pruned, 0)
        self.assertTrue(key)
        self.assertIsNone(source._eager)

    def test_missing_metadata_raises_without_materialization(self):
        leaf = self.leaf([((0, 1, 0),)])
        missing = Analytic.PTTensorCoeffProductDAG(leaf._node)
        with mock.patch.object(Analytic.PTTensorCoeffProductDAG, 'to_eager',
                               side_effect=AssertionError('eager fallback')):
            with self.assertRaisesRegex(ValueError, 'axis metadata'):
                self.prune(missing, [([0], [1])])

    def test_partial_energy_sum_keeps_free_denominator(self):
        expression = self.leaf([((0, 1, 0),), ((0, 0, 1),)])
        pruned, key = self.prune(expression, [([0], [1])])
        self.assertTrue(key)
        remaining = next(iter(pruned.to_eager().terms.values()))
        self.assertEqual(set(remaining.terms), {((0, 0, 1),)})
        self.assertIsNone(expression._eager)

    def test_different_rows_are_not_globally_pruned(self):
        expression = self.leaf([((0, 1, 0),)])
        pruned, key = self.prune(expression, [([0], [1])],
                                permutations=np.array([[0, 1], [1, 0]]))
        self.assertIs(pruned, expression)
        self.assertFalse(key)

    def test_side_specific_and_flipped_changes(self):
        expression = self.leaf([((0, 1, 0),)])
        sides = Analytic.SideDegeneracyChanges([], [([0], [1])])
        self.assertIs(self.prune(expression, sides)[0], expression)
        self.assertEqual(self.prune(expression.flip_energy_terms(), sides)[0], 0)

    def test_permutation_and_energy_shift(self):
        expression = self.leaf([((0, 0, 1),)])
        self.assertEqual(self.prune(expression.permute((1, 0)), [([0], [1])])[0], 0)
        expression = self.leaf([((0, 2, 0),)])
        self.assertEqual(self.prune(expression.shift_energies((-1, 0)), [([0], [1])])[0], 0)

    def test_shared_dag_can_be_reused_with_different_changes(self):
        expression = self.leaf([((0, 1, 0),)])
        self.assertEqual(self.prune(expression, [([0], [1])])[0], 0)
        unpruned, key = self.prune(expression, [([1], [1])])
        self.assertIs(unpruned, expression)
        self.assertFalse(key)

    def test_identical_removals_share_a_signature_across_physical_modes(self):
        expression = self.leaf([((0, 1, 0),), ((0, 0, 1),)])
        _, first = self.prune(expression, [([0], [1])])
        _, second = self.prune(expression, [([1], [1])], permutations=np.array([[1, 0]]))
        self.assertEqual(first, second)

    def test_compiled_aliases_do_not_leak_pruning_between_requests(self):
        from Psience.VPT2.Evaluators import AnalyticExpressionStore, compiled_evaluation_context
        polynomial = Analytic.make_product_polynomial([np.ones(1)] * 2,
                                               steps=0, representation='path')
        eager = Analytic.PTTensorCoeffProductSum({((0, 0, 0, 0, 1, 1),):
            Analytic.PTEnergyChangeProductSum({((0, 1, 0),): polynomial,
                                       ((0, 0, 1),): polynomial})})
        dag = Analytic.PTTensorCoeffProductDAG.from_sum(eager)
        wrapper = Analytic.PerturbationTheoryExpressionEvaluator(
            None, Analytic.SqrtChangePoly(dag, [1], [0]), (1,), logger=False)
        reference = Analytic.PerturbationTheoryExpressionEvaluator(
            None, Analytic.SqrtChangePoly(eager, [1], [0]), (1,), logger=False)
        arguments = ([[np.array([1, 1]), np.array([[0, 1]])]],
                     [[np.ones((2,) * 4)]], np.array([.1, .17]))
        changes = [[([0], [1])], None, [([1], [1])], [([0], [1])]]
        expected = [reference.evaluate(*arguments, degenerate_changes=change,
                                       evaluation_mode='materialized') for change in changes]
        with tempfile.TemporaryDirectory() as folder:
            for location in [None, folder]:
                for _ in range(2 if location is not None else 1):
                    store = AnalyticExpressionStore(location)
                    with compiled_evaluation_context(store):
                        for change, value in zip(changes, expected):
                            actual = wrapper.evaluate(*arguments, degenerate_changes=change)
                            np.testing.assert_allclose(actual, value, rtol=1e-13, atol=1e-13)

    def test_product_fixed_contact_and_remainder_orbits(self):
        polynomial = Analytic.make_product_polynomial([np.ones(1)] * 2,
                                               steps=0, representation='path')
        bare = Analytic.PTTensorCoeffProductDAG.from_sum(Analytic.PTTensorCoeffProductSum(
            {((0, 0, 0, 0, 1, 1),): polynomial}))
        factor = Analytic.PTEnergyChangeProductSum.monomial((0, 1, 0), 1)
        left = bare.mul_simple(factor)
        product = left.mul_along(bare, ((0,), (0,)), remainder=((1,), (1,)),
                                 index_classes=((0, 0), (0, 0)))
        pruned, signature = self.prune(product, [([0], [1])])
        self.assertEqual(pruned, 0)
        self.assertTrue(signature)

    def test_uniform_remainder_orbit_is_fixed_but_one_member_is_not(self):
        polynomial = Analytic.make_product_polynomial([np.ones(1)] * 2,
                                               steps=0, representation='path')
        bare = Analytic.PTTensorCoeffProductDAG.from_sum(Analytic.PTTensorCoeffProductSum(
            {((0, 0, 0, 0, 1, 1),): polynomial}))
        for delta, changes, eliminated in [((1, 1), [([0, 1], [1, 1])], True),
                                            ((1, 0), [([0], [1])], False)]:
            left = bare.mul_simple(Analytic.PTEnergyChangeProductSum.monomial((0,) + delta, 1))
            product = left.mul_along(bare, ((), ()), remainder=((0, 1), ()),
                                     index_classes=((0, 0), (0, 0)))
            result, key = self.prune(product, changes, fixed=2)
            if eliminated:
                self.assertEqual(result, 0)
                self.assertTrue(key)
            else:
                self.assertIs(result, product)
                self.assertFalse(key)

    def test_compiled_all_zero_pruned_request_preserves_result_shape(self):
        from Psience.VPT2.Evaluators import AnalyticExpressionStore, compiled_evaluation_context
        polynomial = Analytic.make_product_polynomial([np.ones(1)] * 2,
                                               steps=0, representation='path')
        bare = Analytic.PTTensorCoeffProductDAG.from_sum(Analytic.PTTensorCoeffProductSum(
            {((0, 0, 0, 0, 1, 1),): polynomial}))
        dag = bare.mul_simple(Analytic.PTEnergyChangeProductSum.monomial((0, 1, 0), 1))
        wrapper = Analytic.PerturbationTheoryExpressionEvaluator(None,
            Analytic.SqrtChangePoly(dag, [1], [0]), (1,), logger=False)
        with compiled_evaluation_context(AnalyticExpressionStore()):
            value = wrapper.evaluate([[np.array([1, 1]), np.array([[0, 1]])]],
                [[np.ones((2,) * 4)]], np.array([.1, .17]),
                degenerate_changes=[([0], [1])])
        np.testing.assert_array_equal(value, [[0.]])

    def test_explicit_opt_out_skips_prepass_in_compiled_and_uncompiled_calls(self):
        from Psience.VPT2.Evaluators import AnalyticExpressionStore, compiled_evaluation_context
        expression = self.leaf([((0, 1, 0),), ((0, 0, 1),)])
        leaf = expression._node[1]
        expression = Analytic.PTTensorCoeffProductDAG.from_sum(leaf.mutate(
            {((0, 0, 0, 0, 1, 1),): next(iter(leaf.terms.values()))}, canonicalize=False))
        wrapper = Analytic.PerturbationTheoryExpressionEvaluator(
            None, Analytic.SqrtChangePoly(expression, [1], [0]), (1,), logger=False)
        arguments = ([[np.array([1, 1]), np.array([[0, 1]])]],
                     [[np.ones((2,) * 4)]], np.array([.1, .17]))
        changes = [([0], [1])]
        for store in [None, AnalyticExpressionStore()]:
            with compiled_evaluation_context(store, evaluation_options={'prune_fixed_resonances': False}), \
                 mock.patch.object(Analytic.PTTensorCoeffProductDAG, 'exclude_degenerate_changes',
                                   side_effect=AssertionError('disabled prepass was called')):
                actual = wrapper.evaluate(*arguments, degenerate_changes=changes)
            with compiled_evaluation_context(store, evaluation_options={'prune_fixed_resonances': True}):
                expected = wrapper.evaluate(*arguments, degenerate_changes=changes)
            np.testing.assert_allclose(actual, expected, rtol=1e-13, atol=1e-13)
            self.assertGreater(float(np.asarray(actual).max()), 0.)

    def test_opt_out_rejects_non_boolean_values(self):
        from Psience.VPT2.Evaluators import compiled_evaluation_context
        expression = self.leaf([((0, 1, 0),)])
        with compiled_evaluation_context(None, evaluation_options={'prune_fixed_resonances': 'off'}):
            with self.assertRaisesRegex(TypeError, 'must be boolean'):
                self.prune(expression, [([0], [1])])

    def test_uncompiled_runner_public_method_honors_opt_out(self):
        from Psience.VPT2 import AnalyticVPTRunner
        frequencies = np.array([.0201, .0217])
        cubic = np.zeros((2,) * 3)
        cubic[0, 1, 1] = .00008
        runner = AnalyticVPTRunner(
            [[np.diag(frequencies)/2, np.diag(frequencies)/2], [cubic, 0],
             [np.zeros((2,) * 4), 0, 0, 0, 0]], order=2, freqs=frequencies,
            internals=False, logger=False, compile=False,
            evaluation_options={'prune_fixed_resonances': False})
        states = runner.prep_states([[0, 0], [1, 0], [0, 1]],
                                    degeneracy_specs={'groups': [[[1, 0], [0, 1]]]})
        with mock.patch.object(Analytic.PTTensorCoeffProductDAG, 'exclude_degenerate_changes',
                               side_effect=AssertionError('disabled runner prepass')):
            result = runner.get_reexpressed_hamiltonian(states, order=2,
                                                        state_specific_degeneracies=True)
        self.assertIsNotNone(result)

    def test_streamed_pruning_matches_native_materialized_mask(self):
        polynomial = Analytic.make_product_polynomial([np.ones(1)] * 2,
                                               steps=0, representation='path')
        leaf = Analytic.PTTensorCoeffProductDAG.from_sum(Analytic.PTTensorCoeffProductSum(
            {((0, 0, 0, 0, 1, 1),): polynomial}))
        factor = Analytic.PTEnergyChangeProductSum({
            ((0, 1, 0),): polynomial, ((1, 0, 1),): polynomial})
        base = leaf.mul_simple(factor)
        expressions = [base, base.flip_energy_terms(), base.permute((1, 0)),
                       base.shift_energies((1, 0)),
                       base.mul_along(leaf, ((0,), (0,)), remainder=((1,), (1,)),
                                      index_classes=((0, 0), (0, 0)))]
        coefficients = [[np.arange(1, 82, dtype=float).reshape((3,) * 4) / 100]]
        frequencies = np.array([.071, .113, .193])
        for expression in expressions:
            eager = expression.to_eager()
            for permutations in [np.array([[0, 1, 2]]), np.array([[1, 0, 2]]),
                                 np.array([[0, 1, 2], [1, 0, 2]])]:
                for changes in [[([0], [1])], [([1], [1])],
                                Analytic.SideDegeneracyChanges([([0], [1])], [([1], [1])])]:
                    arguments = [[np.array([1, 2, 1]), permutations]], coefficients, frequencies
                    reference = Analytic.PerturbationTheoryExpressionEvaluator(
                        None, Analytic.SqrtChangePoly(eager, [1], [0]), (1,), logger=False)
                    candidate = Analytic.PerturbationTheoryExpressionEvaluator(
                        None, Analytic.SqrtChangePoly(expression, [1], [0]), (1,), logger=False)
                    expected = reference.evaluate(*arguments, degenerate_changes=changes,
                                                  evaluation_mode='materialized')
                    actual = candidate.evaluate(*arguments, degenerate_changes=changes,
                                                 evaluation_mode='dag')
                    np.testing.assert_allclose(actual, expected, rtol=2e-12, atol=2e-12)


import inspect,itertools,tempfile,unittest
from unittest import mock
import numpy as np
import Psience.VPT2.Analytic as A
from Psience.VPT2 import AnalyticVPTRunner


class SymbolicBlockRecurrenceTests(unittest.TestCase):
    groups={'groups':[[[1,0,0],[0,2,0]]]}
    states=[[0,0,0],[1,0,0],[0,2,0]]

    def runner(self,block=True,compile=True,scale=1.,freq_scale=1.,folder=None,order=2,
               degeneracy_handling=None):
        w=np.array([.041,.0201,.0313])*freq_scale
        v3=np.zeros((3,)*3);v4=np.zeros((3,)*4)
        for indices,value in [((0,0,0),.0003),((0,1,1),.0002),((0,0,1),.0001)]:
            for p in set(itertools.permutations(indices)):v3[p]=value*scale
        # Keep only cubic perturbations, so order-two amplitudes are quadratic.
        dipole=[[0.,np.array([.2,.1,.3]),np.zeros((3,3)),np.zeros((3,)*3)]]
        dipole += [[0.,np.zeros(3),np.zeros((3,3)),np.zeros((3,)*3)] for _ in range(2)]
        expansions=[[np.diag(w)/2,np.diag(w)/2],[v3,0],[v4,0,0,0,0]]
        if order>2:
            expansions += [[0]*5 for _ in range(order-2)]
            for axis in dipole:axis += [np.zeros((3,)*(n+1)) for n in range(3,order+1)]
        return AnalyticVPTRunner(expansions,order=order,freqs=w,internals=False,
            dipole_expansion=dipole,logger=False,compile=compile,
            expressions_folder=folder,block_recurrence=block,
            degeneracy_handling=('conditional' if block else 'projected')
            if degeneracy_handling is None else degeneracy_handling)

    def values(self,runner,groups=None,order=2):
        states=runner.prep_states(self.states,degeneracy_specs=self.groups if groups is None else groups)
        return (runner.get_energy_corrections(states,order=order),
                runner.get_transition_moment_corrections(states,order=order),
                runner.get_reexpressed_hamiltonian(states,order=order))

    def flat(self,value):
        if isinstance(value,A.BasicAPTCorrections):
            yield value.initial_states.excitations
            for states in value.final_states:yield states.excitations
            yield from self.flat(value.corrections)
        elif isinstance(value,(list,tuple)):
            for part in value:yield from self.flat(part)
        elif value is not None:yield np.asarray(value)

    def assertValues(self,left,right):
        a,b=list(self.flat(left)),list(self.flat(right))
        self.assertEqual(len(a),len(b))
        for x,y in zip(a,b):np.testing.assert_allclose(x,y,atol=1e-11,rtol=1e-10)

    def test_default_flag_and_exact_runtime_relation(self):
        self.assertIs(inspect.signature(AnalyticVPTRunner.run_simple).parameters['block_recurrence'].default,True)
        self.assertEqual(A.PerturbationTheoryEvaluator.resolve_degeneracy_handling(None),'projected')
        self.assertEqual(A.PerturbationTheoryEvaluator.resolve_degeneracy_handling('conditional'),'conditional')
        condition=A.ResonanceBlockCondition()
        self.assertEqual(vars(condition),{})
        groups=(((1,0),(0,2)),)
        p=np.array([[0,1]])
        self.assertTrue(condition.evaluate_bound(np.array([0,0]),p,np.array([1,0]),np.array([0,2]),None,(groups,))[0])
        self.assertFalse(condition.evaluate_bound(np.array([1,0]),p,np.array([1,0]),np.array([0,2]),None,(groups,))[0])
        with self.assertRaisesRegex(ValueError,'bindings'):
            condition.evaluate_bound(np.array([0,0]),p,np.array([1,0]),np.array([0,2]),None)

    def test_feedback_is_a_shared_symbolic_subgraph(self):
        runner=self.runner()
        stack=runner.eval.solver.get_conditional_stack(A.ResonanceBlockCondition(),block_recurrence=True).extend(2)
        seen=set();pending=[stack.outside[2]]
        while pending:
            term=pending.pop()
            if id(term) in seen:continue
            seen.add(id(term))
            self.assertNotIsInstance(term,(A._BlockScalarTerm,A.ProjectedTerm))
            for name in ['term','base','subterm','gen1','gen2','terms']:
                value=getattr(term,name,())
                pending.extend([value] if isinstance(value,A.PerturbationTheoryTerm) else
                               [x for x in value if isinstance(x,A.PerturbationTheoryTerm)] if isinstance(value,(list,tuple)) else [])
        self.assertIn(id(stack.hamiltonian[1]),seen)
        poly=stack.outside[2].get_poly_terms((1,-1))
        self.assertIsInstance(poly.poly_obj,A.PTTensorCoeffProductDAG)
        self.assertFalse(any(hasattr(stack,name) for name in ['states','freqs','energies','expansions']))

    def test_compiled_and_uncompiled_match_canonical_blocks_without_numeric_F(self):
        expected=self.values(self.runner(False))
        for compile in [True,False]:
            with mock.patch.object(A.AnalyticBlockExpansion,'_scalar',side_effect=AssertionError('detached numeric F')):
                actual=self.values(self.runner(compile=compile))
            self.assertValues(actual,expected)

    def test_explicit_opt_out_retains_legacy_dispatch(self):
        runner=self.runner(False)
        with mock.patch.object(runner.eval.solver,'get_conditional_stack',side_effect=AssertionError('block path used')):
            self.assertIsInstance(runner.eval._projected_corrections([self.groups['groups'][0]],None),
                                  A.ProjectedCorrectionEvaluator)
        with self.assertRaisesRegex(TypeError,'boolean'):
            AnalyticVPTRunner(runner.eval,order=2,block_recurrence='yes')

    def test_conditional_mode_selects_requested_recurrence(self):
        for block in [True,False]:
            runner=self.runner(block,degeneracy_handling='conditional')
            evaluator=runner.eval._projected_corrections([self.groups['groups'][0]],None)
            self.assertIsInstance(evaluator,A.ConditionalCorrectionEvaluator)
            self.assertIs(evaluator.stack.block_recurrence,block)

    def test_projected_keeps_native_dispatch_with_either_block_flag(self):
        for compile in [True,False]:
            expected=self.values(self.runner(False,compile=compile))
            runner=self.runner(True,compile=compile,degeneracy_handling='projected')
            with mock.patch.object(runner.eval.solver,'get_conditional_stack',
                                   side_effect=AssertionError('projected rerouted to conditional')):
                self.assertIsInstance(runner.eval._projected_corrections([self.groups['groups'][0]],None),
                                      A.ProjectedCorrectionEvaluator)
                actual=self.values(runner)
            self.assertValues(actual,expected)

    def test_filtered_keeps_its_recurrences_with_either_block_flag(self):
        for block in [False,True]:
            for compile in [True,False]:
                expected=self.values(self.runner(False,compile=compile,
                    degeneracy_handling='projected' if block else 'filtered'))
                runner=self.runner(block,compile=compile,degeneracy_handling='filtered')
                with mock.patch.object(runner.eval.solver,'get_conditional_stack',
                                       side_effect=AssertionError('filtered rerouted to conditional')):
                    self.assertIsNone(runner.eval._projected_corrections([self.groups['groups'][0]],None))
                    actual=self.values(runner)
                self.assertIs(runner.eval.solver.filtered_block_recurrence,block)
                self.assertValues(actual,expected)

    def test_cloning_preserves_explicit_opt_out(self):
        runner=self.runner(False)
        self.assertIs(runner.eval.modify_hamiltonian(None).block_recurrence,False)
        self.assertIs(runner.modify_hamiltonian(None).eval.block_recurrence,False)
        self.assertIs(inspect.signature(AnalyticVPTRunner.from_file).parameters['block_recurrence'].default,True)

    def test_rebinding_parameters_preserves_both_feedback_dependencies(self):
        runner=self.runner()
        space=runner.prep_states(self.states,degeneracy_specs=self.groups)
        first=runner.get_transition_moment_corrections(space,order=2)
        runner.eval.expansions[1][0] *= 2
        second=runner.get_transition_moment_corrections(space,order=2)
        reference=self.runner(False,scale=2.)
        self.assertValues(second,reference.get_transition_moment_corrections(
            reference.prep_states(self.states,degeneracy_specs=self.groups),order=2))
        a,b=np.asarray(first[0][0][2]),np.asarray(second[0][0][2])
        self.assertGreater(np.max(np.abs(a)),1e-8)
        np.testing.assert_allclose(b,4*a,atol=1e-12,rtol=1e-10)

    def test_runtime_blocks_are_not_frozen_in_memory_or_disk_compilation(self):
        alternate={'groups':[[[1,0,0],[0,1,0]]]}
        with tempfile.TemporaryDirectory() as folder:
            for location in [None,folder]:
                runner=self.runner(folder=location)
                for groups in [self.groups,alternate,self.groups]:
                    self.assertValues(self.values(runner,groups),self.values(self.runner(False),groups))

    def test_frequency_parameters_are_not_captured_by_the_stack(self):
        with tempfile.TemporaryDirectory() as folder:
            for scale in [1.,1.03,1.]:
                self.assertValues(self.values(self.runner(freq_scale=scale,folder=folder)),
                                  self.values(self.runner(False,freq_scale=scale)))

    def test_intermediate_normalization_matches_native_block_evaluator(self):
        results=[]
        for block in [False,True]:
            runner=self.runner(block)
            states=runner.prep_states(self.states,degeneracy_specs=self.groups)
            results.append(runner.get_reexpressed_hamiltonian(states,order=2,normalization='intermediate'))
        self.assertValues(*results)

    def test_third_order_feedback_and_normalization_match_native_blocks(self):
        # A third-order outside-block column exercises F2 feedback directly.
        # Keep a selected correction request, rather than building a full
        # third-order dipole surface in an otherwise second-order CI module.
        values=[]
        for block in [False,True]:
            runner=self.runner(block,order=3)
            space=runner.prep_states([[[[1,0,0]],[[0,1,0],[2,1,0]]]],
                                     degeneracy_specs=self.groups)
            values.append(runner.get_full_wavefunction_corrections(space,order=3))
        self.assertValues(*values)
        self.assertGreater(max(np.max(np.abs(row[3])) for row in values[1].corrections),1e-10)


    def test_conditional_inference_uses_existing_group_and_polyad_specs(self):
        specs = [
            dict(self.groups, group_filter='unfiltered'),
            {'polyads': self.groups['groups'], 'group_filter': 'unfiltered'},
            {'nT': [2, 1, 10], 'group_filter': 'unfiltered'},
            [dict(self.groups, group_filter='unfiltered'),
             {'polyads': self.groups['groups'], 'group_filter': 'unfiltered'}]
        ]
        for spec in specs:
            for compile in [True, False]:
                runner = self.runner(compile=compile)
                self.assertIsNone(runner.eval.solver.resonance_condition)
                with mock.patch.object(A.AnalyticBlockExpansion, '_scalar',
                                       side_effect=AssertionError('numerical projected fallback')):
                    actual = self.values(runner, groups=spec)
                self.assertValues(actual, self.values(self.runner(False), groups=spec))

    def test_conditional_no_resonances_do_not_reuse_previous_blocks(self):
        runner = self.runner()
        for spec in [self.groups, None, False, self.groups]:
            results = []
            for current in [runner, self.runner(False)]:
                space = current.prep_states(self.states, degeneracy_specs=spec)
                results.append((current.get_energy_corrections(space, order=2),
                                current.get_transition_moment_corrections(space, order=2)))
                if current is runner:
                    evaluator = current.eval._projected_corrections(
                        space.flat_space.degenerate_states, None)
                    self.assertIsInstance(evaluator, A.ConditionalCorrectionEvaluator)
                    self.assertIsInstance(evaluator.stack.condition, A.ResonanceBlockCondition)
                    self.assertEqual(vars(evaluator.stack.condition), {})
            self.assertValues(*results)

    def test_conditional_inference_preserves_existing_group_filter(self):
        spec = {'groups': [[[1, 0, 0], [0, 2, 0], [0, 0, 1]]]}
        runner = self.runner()
        space = runner.prep_states(self.states, degeneracy_specs=spec)
        evaluator = runner.eval._projected_corrections(space.flat_space.degenerate_states, None)
        resolved = A.ProjectedCorrectionEvaluator.resolve_blocks(space.flat_space.degenerate_states)
        self.assertEqual(evaluator.projection_bindings['projectors'],
                         (tuple(sorted(set(resolved.values()))),))
        self.assertValues(self.values(runner, groups=spec),
                          self.values(self.runner(False), groups=spec))

    def test_runner_resonances_have_no_independent_condition_input(self):
        for constructor in [AnalyticVPTRunner, AnalyticVPTRunner.construct,
                            AnalyticVPTRunner.from_hamiltonian, AnalyticVPTRunner.from_file]:
            self.assertNotIn('resonance_condition', inspect.signature(constructor).parameters)
        condition = A.SameStateCondition()
        with self.assertRaises(TypeError):
            AnalyticVPTRunner(self.runner().eval, order=2, resonance_condition=condition)
        for constructor, source in [(AnalyticVPTRunner.construct, 'not-a-molecule-file'),
                                    (AnalyticVPTRunner.from_file, 'not-a-molecule-file'),
                                    (AnalyticVPTRunner.from_hamiltonian, None)]:
            with self.assertRaisesRegex(TypeError, 'degeneracy_specs'):
                constructor(source, order=2, resonance_condition=condition)
        evaluator = self.runner(False, compile=False).eval
        evaluator.solver.resonance_condition = condition
        for mode in ['filtered', 'projected', 'conditional']:
            with self.assertRaisesRegex(TypeError, 'degeneracy_specs'):
                AnalyticVPTRunner(evaluator, order=2, degeneracy_handling=mode)
            self.assertIs(evaluator.block_recurrence, False)
            self.assertIs(evaluator.compile_expressions, False)

    def test_conditional_evaluator_infers_its_own_stack_from_resolved_groups(self):
        signature = inspect.signature(A.ConditionalCorrectionEvaluator).parameters
        self.assertNotIn('stack', signature)
        self.assertNotIn('resonance_groups', signature)
        self.assertIn('blocks', signature)
        self.assertIn('pairs', signature)
        runner = self.runner()
        evaluator = runner.eval._projected_corrections(self.groups['groups'], None)
        self.assertIsInstance(evaluator.stack.condition, A.ResonanceBlockCondition)
        self.assertEqual(evaluator.projection_bindings['projectors'],
                         ((((0, 2, 0), (1, 0, 0)),),))

class FilteredBlockRecurrenceTests(unittest.TestCase):
    # The fixture is deliberately shared with the existing symbolic-block tests.
    # Comparisons use the independent numerical projected recurrence.
    groups=SymbolicBlockRecurrenceTests.groups
    states=SymbolicBlockRecurrenceTests.states
    flat=SymbolicBlockRecurrenceTests.flat
    values=SymbolicBlockRecurrenceTests.values
    assertValues=SymbolicBlockRecurrenceTests.assertValues

    def runner(self, block=True, **options):
        options.setdefault('degeneracy_handling', 'filtered' if block else 'projected')
        return SymbolicBlockRecurrenceTests.runner(self, block, **options)

    def test_native_filtered_recurrence_and_normalization_match_matrix_blocks(self):
        for groups in [self.groups, {'groups':[[[1,0,0],[0,1,0]]]},
                       {'groups':[[[1,0,0],[0,1,0],[0,2,0]]]}]:
            for compile in [True,False]:
                expected=self.values(self.runner(False,compile=compile),groups)
                with mock.patch.object(A.ConditionalTransformationStack,'extend',side_effect=AssertionError('Conditional used')), \
                     mock.patch.object(A.ProjectedCorrectionEvaluator,'__init__',side_effect=AssertionError('projected used')), \
                     mock.patch.object(A.AnalyticBlockExpansion,'_scalar',side_effect=AssertionError('numeric F used')):
                    actual=self.values(self.runner(compile=compile),groups)
                self.assertValues(actual,expected)

    def test_energy_filters_preserve_integer_domains_and_only_filter_divisors(self):
        term=A.HamiltonianExpansionTerm([['x']],order=1,identities=[0],logger=False)
        for base in [term.get_poly_terms((1,)), A.PerturbationOperator.lookup(term).get_poly_terms((1,))]:
            scoped=A._change_domain_polynomial(base,(1,),True)
            for mode, terms in [('include',[(0,1)]), ('exclude',[(0,1)]), ('match',[((0,1),)])]:
                bare=list(base.filter_energies(terms,mode=mode).change_equations())
                selected=list(scoped.filter_energies(terms,mode=mode).change_equations())
                self.assertEqual(len(bare),len(selected))
                for (_,expected),(domains,actual) in zip(bare,selected):
                    self.assertEqual(domains,((True,(0,),(1,)),))
                    self.assertEqual(expected.format_expr(),actual.format_expr())

    def test_F_is_shared_and_exports_ordinary_change_equations(self):
        runner=self.runner();runner.eval._projected_corrections(self.groups['groups'],None)
        solver=runner.eval.solver
        f=solver.block_hamiltonian_correction(1)
        self.assertIs(f,solver.block_hamiltonian_correction(1))
        seen=set();pending=[solver.wavefunction_correction(2)]
        while pending:
            term=pending.pop()
            if term in seen:continue
            seen.add(term)
            self.assertNotIsInstance(term,(A.ConditionalOperatorTerm,A._BlockScalarTerm,A.ProjectedTerm))
            if isinstance(term,A.PerturbationTheoryTermProduct):pending += [term.gen1,term.gen2]
            elif isinstance(term,(A.ScaledPerturbationTheoryTerm,A.ShiftedEnergyBaseline)):pending += [term.base]
            elif isinstance(term,A.PerturbationOperator):pending += [term.subterm]
            elif isinstance(term,A.OperatorExpansionTerm):pass
            else:pending += list(term.expressions)
        self.assertIn(f,seen)
        poly=solver.wavefunction_correction(2).get_poly_terms((1,-1))
        equations=list(poly.change_equations())
        self.assertTrue(equations)
        self.assertTrue(any(domains for domains,_ in equations))
        for domains,equation in equations:
            for retain,origin,change in domains:
                self.assertIsInstance(retain,bool)
                self.assertTrue(all(type(v) in (int,np.int64,np.int32) for v in origin+change))
            for value in equation.poly_obj.terms.values():
                self.assertIsInstance(value,A.PTEnergyChangeProductSum)
                for path in value.terms:
                    self.assertTrue(all(type(row[0]) is int for row in path))
        self.assertNotIn('PathMask',poly.format_expr())
        self.assertFalse(any(hasattr(f,name) for name in ['states','freqs','energies','expansions']))

    def test_pruning_rebinding_and_parameter_dependence(self):
        alternate={'groups':[[[1,0,0],[0,1,0]]]}
        with tempfile.TemporaryDirectory() as folder:
            runner=self.runner(folder=folder)
            for groups in [self.groups,alternate,self.groups]:
                self.assertValues(self.values(runner,groups),self.values(self.runner(False),groups))
            runner.eval.expansions[1][0] *= 2
            self.assertValues(self.values(runner),self.values(self.runner(False,scale=2)))
            for scale in [1.03,1.]:
                self.assertValues(self.values(self.runner(freq_scale=scale,folder=folder)),
                                  self.values(self.runner(False,freq_scale=scale)))

    def test_pruning_opt_out_preserves_results_and_cache_reuse(self):
        runner=self.runner()
        expected=self.values(self.runner(False))
        for enabled in [True,False,True]:
            runner.eval.evaluation_options['prune_fixed_resonances']=enabled
            self.assertValues(self.values(runner),expected)

    def test_legacy_and_block_policies_do_not_alias_in_one_disk_cache(self):
        from Psience.VPT2.Evaluators import _fingerprint
        with tempfile.TemporaryDirectory() as folder:
            hashes={}
            for block in [False,True,False,True]:
                runner=self.runner(block,folder=folder,degeneracy_handling='filtered')
                runner.eval.evaluation_options['prune_fixed_resonances']=False
                actual=self.values(runner)
                reference=self.runner(False,degeneracy_handling='projected' if block else 'filtered')
                reference.eval.evaluation_options['prune_fixed_resonances']=False
                self.assertValues(actual,self.values(reference))
                hashes[block]=_fingerprint(runner.eval.solver)
            self.assertNotEqual(hashes[False],hashes[True])

    def test_no_resonance_and_opt_out_preserve_legacy_filtered(self):
        for groups in [None,[],[[[1,0,0]]]]:
            a=self.runner();b=self.runner(False,degeneracy_handling='filtered')
            args=dict(degeneracy_specs=None if groups is None else {'groups':groups})
            sa=a.prep_states(self.states,**args);sb=b.prep_states(self.states,**args)
            self.assertValues(a.get_energy_corrections(sa),b.get_energy_corrections(sb))
            self.assertFalse(a.eval.solver.filtered_block_recurrence)
        runner=self.runner(False,degeneracy_handling='filtered')
        self.values(runner)
        self.assertFalse(runner.eval.solver.filtered_block_recurrence)
        for mode in ['conditional','projected']:
            runner=self.runner(degeneracy_handling=mode)
            selected=runner.eval._projected_corrections(self.groups['groups'],None)
            self.assertIsInstance(selected,A.ConditionalCorrectionEvaluator if mode=='conditional' else A.ProjectedCorrectionEvaluator)
            self.assertFalse(runner.eval.solver.filtered_block_recurrence)

    def test_intermediate_H_blocks_and_third_order_feedback(self):
        values=[]
        for block in [False,True]:
            runner=self.runner(block)
            space=runner.prep_states(self.states,degeneracy_specs=self.groups)
            values.append(runner.get_reexpressed_hamiltonian(space,order=2,normalization='intermediate'))
        self.assertValues(*values)
        values=[]
        for block in [False,True]:
            runner=self.runner(block,order=3)
            space=runner.prep_states([[[[1,0,0]],[[0,1,0],[2,1,0]]]],degeneracy_specs=self.groups)
            values.append(runner.get_full_wavefunction_corrections(space,order=3))
        self.assertValues(*values)

    def test_change_domain_prepass_skips_rejected_subtree_before_expansion(self):
        poly=A.make_product_polynomial([np.ones(1)],steps=0,representation='path')
        leaf=A.PTTensorCoeffProductDAG.from_sum(A.PTTensorCoeffProductSum({((1,0,0),):poly}))
        dag=leaf.with_change_domain((1,),True)
        rows=[[np.array([2]),np.array([[0]])]]
        groups=(((0,),(1,)),)
        stats={}
        with mock.patch.object(A.PTTensorCoeffProductDAGEvaluationPlan,'iter_terms',side_effect=AssertionError('expanded before pruning')):
            selected,digest=dag.select_change_domains(rows,(groups,),1,1,statistics=stats)
        self.assertEqual(selected,0);self.assertTrue(digest)
        self.assertEqual(stats['change_domains_pruned'],1)
        self.assertIs(dag._node[1],leaf)
        selected,_=dag.select_change_domains([[np.array([0]),np.array([[0]])]],(groups,),1,1)
        self.assertIs(selected,leaf)

    def test_fourth_order_polynomial_recurrence_matches_finite_basis(self):
        from Psience.BasisReps import HarmonicOscillatorProductBasis,BasisStateSpace
        order=4;w=np.array([.04]);force=.004
        hs=[A.AnalyticPerturbationTheorySolver.from_order(order,internals=False,logger=False).hamiltonian_expansion[0],
            A.HamiltonianExpansionTerm([['x']],order=1,identities=[0],logger=False)]
        hs += [A.ZeroTerm(logger=False) for _ in range(order-1)]
        solver=A.AnalyticPerturbationTheorySolver(hs,logger=False)
        solver.filtered_block_recurrence=True
        coefficients=[[np.diag(w)/2,np.diag(w)/2],[np.array([force])]]+[[0.] for _ in range(order-1)]
        evaluator=A.PerturbationTheoryEvaluator(solver,coefficients,freqs=w,compile=False)
        basis=HarmonicOscillatorProductBasis(1);states=BasisStateSpace(basis,np.arange(14)[:,None])
        x=basis.representation('x',coeffs=np.ones(1),axes=[[0],[0]]).get_representation_matrix(states,states,zero_element_warning=False)
        x=x.asarray() if hasattr(x,'asarray') else np.asarray(x)
        energies=(states.excitations[:,0]+.5)*w[0]
        P=np.eye(len(states),dtype=bool);P[:2,:2]=True
        gap=energies[:,None]-energies[None,:]
        Y=[np.eye(len(states))];X=[np.zeros_like(x)];N=[np.eye(len(states))];F=[np.diag(energies)]
        bindings=dict(projectors=((((0,),(1,)),),),scalar_count=0,scalar_order=len(coefficients))
        def element(term,a,b):
            total=0.
            for change,rows in evaluator.get_diff_map([[np.array([a]),[np.array([b])]]]).items():
                expression=A.PerturbationTheoryExpressionEvaluator(term,term.get_poly_terms(change),change,logger=False)
                value = float(np.asarray(expression.evaluate(rows,coefficients,w,projection_bindings=bindings,zero_cutoff=1e-30)).ravel()[0])
                exported = 0.
                if not A.nput.is_numeric(expression.expr):
                    for domains, equation in expression.expr.change_equations():
                        valid = True
                        for retain, origin, delta in domains:
                            left = a + (origin[0] if origin else 0)
                            right = left + (delta[0] if delta else 0)
                            inside = left == right or left in (0,1) and right in (0,1)
                            valid &= left >= 0 and right >= 0 and (inside if retain else not inside)
                        if valid:
                            bare = A.PerturbationTheoryExpressionEvaluator(term,equation,change,logger=False)
                            exported += float(np.asarray(bare.evaluate(rows,coefficients,w,zero_cutoff=1e-30)).ravel()[0])
                self.assertAlmostEqual(value,exported,places=12)
                total += value
            return total
        for n in range(1,order+1):
            norm=-.5*sum((Y[j].T@Y[n-j] for j in range(1,n)),np.zeros_like(x))
            N.append(np.where(P,norm,0))
            raw=force*x@Y[n-1]
            outside=raw-sum((X[n-r]@F[r] for r in range(1,n)),np.zeros_like(x))
            X.append(np.where(P,0,-outside/np.where(P,1,gap)))
            B=raw-sum((N[n-r]@F[r] for r in range(1,n)),np.zeros_like(x))
            F.append(np.where(P,(B+B.T)/2,0));Y.append(X[n]+N[n])
            for source,target in [(0,0),(0,1),(0,2),(1,0),(1,2)]:
                self.assertAlmostEqual(element(solver.full_wavefunction_correction(n),source,target),Y[n][target,source],places=12)
                self.assertAlmostEqual(element(solver.block_hamiltonian_correction(n),source,target),F[n][target,source],places=12)


import itertools
import math
import tempfile
import unittest
from unittest import mock

import numpy as np
import Psience.VPT2.Analytic as A
from Psience.VPT2 import AnalyticVPTRunner, PerturbationTheoryHamiltonian
from Psience.VPT2.Evaluators import _OccupationCoefficientProjection


class SymbolicActionExpansionTests(unittest.TestCase):
    @staticmethod
    def model(ndim=3, internals=False, scale=1., freq_scale=1., compile=True, folder=None):
        rng = np.random.default_rng(410)
        w = np.array([.013,.029,.047][:ndim])*freq_scale
        def symmetric(rank, magnitude):
            x = rng.normal(size=(ndim,)*rank)*magnitude*scale
            return sum(x.transpose(p) for p in itertools.permutations(range(rank)))/math.factorial(rank)
        v3,v4 = symmetric(3,.0003),symmetric(4,.00002)
        if internals:
            # G derivatives are symmetric within coordinate and momentum
            # slots, and need not have potential-tensor permutation symmetry.
            g1 = rng.normal(size=(ndim,)*3)*.0001*scale
            g1 = (g1+g1.swapaxes(-1,-2))/2
            g2 = rng.normal(size=(ndim,)*4)*.00001*scale
            g2 = (g2+g2.swapaxes(0,1))/2
            g2 = (g2+g2.swapaxes(-1,-2))/2
            coefficients = [[np.diag(w)/2,np.diag(w)/2],[v3,g1],[v4,g2,.000007*scale]]
        else:
            coefficients = [[np.diag(w)/2,np.diag(w)/2],[v3,0],[v4,0,0,0,0]]
        solver = A.AnalyticPerturbationTheorySolver.from_order(2,internals=internals,logger=False)
        return A.PerturbationTheoryEvaluator(solver,coefficients,w,compile=compile,expressions_folder=folder)

    def assertExpansion(self, left, right, atol=1e-12):
        for a,b in zip(left,right):
            np.testing.assert_allclose(a,b,rtol=1e-12,atol=atol)

    @staticmethod
    def native_energies(evaluator, states):
        # Oracle only: the implementation never samples these states.
        solver = A.AnalyticPerturbationTheorySolver(evaluator.solver.hamiltonian_expansion,logger=False)
        prepared = evaluator._prep_expansions(evaluator.expansions)
        identity = np.arange(len(evaluator.freqs))[None]
        total = np.zeros(len(states))
        for n in (0,2):
            term = solver.energy_correction(n)
            wrapper = A.PerturbationTheoryExpressionEvaluator(term,term.get_poly_terms(()),(),logger=False)
            total += np.asarray(wrapper.evaluate([(s,identity) for s in states],prepared,
                                                  evaluator.freqs,zero_cutoff=0)).reshape(-1)
        return total

    def test_polypath_all_operations_without_sampling_or_eager_expansion(self):
        p = A.PolyPath.from_coeffs([[2,3,4],[1,-2]],prefactor=3,steps=2)
        q = A.PolyPath.from_coeffs([[3,-1],[2,0,1]],steps=0)
        projected = A.PolyPath._from_node('project',(p,(1,),(0,)),1,(1,))
        linear = A.PolyPath._from_node('linear',((p,2.),(q,-3.)),2,(2,2))
        paths = [p,p+q,linear,p.scale(2.5),p.shift((2,-1)),p.permute((1,0)),
                 p.permutation_sum(((0,1),(1,0))),p.mul_simple(q),
                 p.mul_along(q,[(0,),(1,)]),projected,p.permute((2,0,1),allow_padding=True)]
        def oracle(path, powers):
            eager = path.to_eager()
            polynomials = eager.polys if isinstance(eager,A.ProductPTPolynomialSum) else [eager]
            value = 0.
            for poly in polynomials:
                weight = poly.prefactor*2**(-poly.steps/2)
                for i,power in enumerate(powers):
                    axis = poly.coeffs[i]
                    weight *= sum(axis[k]*math.comb(k,power)*(-.5)**(k-power)
                                  for k in range(power,len(axis)))
                value += weight
            return value
        for path in paths:
            for powers in itertools.product(range(3),repeat=path.ndim):
                expected = oracle(path,powers)
                with (mock.patch.object(A.PolyPath,'to_eager',side_effect=AssertionError('eager expansion')),
                      mock.patch.object(A.PolyPath,'evaluate_polynomial',side_effect=AssertionError('state sampling'))):
                    self.assertAlmostEqual(path.coefficient(powers,shift=-.5),expected,places=11)
        with self.assertRaises(ValueError):p.coefficient((-1,))
        with self.assertRaises(ValueError):p.coefficient((1.5,))
        self.assertEqual(p.coefficient((0,0,1)),0)

    def test_deep_and_shared_coefficient_requests_are_iterative(self):
        path = A.PolyPath.from_coeffs([[1,2,3]],steps=0)
        for _ in range(40):
            path = A.PolyPath._from_node('add',(path,path),1,(2,))
        for i in range(1800):
            path = path.shift((1 if i%2 == 0 else -1,))
        self.assertEqual(path.coefficient((2,),shift=-.5),3*2.**40)
        self.assertEqual(path.coefficient((1,),shift=-.5),-2.**40)

    def test_one_mode_closed_form_and_both_sources(self):
        w,a,b = .043,.0003,.00002
        solver = A.AnalyticPerturbationTheorySolver.from_order(2,internals=False,logger=False)
        coefficients = [[np.array([[w/2]]),np.array([[w/2]])],
                        [np.full((1,)*3,a),0],[np.full((1,)*4,b),0,0,0,0]]
        expected = [3*b/8-7*a*a/(16*w),np.array([w]),np.array([[1.5*b-15*a*a/(4*w)]])]
        for compiled in (False,True):
            evaluator = A.PerturbationTheoryEvaluator(solver,coefficients,np.array([w]),compile=compiled)
            for source in ('energy','hamiltonian'):
                expansion,kernels = evaluator.get_action_expansion(correction=source)
                self.assertExpansion(expansion,expected,atol=1e-15)
                self.assertEqual(set(kernels),{(n,p) for n in (0,2) for p in ((),(1,),(2,),(1,1))})

    def test_coupled_modes_reconstruct_energies_and_match_nielsen(self):
        evaluator = self.model()
        states = np.array(list(itertools.product(range(3),repeat=3)))
        expected = self.native_energies(evaluator,states)
        v3,v4 = evaluator.expansions[1][0],evaluator.expansions[2][0]
        nielsen = PerturbationTheoryHamiltonian._get_Nielsen_xmat(evaluator.freqs,6*v3,24*v4,None,None).sum(axis=0)
        reference = None
        for compiled in (False,True):
            evaluator.compile_expressions = compiled
            for source in ('energy','hamiltonian'):
                result,_ = evaluator.get_action_expansion(correction=source)
                C,linear,X = result
                I = states+.5
                actual = C+I@linear+np.einsum('si,ij,sj->s',I,X,I)
                np.testing.assert_allclose(actual,expected,atol=1e-13,rtol=1e-13)
                np.testing.assert_allclose(X,np.triu(nielsen),atol=1e-13,rtol=1e-12)
                if reference is None:reference = result
                self.assertExpansion(result,reference)

    def test_internal_kinetic_and_scalar_terms_preserve_constant(self):
        evaluator = self.model(internals=True)
        states = np.array(list(itertools.product(range(3),repeat=3)))
        expected = self.native_energies(evaluator,states)
        for source in ('energy','hamiltonian'):
            (C,linear,X),_ = evaluator.get_action_expansion(correction=source)
            I = states+.5
            np.testing.assert_allclose(C+I@linear+np.einsum('si,ij,sj->s',I,X,I),expected,atol=1e-13,rtol=1e-13)
            self.assertNotEqual(C,0)

    def test_lower_degree_second_order_terms_preserve_linear_actions(self):
        w = np.array([.023,.041]);shift = np.array([.0002,.0003]);constant = .0007
        base = A.AnalyticPerturbationTheorySolver.from_order(2,internals=False,logger=False)
        perturbation = A.HamiltonianExpansionTerm([['x','x'],[]],order=2,identities=[0,2],logger=False)
        solver = A.AnalyticPerturbationTheorySolver(
            [base.hamiltonian_expansion[0],A.ZeroTerm(logger=False),perturbation],logger=False)
        coefficients = [[np.diag(w)/2]*2,[0,0],[np.diag(shift),0,constant,0,0]]
        evaluator = A.PerturbationTheoryEvaluator(solver,coefficients,w)
        for source in ('energy','hamiltonian'):
            result,_ = evaluator.get_action_expansion(correction=source)
            self.assertExpansion(result,[constant,w+shift,np.zeros((2,2))],atol=1e-15)

    def test_cubic_occupation_coefficients_cancel_symbolically(self):
        for internals in (False,True):
            evaluator = self.model(internals=internals)
            for source in ('energy','hamiltonian'):
                kernels = evaluator.solver.action_expansion_terms(correction=source)
                raw = kernels[2,()].poly_obj._node[1]
                for powers in ((3,),(2,1),(1,2),(1,1,1)):
                    # Export explicitly collects identical force products and
                    # canonical frequency rows; no numerical tensors are bound.
                    expression = raw.project_coefficients(powers).to_eager()
                    for value in expression.terms.values():
                        rows = value.terms.values() if isinstance(value,A.PTEnergyChangeProductSum) else [value]
                        for numerator in rows:
                            self.assertAlmostEqual(A.PolyPath.from_polynomial(numerator).coefficient(()),0.,places=13)

    def test_resonance_groups_flags_and_conditional_stack_do_not_enter(self):
        evaluator = self.model()
        expected,kernels = evaluator.get_action_expansion()
        evaluator.solver.resonance_condition = A.ResonanceBlockCondition()
        evaluator.solver.filtered_block_recurrence = True
        for handling in ('conditional','filtered','projected'):
            evaluator.degeneracy_handling = handling
            evaluator._filtered_change_bindings = dict(projectors=((((1,0,0),(0,2,0)),),))
            with (mock.patch.object(A.ConditionalTransformationStack,'extend',side_effect=AssertionError('Conditional route')),
                 mock.patch.object(A.ProjectedCorrectionEvaluator,'__init__',side_effect=AssertionError('projected route')),
                 mock.patch.object(A.PolyPath,'evaluate_polynomial',side_effect=AssertionError('occupation sampling')),
                 mock.patch.object(PerturbationTheoryHamiltonian,'_invert_action_expansion_tensors',side_effect=AssertionError('state fit'))):
                # Only construction is under the polynomial-evaluation guard:
                # numerical contraction legitimately evaluates constant kernels.
                symbolic = evaluator.solver.action_expansion_terms()
                self.assertEqual(len(symbolic),8)
            for source in ('energy','hamiltonian'):
                actual,_ = evaluator.get_action_expansion(correction=source)
                self.assertExpansion(actual,expected)

    def test_disk_and_memory_cache_rebind_force_constants_and_frequencies(self):
        with tempfile.TemporaryDirectory() as folder:
            evaluator = self.model(ndim=2,folder=folder)
            first,_ = evaluator.get_action_expansion()
            stats = evaluator.compilation_statistics()
            evaluator.expansions[1][0] *= 1.7
            evaluator.expansions[2][0] *= .3
            evaluator.freqs *= 1.2
            evaluator.expansions[0] = [np.diag(evaluator.freqs)/2]*2
            changed,_ = evaluator.get_action_expansion()
            self.assertEqual(evaluator.compilation_statistics()['compilations'],stats['compilations'])
            self.assertFalse(np.allclose(first[2],changed[2]))
            evaluator.compile_expressions = False
            direct,_ = evaluator.get_action_expansion()
            self.assertExpansion(changed,direct)
            warm = self.model(ndim=2,folder=folder)
            warm.expansions,warm.freqs = evaluator.expansions,evaluator.freqs
            resumed,_ = warm.get_action_expansion()
            self.assertExpansion(resumed,changed)
            self.assertEqual(warm.compilation_statistics()['compilations'],0)

    def test_zero_coefficients_are_not_baked_into_symbolic_kernels(self):
        evaluator = self.model(ndim=2)
        saved = evaluator.expansions[1][0].copy()
        evaluator.expansions[1][0][:] = 0
        evaluator.get_action_expansion()
        compiled = evaluator.compilation_statistics()['compilations']
        evaluator.expansions[1][0][:] = saved
        actual,_ = evaluator.get_action_expansion()
        self.assertEqual(evaluator.compilation_statistics()['compilations'],compiled)
        fresh,_ = self.model(ndim=2).get_action_expansion()
        self.assertExpansion(actual,fresh)

    def test_symbolic_derivative_matches_parameter_rebinding(self):
        evaluator = self.model(ndim=1)
        kernels = evaluator.precompile_action_expansion()
        coefficient = kernels[2,(2,)]
        prepared = evaluator._prep_expansions(evaluator.expansions)
        w = evaluator.freqs[0]
        a = prepared[1][0][0,0,0]
        epsilon = 1e-7
        values = []
        for delta in (-epsilon,epsilon):
            trial = [[x.copy() if hasattr(x,'copy') else x for x in row] for row in prepared]
            trial[1][0][0,0,0] = a+delta
            values.append(coefficient.evaluate_coefficient([trial],np.array([w]),indices=(0,))[0])
        derivative = (values[1]-values[0])/(2*epsilon)
        self.assertAlmostEqual(derivative,-15*a/(2*w),places=10)
        values = [coefficient.evaluate_coefficient([prepared],np.array([w+delta]),indices=(0,))[0]
                  for delta in (-epsilon,epsilon)]
        self.assertAlmostEqual((values[1]-values[0])/(2*epsilon),15*a*a/(4*w*w),places=10)

    def test_interfaces_and_reject_unsupported_or_bound_definitions(self):
        evaluator = self.model(ndim=2)
        runner = AnalyticVPTRunner(evaluator,order=2,logger=False,dipole_expansion=[])
        result,_ = runner.get_action_expansion()
        reference,_ = evaluator.get_action_expansion()
        self.assertExpansion(result,reference)
        with self.assertRaises(ValueError):evaluator.get_action_expansion(order=-1)
        with self.assertRaises(ValueError):evaluator.get_action_expansion(correction='wavefunction')
        with self.assertRaises(ValueError):evaluator.get_action_expansion(degenerate_changes=[(1,-2)])
        compiled = evaluator.precompile_action_expansion()
        prepared = evaluator._prep_expansions(evaluator.expansions)
        for indices in ((.5,),(2,),(-1,),()):
            with self.assertRaises(ValueError):
                compiled[2,(2,)].evaluate_coefficient([prepared],evaluator.freqs,indices=indices)
        # compile=False must also hold inside an outer compiled context.
        from Psience.VPT2.Evaluators import compiled_evaluation_context
        evaluator.compile_expressions = False
        with compiled_evaluation_context(evaluator.expression_store):
            with mock.patch.object(evaluator.expression_store,'compile',side_effect=AssertionError('opt-out ignored')):
                uncompiled,_ = evaluator.get_action_expansion()
        self.assertExpansion(uncompiled,reference)
        evaluator.solver = A.AnalyticPerturbationTheorySolver.from_order(
            2,internals=False,logger=False,polynomial_representation='eager')
        eager,_ = evaluator.get_action_expansion()
        self.assertExpansion(eager,reference)
        evaluator.solver.allowed_energy_changes = [(1,)]
        with self.assertRaises(ValueError):evaluator.get_action_expansion()
        evaluator = self.model(ndim=2)
        evaluator.solver.hamiltonian_expansion[1] = A.HamiltonianExpansionTerm(
            [['x']*2],order=1,identities=[0],logger=False)
        with self.assertRaises(ValueError):evaluator.get_action_expansion()
        projection = _OccupationCoefficientProjection((1,))
        transform = projection.compiler()
        mask = A._ChangeDomainIndex(True,0)
        bound = A.PTEnergyChangeProductSum({((mask,0),):A.PolyPath.from_coeffs([[1]],steps=0)})
        with self.assertRaises(ValueError):transform(((1,0,0,0,0),),bound)
        evaluator = self.model(ndim=2)
        evaluator.solver.hamiltonian_expansion[2] = A.HamiltonianExpansionTerm(
            [['x']*6],order=2,identities=[0],logger=False)
        with self.assertRaises(ValueError):evaluator.get_action_expansion()


class AnyOrderActionExpansionTests(unittest.TestCase):
    @staticmethod
    def model(terms, dimensions=1, compile=True, folder=None):
        # Each entry is (PT order, operator degree, sparse symmetric tensor data).
        w = np.array([.043,.067,.091,.119][:dimensions])
        base = A.AnalyticPerturbationTheorySolver.from_order(2,internals=False,logger=False)
        maximum = max((order for order,_,_ in terms),default=0)
        H = [base.hamiltonian_expansion[0]]+[A.ZeroTerm(logger=False) for _ in range(maximum)]
        coefficients = [[np.diag(w)/2]*2]+[[0]*5 for _ in range(maximum)]
        for order,degree,data in terms:
            H[order] = A.HamiltonianExpansionTerm([['x']*degree],order=order,identities=[0],logger=False)
            tensor = np.zeros((dimensions,)*degree)
            for indices,value in data:
                for permutation in A.UniquePermutations(indices).permutations():
                    tensor[tuple(permutation)] = value
            coefficients[order][0] = tensor
        solver = A.AnalyticPerturbationTheorySolver(H,logger=False)
        return A.PerturbationTheoryEvaluator(solver,coefficients,w,compile=compile,expressions_folder=folder)

    @staticmethod
    def reconstruct(tensors, states):
        actions = np.asarray(states)+.5
        values = np.full(len(actions),tensors[0],dtype=float)
        for degree,tensor in enumerate(tensors[1:],1):
            for index in itertools.combinations_with_replacement(range(actions.shape[1]),degree):
                values += tensor[index]*np.prod(actions[:,index],axis=1)
        return values

    def assertTensors(self, left, right):
        self.assertEqual(len(left),len(right))
        for a,b in zip(left,right):np.testing.assert_allclose(a,b,atol=1e-13,rtol=1e-12)

    def test_primitive_construction_matches_explicit_assignments(self):
        class RepeatedSigns:
            def __init__(self, values):self.values = values
            def permutations(self):return np.array(list(itertools.permutations(self.values)))

        state = np.array([2,3,1])
        frequencies = np.array([.043,.067,.091])
        for degree in range(1,7):
            fast = A.OperatorExpansionTerm([['x']*degree],order=0,identities=[0],logger=False)
            expected = fast.get_changes()
            with mock.patch.object(A,'UniquePermutations',RepeatedSigns):
                explicit = fast.get_changes()
            self.assertEqual(list(expected),list(explicit))
            # An equivalent user symmetrizer retains the general assignment
            # algorithm, giving an independent check on multinomial counting.
            slow = A.OperatorExpansionTerm([['x']*degree],order=0,identities=[0],
                symmetrizers=[lambda indices:tuple(sorted(indices))],logger=False)
            tensor = (1+np.sum(np.indices((3,)*degree)**2,axis=0))*.001
            changes = [c for c in ((),(1,),(2,),(1,-1),(3,),(2,-1))
                       if sum(map(abs,c))<=degree and sum(map(abs,c))%2==degree%2]
            for change in changes:
                values = []
                for term in (fast,slow):
                    wrapper = A.PerturbationTheoryExpressionEvaluator(term,term.get_poly_terms(change),change)
                    values.append(wrapper.evaluate([(state,np.arange(3)[None])],[[tensor]],frequencies,
                        evaluation_mode='dag',evaluation_backend='indexed',zero_cutoff=0.)[0])
                np.testing.assert_allclose(values[0],values[1],atol=1e-12,rtol=1e-12)

    def test_arbitrary_order_patterns_and_validation(self):
        for order in range(13):
            powers = A.AnalyticPerturbationTheorySolver.action_expansion_powers(order)
            self.assertEqual(len(powers),2**(order//2+1))
            self.assertEqual(len(powers),len(set(powers)))
            self.assertIn((),powers)
            for pattern in powers:
                self.assertTrue(all(p>0 for p in pattern))
                self.assertLessEqual(sum(pattern),order//2+1)
        fourth = A.AnalyticPerturbationTheorySolver.action_expansion_powers(4)
        self.assertTrue({(3,),(2,1),(1,2),(1,1,1)} <= set(fourth))
        sixth = A.AnalyticPerturbationTheorySolver.action_expansion_powers(6)
        self.assertTrue({(3,1),(1,3),(2,2),(2,1,1),(1,2,1),(1,1,2),(1,1,1,1)} <= set(sixth))
        evaluator = self.model([])
        for invalid in (-1,2.5,True,None):
            with self.assertRaises(ValueError):evaluator.get_action_expansion(order=invalid)

    def test_harmonic_and_odd_requested_orders(self):
        evaluator = self.model([])
        for source in ('energy','hamiltonian'):
            reference,k = evaluator.get_action_expansion(order=0,correction=source)
            self.assertTensors(reference,[0.,evaluator.freqs])
            self.assertEqual(set(k),{(0,()),(0,(1,))})
            actual,k = evaluator.get_action_expansion(order=1,correction=source)
            self.assertTensors(actual,reference)
            self.assertTrue(all(n%2==0 for n,_ in k))
        evaluator = self.model([(2,2,[((0,0),.001)])])
        even,_ = evaluator.get_action_expansion(order=4)
        odd,k = evaluator.get_action_expansion(order=5)
        self.assertTensors(even,odd)
        self.assertEqual({n for n,_ in k},{0,2,4})

    def test_quadratic_recurrence_through_eighth_order_has_no_spurious_actions(self):
        g = .001
        for compiled in (True,False):
            evaluator = self.model([(2,2,[((0,0),g)])],compile=compiled)
            w = evaluator.freqs[0]
            binomial = 1.
            expected = w
            for k in range(1,5):
                binomial *= (.5-(k-1))/k
                expected += w*binomial*(2*g/w)**k
            for source in ('energy','hamiltonian'):
                tensors,kernels = evaluator.get_action_expansion(order=8,correction=source)
                self.assertEqual(len(tensors),6)
                self.assertEqual({n for n,_ in kernels},{0,2,4,6,8})
                self.assertAlmostEqual(tensors[0],0.,places=13)
                self.assertAlmostEqual(tensors[1][0],expected,places=13)
                for tensor in tensors[2:]:np.testing.assert_allclose(tensor,0.,atol=1e-13,rtol=0)

    def test_cubic_action_tensor_has_distinct_mixed_powers_and_three_anchors(self):
        a,b,c = .000002,.000003,.0000004
        terms = [(4,6,[((0,0,0,0,1,1),a),((0,0,1,1,1,1),b),((0,0,1,1,2,2),c)])]
        for compiled in (True,False):
            evaluator = self.model(terms,dimensions=3,compile=compiled)
            expected = [0.,evaluator.freqs+np.array([45*b/8,45*a/8,0]),
                        np.zeros((3,3)),np.zeros((3,3,3))]
            expected[3][0,0,1] = 45*a/2
            expected[3][0,1,1] = 45*b/2
            expected[3][0,1,2] = 90*c
            for source in ('energy','hamiltonian'):
                tensors,k = evaluator.get_action_expansion(order=4,correction=source)
                self.assertTensors(tensors,expected)
                self.assertTrue({(4,(2,1)),(4,(1,2)),(4,(1,1,1))} <= set(k))

    def test_quartic_action_tensor_has_four_anchors_and_quantum_lower_terms(self):
        a,b = .0000002,.00000003
        terms = [(6,8,[((0,0,0,0,1,1,2,2),a),((0,0,1,1,2,2,3,3),b)])]
        for compiled in (True,False):
            evaluator = self.model(terms,dimensions=4,compile=compiled)
            expected = [0.,evaluator.freqs,np.zeros((4,)*2),np.zeros((4,)*3),np.zeros((4,)*4)]
            expected[2][1,2] = 315*a/2
            expected[4][0,0,1,2] = 630*a
            expected[4][0,1,2,3] = 2520*b
            for source in ('energy','hamiltonian'):
                tensors,k = evaluator.get_action_expansion(order=6,correction=source,energy_expansion_order=6)
                self.assertTensors(tensors,expected)
                self.assertIn((6,(2,1,1)),k)
                self.assertIn((6,(1,1,1,1)),k)
                # default: E6 is contracted from expanded E<=4 and Y<=3
                tensors,k = evaluator.get_action_expansion(order=6,correction=source)
                self.assertTensors(tensors,expected)
                self.assertIsInstance(k[6,None],A.FactoredActionExpansion)

    def test_twelfth_order_direct_term_generates_seventh_rank(self):
        from Psience.BasisReps import HarmonicOscillatorBasis
        strength = 2e-12
        evaluator = self.model([(12,14,[((0,)*14,strength)])])
        q = HarmonicOscillatorBasis.qmatrix_ho(40).toarray()
        states = np.arange(4)[:,None]
        expected = (states[:,0]+.5)*evaluator.freqs[0]+strength*np.diag(np.linalg.matrix_power(q,14))[:4]
        for source in ('energy','hamiltonian'):
            tensors,k = evaluator.get_action_expansion(order=12,correction=source)
            self.assertEqual(len(tensors),8)
            self.assertAlmostEqual(float(tensors[7].ravel()[0]),strength*math.comb(14,7)/2**7,places=18)
            np.testing.assert_allclose(self.reconstruct(tensors,states),expected,atol=1e-12,rtol=1e-12)
            self.assertEqual({n for n,_ in k},set(range(0,13,2)))

    def test_mixed_cubic_quartic_recurrence_matches_native_matrix_vpt(self):
        from Psience.BasisReps import HarmonicOscillatorProductBasis,BasisStateSpace,ArrayStateIndexer
        from Psience.VPT2.Solver import PerturbationTheorySolver
        from McUtils.Scaffolding import NullLogger,NullCheckpointer
        a,b = .0003,.00002
        w = .043
        basis = HarmonicOscillatorProductBasis([40],indexer=ArrayStateIndexer([40]))
        def representation(word,value):
            rank = len(word)
            return basis.representation(*word,coeffs=np.full((1,)*rank,value),axes=[list(range(rank))]*2)
        h0 = representation(['x']*2,w/2)+representation(['p']*2,w/2)
        states = np.arange(4)[:,None]
        for order,cubic in ((4,a),(6,0.)):
            terms = [(2,4,[((0,0,0,0),b)])]
            if cubic:terms.append((1,3,[((0,0,0),cubic)]))
            evaluator = self.model(terms)
            matrix = PerturbationTheorySolver(
                [h0,representation(['x']*3,cubic),representation(['x']*4,b)]+[0]*(order-2),
                BasisStateSpace(basis,states),order=order,handle_strong_couplings=False,
                logger=NullLogger(),checkpointer=NullCheckpointer(None),results=NullCheckpointer(None),
                zero_element_warning=False)
            expected = matrix.apply_VPT().energy_corrs.sum(axis=1)
            reference = None
            for source in ('energy','hamiltonian'):
                tensors,_ = evaluator.get_action_expansion(order=order,correction=source)
                np.testing.assert_allclose(self.reconstruct(tensors,states),expected,atol=1e-12,rtol=1e-12)
                if reference is None:reference=tensors
                self.assertTensors(tensors,reference)

    def test_higher_order_cache_rebinding_and_warm_disk(self):
        with tempfile.TemporaryDirectory() as folder:
            evaluator = self.model([(2,2,[((0,0),.001)])],folder=folder)
            evaluator.get_action_expansion(order=6)
            count = evaluator.compilation_statistics()['compilations']
            evaluator.freqs *= 1.2
            evaluator.expansions[0] = [np.diag(evaluator.freqs)/2]*2
            evaluator.expansions[2][0] *= 1.7
            changed,_ = evaluator.get_action_expansion(order=6)
            self.assertEqual(evaluator.compilation_statistics()['compilations'],count)
            evaluator.compile_expressions = False
            direct,_ = evaluator.get_action_expansion(order=6)
            self.assertTensors(changed,direct)
            warm = self.model([(2,2,[((0,0),.0017)])],folder=folder)
            warm.freqs,warm.expansions = evaluator.freqs,evaluator.expansions
            result,_ = warm.get_action_expansion(order=6)
            self.assertTensors(result,changed)
            self.assertEqual(warm.compilation_statistics()['compilations'],0)

    def test_all_requested_hamiltonian_orders_are_validated(self):
        evaluator = self.model([(4,8,[((0,)*8,.0001)])])
        # The unused invalid fourth-order term does not affect VPT2.
        evaluator.get_action_expansion(order=2)
        with self.assertRaisesRegex(ValueError,'degree bound'):evaluator.get_action_expansion(order=4)
        evaluator = self.model([(4,5,[((0,)*5,.0001)])])
        with self.assertRaisesRegex(ValueError,'parity'):evaluator.get_action_expansion(order=4)

    def test_higher_order_construction_is_symbolic_and_resonance_independent(self):
        evaluator = self.model([(4,6,[((0,)*6,.000001)])])
        evaluator.solver.resonance_condition = A.ResonanceBlockCondition()
        evaluator.solver.filtered_block_recurrence = True
        with (mock.patch.object(A.PolyPath,'evaluate_polynomial',side_effect=AssertionError('state sampling')),
              mock.patch.object(A.PolyPath,'to_eager',side_effect=AssertionError('polynomial flattening')),
              mock.patch.object(A.PTTensorCoeffProductDAG,'to_eager',side_effect=AssertionError('tensor flattening')),
              mock.patch.object(A.ConditionalTransformationStack,'extend',side_effect=AssertionError('Conditional route'))):
            for source in ('energy','hamiltonian'):
                kernels = evaluator.solver.action_expansion_terms(order=4,correction=source)
                self.assertEqual(len(kernels),24)
                self.assertTrue(all(not kernel.poly_obj.has_change_domains for kernel in kernels.values()))


class FactoredActionExpansionTests(unittest.TestCase):
    """Orders above the expansion orders contract expanded factors exactly."""

    @staticmethod
    def model(ndim=3, compile=True, folder=None):
        rng = np.random.default_rng(410)
        w = np.array([.013,.029,.047][:ndim])
        def symmetric(rank, magnitude):
            x = rng.normal(size=(ndim,)*rank)*magnitude
            return sum(x.transpose(p) for p in itertools.permutations(range(rank)))/math.factorial(rank)
        potentials = [symmetric(3,.0003),symmetric(4,.00002),symmetric(5,.000002),symmetric(6,.0000002)]
        coefficients = [[np.diag(w)/2]*2]+[[v,0,0,0,0] for v in potentials]
        solver = A.AnalyticPerturbationTheorySolver.from_order(4,internals=False,logger=False)
        return A.PerturbationTheoryEvaluator(solver,coefficients,w,compile=compile,expressions_folder=folder)

    @staticmethod
    def matrix_energies(evaluator, states, order):
        """Oracle: Rayleigh-Schrodinger PT in a product basis that is exact for these states."""
        import scipy.sparse as sp
        freqs = np.asarray(evaluator.freqs);ndim = len(freqs);states = np.asarray(states)
        size = int(states.max())+3*order//2+2
        ladder = np.diag(np.sqrt(np.arange(1,size)),1)
        q1 = sp.csr_matrix((ladder+ladder.T)/np.sqrt(2))
        q = []
        for i in range(ndim):
            op = sp.identity(1,format='csr')
            for k in range(ndim):op = sp.kron(op,q1 if k == i else sp.identity(size,format='csr'),format='csr')
            q.append(op)
        H = [None]
        for row in evaluator.expansions[1:]:
            tensor = row[0];matrix = 0
            for index in itertools.product(range(ndim),repeat=tensor.ndim):
                if tensor[index]:
                    term = q[index[0]]*tensor[index]
                    for i in index[1:]:term = term@q[i]
                    matrix = matrix+term
            H.append(sp.csr_matrix(matrix))
        grid = np.array(list(itertools.product(range(size),repeat=ndim)))
        harmonic = (grid+.5)@freqs
        energies = []
        for state in states:
            k = int(np.ravel_multi_index(tuple(state),(size,)*ndim))
            denominator = harmonic[k]-harmonic;denominator[k] = np.inf
            psi = [np.eye(1,len(harmonic),k)[0]];E = [harmonic[k]]
            for m in range(1,order+1):
                E.append(sum((H[a]@psi[m-a])[k] for a in range(1,min(m,len(H)-1)+1)))
                rhs = sum((H[a]@psi[m-a] if a < len(H) else 0)-E[a]*psi[m-a] for a in range(1,m+1))
                psi.append(rhs/denominator)
            energies.append(E)
        return np.array(energies)

    reconstruct = staticmethod(AnyOrderActionExpansionTests.reconstruct)

    def assertMatchesMatrix(self, tensors, evaluator, order, states=None):
        if states is None:states = np.array(list(itertools.product(range(3),repeat=len(evaluator.freqs))))
        reference = self.matrix_energies(evaluator,states,order)
        np.testing.assert_allclose(self.reconstruct(tensors,states),reference[:,::2].sum(axis=1),
                                   atol=1e-12*np.abs(reference[:,order]).max(),rtol=1e-12)
        self.assertGreater(np.abs(reference[:,order]).max(),1e-7)

    def test_E4_from_expanded_E2_and_Y2_matches_matrix_perturbation_theory(self):
        for compiled in (True,False):
            evaluator = self.model(compile=compiled)
            tensors,kernels = evaluator.get_action_expansion(order=4,energy_expansion_order=2,
                                                             wavefunction_expansion_order=2)
            self.assertEqual(len(tensors),4)
            plan = kernels[4,None]
            self.assertIsInstance(plan,A.FactoredActionExpansion)
            self.assertEqual({n for n,p in kernels if p is not None},{0,2})
            self.assertEqual((plan.expanded_energies,plan.expanded_wavefunctions,plan.factored_wavefunctions),
                             ((2,),(1,2),()))
            self.assertEqual(plan.factor_labels,(('H',1),('H',2),('H',3),('H',4),('Y',1),('Y',2)))
            self.assertMatchesMatrix(tensors,evaluator,4)
            second,_ = evaluator.get_action_expansion(order=2)
            fourth = [a-b for a,b in zip(tensors,second+[0])]
            self.assertTrue(np.any(fourth[3]) and np.any(fourth[1]))

    def test_factored_E4_equals_expanded_E4(self):
        evaluator = self.model(ndim=1,compile=False)
        expanded,kernels = evaluator.get_action_expansion(order=4)
        self.assertIn((4,(3,)),kernels)
        for expansion in ((2,2),(2,1),(0,0)):
            factored,kernels = evaluator.get_action_expansion(order=4,energy_expansion_order=expansion[0],
                                                              wavefunction_expansion_order=expansion[1])
            self.assertIn((4,None),kernels)
            AnyOrderActionExpansionTests.assertTensors(self,factored,expanded)

    def test_lower_expansion_orders_and_sixth_order(self):
        evaluator = self.model(ndim=2,compile=False)
        for order,expansion in ((4,(2,1)),(4,(0,0)),(6,(2,1)),(6,(2,2)),(6,(0,0))):
            tensors,kernels = evaluator.get_action_expansion(order=order,energy_expansion_order=expansion[0],
                                                             wavefunction_expansion_order=expansion[1])
            self.assertEqual(len(tensors),order//2+2)
            plan = kernels[order,None]
            self.assertEqual(plan.factored_wavefunctions,tuple(range(expansion[1]+1,order//2+1)))
            self.assertIs(kernels.get((expansion[0]+2,None)),plan)
            self.assertMatchesMatrix(tensors,evaluator,order)

    def test_rebinding_reuses_compiled_factor_kernels(self):
        with tempfile.TemporaryDirectory() as folder:
            evaluator = self.model(ndim=2,folder=folder)
            options = dict(order=4,energy_expansion_order=2,wavefunction_expansion_order=2)
            evaluator.get_action_expansion(**options)
            count = evaluator.compilation_statistics()['compilations']
            evaluator.freqs = evaluator.freqs*1.1
            evaluator.expansions[0] = [np.diag(evaluator.freqs)/2]*2
            evaluator.expansions[1][0] = evaluator.expansions[1][0]*1.3
            evaluator.expansions[2][0] = evaluator.expansions[2][0]*.7
            changed,_ = evaluator.get_action_expansion(**options)
            self.assertEqual(evaluator.compilation_statistics()['compilations'],count)
            self.assertMatchesMatrix(changed,evaluator,4)
            evaluator.compile_expressions = False
            direct,_ = evaluator.get_action_expansion(**options)
            AnyOrderActionExpansionTests.assertTensors(self,changed,direct)
            warm = self.model(ndim=2,folder=folder)
            warm.freqs,warm.expansions = evaluator.freqs,evaluator.expansions
            resumed,_ = warm.get_action_expansion(**options)
            AnyOrderActionExpansionTests.assertTensors(self,resumed,changed)
            self.assertEqual(warm.compilation_statistics()['compilations'],0)

    def test_factor_kernels_are_symbolic_and_options_are_validated(self):
        evaluator = self.model(ndim=2,compile=False)
        solver = evaluator.solver
        with (mock.patch.object(A.PolyPath,'evaluate_polynomial',side_effect=AssertionError('state sampling')),
              mock.patch.object(A.PTTensorCoeffProductDAG,'to_eager',side_effect=AssertionError('tensor flattening'))):
            kernels = solver.action_expansion_terms(4,energy_expansion_order=2,wavefunction_expansion_order=2)
            plan = kernels[4,None]
            for label in plan.factor_labels:
                for change in plan.factor_changes(label,2):
                    for (fixed,free),kernel in plan.factor_kernels(label,change).items():
                        self.assertEqual(len(fixed),len(change))
                        self.assertEqual(tuple(kernel.poly_change),(0,)*len(change))
        self.assertNotIn((4,None),solver.action_expansion_terms(4))
        for invalid in (-1,1.5,True,None):
            with self.assertRaises(ValueError):solver.action_expansion_terms(4,energy_expansion_order=invalid)
            with self.assertRaises(ValueError):solver.action_expansion_terms(4,wavefunction_expansion_order=invalid)
        with self.assertRaises(NotImplementedError):
            solver.action_expansion_terms(4,resonance_correction=True,energy_expansion_order=2)
        # same scalar from both sources above the expansion order
        energy,_ = evaluator.get_action_expansion(order=4,energy_expansion_order=2)
        block,_ = evaluator.get_action_expansion(order=4,correction='hamiltonian',energy_expansion_order=2)
        AnyOrderActionExpansionTests.assertTensors(self,energy,block)
        # a factored Y meets an exact harmonic degeneracy (2 w0 = w1) explicitly
        evaluator.freqs = np.array([.02,.04])
        evaluator.expansions[0] = [np.diag(evaluator.freqs)/2]*2
        with self.assertRaisesRegex(ValueError,'degeneracy'):
            evaluator.get_action_expansion(order=2,energy_expansion_order=0,wavefunction_expansion_order=0)

    @staticmethod
    def fermi_runner(order, scale=1., **options):
        """Two modes with w0 = 2 w1 + 0.0004 and anharmonic terms through H[order]."""
        rng = np.random.default_rng(11)
        w = np.array([.041, .0201])
        w[0] = 2*w[1]+.0004
        def symmetric(rank, magnitude):
            t = np.zeros((2,)*rank)
            for index in itertools.combinations_with_replacement(range(2), rank):
                value = rng.normal()*magnitude
                for p in set(itertools.permutations(index)):t[p] = value
            return t
        potentials = [symmetric(3, 3e-4)]+[symmetric(o+2, 1e-4/3**(o-2)) for o in range(2, order+1)]
        expansions = [[np.diag(w)/2]*2, [scale*potentials[0], 0]]+[
            [scale**o*potentials[o-1], 0, 0, 0, 0] for o in range(2, order+1)]
        from Psience.VPT2 import AnalyticVPTRunner
        runner = AnalyticVPTRunner(expansions, order=order, freqs=w, internals=False, logger=False,
                                     compile=False, evaluation_mode='actions', **options)
        return runner, w, potentials

    fermi_states = [[0, 0], [1, 0], [0, 2], [0, 1], [1, 1], [0, 3], [2, 0], [1, 2], [0, 4]]
    fermi_polyad = {'polyads': [[[1, 0], [0, 2]]]}

    def test_actions_resonance_blocks_match_the_native_filtered_recurrence(self):
        results = {}
        for expansion in ((4, 3), (2, 1), (0, 0)):
            runner, _, _ = self.fermi_runner(3, energy_expansion_order=expansion[0],
                                             wavefunction_expansion_order=expansion[1])
            results[expansion] = runner.run_VPT(self.fermi_states, order=3, degeneracy_specs=self.fermi_polyad,
                                                calculate_intensities=False, force_return_on_crash=False)
        native = results[4, 3]
        self.assertEqual(len(native.degenerate_states), 3)
        for expansion in ((2, 1), (0, 0)):
            factored = results[expansion]
            np.testing.assert_allclose(np.asarray(factored.energy_corrections), np.asarray(native.energy_corrections),
                                       rtol=0, atol=1e-15)
            for mine, reference in zip(factored.degenerate_hamiltonian_corrections,
                                       native.degenerate_hamiltonian_corrections):
                np.testing.assert_allclose(np.asarray(mine), np.asarray(reference), rtol=0, atol=1e-15)
            np.testing.assert_allclose(factored.energies, native.energies, rtol=0, atol=1e-15)
        # the off-diagonal Fermi coupling is odd in order: F[3] is factored for (2, 1)
        self.assertGreater(np.abs(np.asarray(native.degenerate_hamiltonian_corrections[0][3])).max(), 1e-5)

    def test_factored_resonance_blocks_converge_to_exact_eigenvalues(self):
        import scipy.sparse as sp
        states = self.fermi_states[:6]

        def exact(w, potentials, scale, size=36):
            ladder = np.diag(np.sqrt(np.arange(1, size)), 1)
            q1 = sp.csr_matrix((ladder+ladder.T)/np.sqrt(2))
            eye = sp.identity(size, format='csr')
            q = [sp.kron(q1, eye, format='csr'), sp.kron(eye, q1, format='csr')]
            n = np.arange(size)
            H = sp.diags(np.add.outer(w[0]*(n+.5), w[1]*(n+.5)).ravel()).tocsr()
            for o, tensor in enumerate(potentials, 1):
                for index in itertools.product(range(2), repeat=tensor.ndim):
                    if tensor[index]:
                        term = q[index[0]]*tensor[index]*scale**o
                        for i in index[1:]:term = term@q[i]
                        H = H+term
            return np.linalg.eigvalsh(H.toarray())

        for order, ratio in ((4, 40), (6, 150)):
            errors = []
            for scale in (.25, .125):
                runner, w, potentials = self.fermi_runner(order, scale, energy_expansion_order=0,
                                                          wavefunction_expansion_order=0)
                result = runner.run_VPT(states, order=order, degeneracy_specs=self.fermi_polyad,
                                        calculate_intensities=False, force_return_on_crash=False)
                levels = exact(w, potentials, scale)
                errors.append(max(np.min(np.abs(levels-e)) for e in result.energies))
            with self.subTest(order=order):
                # truncation error of order order+2 in the scale, resonant blocks included
                self.assertGreater(errors[0]/errors[1], ratio)


class OperatorActionExpansionTests(unittest.TestCase):
    flat = SymbolicBlockRecurrenceTests.flat
    assertValues = SymbolicBlockRecurrenceTests.assertValues

    @staticmethod
    def hot_states():
        states = []
        for initial in ([0,0],[1,0],[0,2],[1,2]):
            finals = []
            for delta in ((1,0),(-1,0),(0,2),(1,-1),(-2,1)):
                target = np.array(initial)+delta
                if np.all(target >= 0):finals.append(target.tolist())
            states.append([initial,finals])
        return states

    @staticmethod
    def dipole():
        return [0.,np.array([.2,.3]),np.array([[.01,.02],[.02,.03]]),np.full((2,)*3,.001)]

    def test_hot_bands_mixed_changes_and_permuted_modes(self):
        for compiled in (False,True):
            evaluator = SymbolicActionExpansionTests.model(ndim=2,compile=compiled)
            arguments = dict(order=2,operator_type='transition_moment')
            expected = evaluator.get_operator_corrections(self.dipole(),self.hot_states(),**arguments)
            actual = evaluator.get_operator_corrections(self.dipole(),self.hot_states(),
                operator_action_expansion=True,**arguments)
            self.assertValues(actual,expected)
            if compiled:
                self.assertGreater(evaluator.compilation_statistics()['operator_coefficient_cache_hits'],0)

    def test_harmonic_dipole_through_fourth_order_matches_native_matrix(self):
        from Psience.BasisReps import HarmonicOscillatorBasis
        q = HarmonicOscillatorBasis.qmatrix_ho(32).toarray()
        strengths = [.2,.003,.00004]
        matrix = sum(value*np.linalg.matrix_power(q,degree)
                     for value,degree in zip(strengths,(1,3,5)))
        expansion = [0.]+[np.full((1,)*degree,strengths[(degree-1)//2] if degree%2 else 0.)
                           for degree in range(1,6)]
        requests = [[[n],[[m] for m in range(7) if (m-n)%2]] for n in (0,1,3)]
        for compiled in (False,True):
            solver = A.AnalyticPerturbationTheorySolver(
                A.AnalyticPerturbationTheorySolver.from_order(2,internals=False,logger=False).hamiltonian_expansion[:1],logger=False)
            evaluator = A.PerturbationTheoryEvaluator(solver,[[np.array([[.02]])]*2],
                np.array([.04]),compile=compiled)
            result = evaluator.get_operator_corrections(expansion,requests,order=4,
                operator_type='transition_moment',operator_action_expansion=True)
            for initial,finals,corrections in zip(result.initial_states.excitations,
                                                 result.final_states,result.corrections):
                expected = matrix[finals.excitations[:,0],initial[0]]
                # The existing analytic correction API returns minus the
                # physical matrix element; preserve that public convention.
                np.testing.assert_allclose(-np.sum(corrections,axis=0),expected,atol=1e-12,rtol=1e-12)

    def test_scalar_operator_includes_diagonal_and_constant(self):
        requests = [[[0],[[0],[1],[2]]],[[2],[[0],[2],[3]]]]
        for compiled in (False,True):
            solver = A.AnalyticPerturbationTheorySolver(
                A.AnalyticPerturbationTheorySolver.from_order(2,internals=False,logger=False).hamiltonian_expansion[:1],logger=False)
            evaluator = A.PerturbationTheoryEvaluator(solver,[[np.array([[.02]])]*2],
                np.array([.04]),compile=compiled)
            expansion = [.7,np.array([.2]),np.array([[.03]])]
            kwargs = dict(order=2,operator_type=0)
            expected = evaluator.get_operator_corrections(expansion,requests,**kwargs)
            actual = evaluator.get_operator_corrections(expansion,requests,operator_action_expansion=True,**kwargs)
            self.assertValues(actual,expected)

    def test_filtered_resonances_preserve_all_branches_and_opt_out(self):
        fixture = FilteredBlockRecurrenceTests()
        for compiled in (False,True):
            runner = fixture.runner(compile=compiled)
            space = runner.prep_states(fixture.states,degeneracy_specs=fixture.groups)
            expected = runner.get_transition_moment_corrections(space,order=2)
            with (mock.patch.object(A.ConditionalTransformationStack,'extend',side_effect=AssertionError('Conditional')),
                  mock.patch.object(A.ProjectedCorrectionEvaluator,'__init__',side_effect=AssertionError('projected')),
                  mock.patch.object(A.AnalyticBlockExpansion,'_scalar',side_effect=AssertionError('numeric F'))):
                actual = runner.get_transition_moment_corrections(space,order=2,operator_action_expansion=True)
            self.assertValues(actual,expected)
            self.assertValues(runner.get_transition_moment_corrections(space,order=2,
                operator_action_expansion=False),expected)

    def test_domains_survive_projection_pruning_and_equation_export(self):
        primitive = A.HamiltonianExpansionTerm([['x']],order=1,identities=[0],logger=False)
        polynomial = A._change_domain_polynomial(primitive.get_poly_terms((1,)),(1,),True)
        projected = polynomial.project_coefficients((),shift=0.,fixed_powers=(0,),preserve_domains=True)
        equations = list(projected.change_equations())
        self.assertTrue(equations)
        self.assertEqual(equations[0][0],((True,(0,),(1,)),))
        self.assertTrue(projected.poly_obj.has_change_domains)
        exported = projected.poly_obj.to_eager()
        self.assertIsInstance(exported,A.PTTensorCoeffProductSum)
        binding = ((((0,),(1,)),),)
        selected,_ = projected.poly_obj.select_change_domains(
            [(np.array([2]),np.array([[0]]))],binding,1,1)
        self.assertEqual(selected,0)

    def test_symbolic_operator_coefficients_keep_zero_external_powers(self):
        solver = A.AnalyticPerturbationTheorySolver(
                A.AnalyticPerturbationTheorySolver.from_order(2,internals=False,logger=False).hamiltonian_expansion[:1],logger=False)
        with (mock.patch.object(A.PolyPath,'evaluate_polynomial',side_effect=AssertionError('sampling')),
              mock.patch.object(A.PolyPath,'to_eager',side_effect=AssertionError('eager polynomial')),
              mock.patch.object(A.PTTensorCoeffProductDAG,'to_eager',side_effect=AssertionError('eager tensor')),
              mock.patch.object(A.ConditionalTransformationStack,'extend',side_effect=AssertionError('Conditional'))):
            kernels = solver.operator_action_expansion_terms(4,(1,))
        self.assertIn((0,(0,),()),kernels)
        self.assertIn((2,(1,),()),kernels)
        self.assertIn((2,(0,),(1,)),kernels)
        self.assertTrue(all(tuple(kernel.poly_change)==(1,) for kernel in kernels.values()))
        self.assertFalse(any(kernel.poly_obj.has_change_domains for kernel in kernels.values()))
        self.assertIn((3,5),kernels[2,(1,),()].poly_obj.operator_keys)

    def test_coefficients_rebind_forces_frequencies_and_runtime_groups(self):
        fixture = FilteredBlockRecurrenceTests()
        alternate = {'groups':[[[1,0,0],[0,1,0]]]}
        runner = fixture.runner()
        for index,groups in enumerate((fixture.groups,alternate,fixture.groups)):
            if index == 1:
                runner.eval.expansions[1][0] *= 1.3
                runner.eval.freqs *= 1.01
            space = runner.prep_states(fixture.states,degeneracy_specs=groups)
            expected = runner.get_transition_moment_corrections(space,order=2)
            actual = runner.get_transition_moment_corrections(space,order=2,operator_action_expansion=True)
            self.assertValues(actual,expected)

    def test_disk_cache_warm_instances_and_changed_inputs(self):
        with tempfile.TemporaryDirectory() as folder:
            for scale in (1.,1.,1.2):
                evaluator = SymbolicActionExpansionTests.model(ndim=2,folder=folder,scale=scale)
                kwargs = dict(order=2,operator_type='transition_moment')
                expected = evaluator.get_operator_corrections(self.dipole(),self.hot_states(),**kwargs)
                before = evaluator.compilation_statistics()['compilations']
                actual = evaluator.get_operator_corrections(self.dipole(),self.hot_states(),
                    operator_action_expansion=True,**kwargs)
                self.assertValues(actual,expected)
                if scale == 1.2:
                    self.assertEqual(evaluator.compilation_statistics()['compilations'],before)

    def test_public_run_simple_flag_and_mode_validation(self):
        self.assertIs(inspect.signature(AnalyticVPTRunner.run_simple).parameters['operator_action_expansion'].default,False)
        evaluator = SymbolicActionExpansionTests.model(ndim=2)
        with self.assertRaises(TypeError):
            evaluator.get_operator_corrections(self.dipole(),self.hot_states(),order=2,operator_action_expansion='yes')
        fixture = FilteredBlockRecurrenceTests()
        for mode in ('projected','conditional'):
            runner = fixture.runner(degeneracy_handling=mode)
            space = runner.prep_states(fixture.states,degeneracy_specs=fixture.groups)
            with self.assertRaisesRegex(ValueError,'native filtered'):
                runner.get_transition_moment_corrections(space,order=2,operator_action_expansion=True)


class ActionsEvaluationModeTests(unittest.TestCase):
    assertValues = SymbolicBlockRecurrenceTests.assertValues
    flat = SymbolicBlockRecurrenceTests.flat

    def test_energy_and_operator_per_call_modes_with_both_backends(self):
        from Psience.VPT2.Evaluators import AnalyticCorrectionCompiler as Compiler
        for compiled in (False,True):
            evaluator = SymbolicActionExpansionTests.model(ndim=2,compile=compiled)
            states = np.array([[0,0],[1,0],[0,2],[2,1]])
            expected = evaluator.get_energy_corrections(states,order=2)
            with mock.patch.object(Compiler,'evaluate_action_expansion',wraps=Compiler.evaluate_action_expansion) as route:
                actual = evaluator.get_energy_corrections(states,order=2,evaluation_mode='actions')
            self.assertGreater(route.call_count,0)
            self.assertTrue(all(not call.args[0].change for call in route.call_args_list))
            self.assertValues(actual,expected)
            arguments = dict(order=2,operator_type='transition_moment')
            expected = evaluator.get_operator_corrections(OperatorActionExpansionTests.dipole(),
                OperatorActionExpansionTests.hot_states(),**arguments)
            with mock.patch.object(Compiler,'evaluate_action_expansion',wraps=Compiler.evaluate_action_expansion) as route:
                actual = evaluator.get_operator_corrections(OperatorActionExpansionTests.dipole(),
                    OperatorActionExpansionTests.hot_states(),evaluation_mode='actions',**arguments)
            self.assertGreater(route.call_count,0)
            self.assertTrue(any(call.args[0].change for call in route.call_args_list))
            self.assertValues(actual,expected)

    def test_filtered_blocks_energies_moments_and_hamiltonian(self):
        fixture = FilteredBlockRecurrenceTests()
        for compiled in (False,True):
            runner = fixture.runner(compile=compiled)
            for groups in (fixture.groups,{'groups':[[[1,0,0],[0,1,0]]]}):
                expected = fixture.values(runner,groups)
                runner.eval.evaluation_options['evaluation_mode'] = 'actions'
                with (mock.patch.object(A.ConditionalTransformationStack,'extend',side_effect=AssertionError('Conditional')),
                      mock.patch.object(A.ProjectedCorrectionEvaluator,'__init__',side_effect=AssertionError('projected')),
                      mock.patch.object(A.AnalyticBlockExpansion,'_scalar',side_effect=AssertionError('numeric F'))):
                    actual = fixture.values(runner,groups)
                self.assertValues(actual,expected)
                runner.eval.evaluation_options.pop('evaluation_mode')

    def test_full_run_override_inherits_and_restores(self):
        from Psience.VPT2.Evaluators import AnalyticCorrectionCompiler as Compiler, _current_evaluation_mode
        fixture = FilteredBlockRecurrenceTests();runner = fixture.runner()
        space = runner.prep_states(fixture.states,degeneracy_specs=fixture.groups)
        options = dict(order=2,clear_caches=False,force_return_on_crash=False)
        expected = runner.run_VPT(space,**options)
        seen=[];original=Compiler.evaluate_action_expansion
        def observe(wrapper,*args,**kwargs):
            seen.append(tuple(wrapper.change))
            return original(wrapper,*args,**kwargs)
        with mock.patch.object(Compiler,'evaluate_action_expansion',side_effect=observe):
            actual = runner.run_VPT(space,evaluation_mode='actions',**options)
        self.assertIn((),seen);self.assertTrue(any(seen))
        self.assertIsNone(_current_evaluation_mode.get())
        self.assertEqual(runner.eval.evaluation_options['evaluation_mode'],'direct')
        for name in ('energy_corrections','degenerate_hamiltonian_corrections','transition_moment_corrections'):
            self.assertValues(getattr(actual,name),getattr(expected,name))
        runner.eval.evaluation_options['evaluation_mode']='actions'
        with mock.patch.object(Compiler,'evaluate_action_expansion',side_effect=AssertionError('actions selected')):
            runner.run_VPT(space,evaluation_mode='direct',**options)

    def test_public_factories_capture_mode_and_run_simple(self):
        fixture = FilteredBlockRecurrenceTests();runner=fixture.runner()
        for interface in (AnalyticVPTRunner,AnalyticVPTRunner.construct,AnalyticVPTRunner.from_hamiltonian,
                          AnalyticVPTRunner.from_file,AnalyticVPTRunner.run_simple,AnalyticVPTRunner.run_VPT):
            self.assertIn('evaluation_mode',inspect.signature(interface).parameters)
        with mock.patch.object(AnalyticVPTRunner,'construct',return_value=(runner,fixture.states)) as construct:
            result=AnalyticVPTRunner.run_simple('fixture',fixture.states,evaluation_mode='actions',
                degeneracy_specs=fixture.groups,force_return_on_crash=False)
            self.assertEqual(construct.call_args.kwargs['evaluation_mode'],'actions')
            self.assertIsNotNone(result.energy_corrections)
        configured=AnalyticVPTRunner(runner.eval,order=2,evaluation_mode='actions',
            dipole_expansion=runner.dipole_expansion,logger=False,degeneracy_handling='filtered')
        self.assertEqual(configured.eval.evaluation_options['evaluation_mode'],'actions')

    def test_mode_validation_branch_identity_and_exception_cleanup(self):
        from Psience.VPT2.Evaluators import _current_evaluation_mode, compiled_evaluation_context, current_compilation
        fixture=FilteredBlockRecurrenceTests()
        for branch in ('projected','conditional'):
            runner=fixture.runner(degeneracy_handling=branch)
            space=runner.prep_states(fixture.states,degeneracy_specs=fixture.groups)
            for call in (runner.get_energy_corrections,runner.get_transition_moment_corrections):
                with self.assertRaisesRegex(ValueError,'native filtered'):
                    call(space,order=2,evaluation_mode='actions')
            self.assertEqual(runner.eval.degeneracy_handling,branch)
        evaluator=SymbolicActionExpansionTests.model(ndim=2)
        with self.assertRaisesRegex(ValueError,'evaluation mode'):
            evaluator.get_energy_corrections([[0,0]],evaluation_mode='typo')
        with self.assertRaisesRegex(RuntimeError,'probe'):
            with compiled_evaluation_context(evaluator.expression_store,
                    evaluation_options={'evaluation_mode':'actions'}):
                self.assertEqual(_current_evaluation_mode.get(),'actions')
                self.assertNotIn('evaluation_mode',current_compilation()[2])
                raise RuntimeError('probe')
        self.assertIsNone(_current_evaluation_mode.get())

    def test_nested_backend_selection_is_independent_of_actions(self):
        from Psience.VPT2.Evaluators import compiled_evaluation_context, AnalyticCorrectionCompiler as Compiler
        from Psience.VPT2.Evaluators import current_compilation, _current_evaluation_mode
        evaluator=SymbolicActionExpansionTests.model(ndim=2,compile=False)
        expected=evaluator.get_energy_corrections([[0,0],[1,2]],order=2)
        seen=[];original=Compiler.evaluate_action_expansion
        def observe(*args,**kwargs):
            seen.append(current_compilation() is not None)
            return original(*args,**kwargs)
        with compiled_evaluation_context(evaluator.expression_store,evaluation_options={'evaluation_mode':'actions'}):
            with mock.patch.object(Compiler,'evaluate_action_expansion',side_effect=observe):
                actual=evaluator.get_energy_corrections([[0,0],[1,2]],order=2)
            self.assertEqual(_current_evaluation_mode.get(),'actions')
        self.assertTrue(seen);self.assertFalse(any(seen));self.assertValues(actual,expected)
        evaluator.compile_expressions=True;seen.clear()
        with compiled_evaluation_context(None,evaluation_options={'evaluation_mode':'actions'}):
            with mock.patch.object(Compiler,'evaluate_action_expansion',side_effect=observe):
                actual=evaluator.get_energy_corrections([[0,0],[1,2]],order=2)
        self.assertTrue(seen);self.assertTrue(all(seen));self.assertValues(actual,expected)


class ActionDirectSelectionTests(unittest.TestCase):
    flat = SymbolicBlockRecurrenceTests.flat
    assertValues = SymbolicBlockRecurrenceTests.assertValues

    @staticmethod
    def harmonic(modes, *, compile=True, evaluation_mode=None, evaluation_options=None,
                 infer_freqs=False, degeneracy_handling='filtered'):
        w=np.linspace(.011,.051,modes)
        base=A.AnalyticPerturbationTheorySolver.from_order(2,internals=False,logger=False)
        solver=A.AnalyticPerturbationTheorySolver(base.hamiltonian_expansion[:1],logger=False)
        return A.PerturbationTheoryEvaluator(solver,[[np.diag(w)/2,np.diag(w)/2]],
            freqs=None if infer_freqs else w,compile=compile,evaluation_mode=evaluation_mode,
            evaluation_options=evaluation_options,degeneracy_handling=degeneracy_handling)

    @classmethod
    def harmonic_runner(cls,modes,**opts):
        evaluator=cls.harmonic(modes,**opts)
        dipole=[[0.,np.linspace(.1,.3,modes)]]
        dipole += [[0.,np.zeros(modes)] for _ in range(2)]
        return AnalyticVPTRunner(evaluator,order=0,logger=False,dipole_expansion=dipole,
            compile=evaluator.compile_expressions,degeneracy_handling=evaluator.degeneracy_handling)

    @staticmethod
    def states(modes):
        return np.concatenate((np.zeros((1,modes),dtype=int),np.eye(modes,dtype=int)))

    def test_construction_threshold_and_explicit_overrides(self):
        for modes in (1,6,7,12):
            for infer in (False,True):
                evaluator=self.harmonic(modes,infer_freqs=infer)
                self.assertEqual(evaluator.evaluation_options['evaluation_mode'],
                                 'actions' if modes>6 else 'direct')
        for modes in (6,7):
            for mode in ('direct','actions'):
                evaluator=self.harmonic(modes,evaluation_mode=mode)
                self.assertEqual(evaluator.evaluation_options['evaluation_mode'],mode)
        for invalid in ('compiled','dag','typo'):
            with self.assertRaisesRegex(ValueError,'during construction'):
                self.harmonic(7,evaluation_mode=invalid)

    def test_evaluation_options_and_wrapped_evaluator_resolution(self):
        for mode in (None,'direct','actions'):
            options={'evaluation_mode':mode}
            evaluator=self.harmonic(7,evaluation_options=options)
            self.assertEqual(evaluator.evaluation_options['evaluation_mode'],mode or 'actions')
            self.assertEqual(options,{'evaluation_mode':mode})
        evaluator=self.harmonic(7,evaluation_mode='direct',
            evaluation_options={'evaluation_mode':'actions'})
        runner=AnalyticVPTRunner(evaluator,order=0,logger=False,dipole_expansion=[],
            evaluation_options={'evaluation_mode':None})
        self.assertEqual(runner.eval.evaluation_options['evaluation_mode'],'actions')
        runner=AnalyticVPTRunner(evaluator,order=0,logger=False,dipole_expansion=[],
            evaluation_mode='direct')
        self.assertEqual(runner.eval.evaluation_options['evaluation_mode'],'direct')

    def test_auto_routes_energy_and_operator_with_both_backends(self):
        from Psience.VPT2.Evaluators import AnalyticCorrectionCompiler as Compiler
        for compiled in (False,True):
            for modes in (6,7):
                runner=self.harmonic_runner(modes,compile=compiled)
                states=self.states(modes)
                expected=(runner.get_energy_corrections(states,order=0,evaluation_mode='direct'),
                          runner.get_transition_moment_corrections(states,order=0,evaluation_mode='direct'))
                with mock.patch.object(Compiler,'evaluate_action_expansion',wraps=Compiler.evaluate_action_expansion) as route:
                    actual=(runner.get_energy_corrections(states,order=0,evaluation_mode=None),
                            runner.get_transition_moment_corrections(states,order=0,evaluation_mode=None))
                self.assertEqual(route.call_count>0,modes>6)
                self.assertValues(actual,expected)

    def test_direct_keeps_compile_choice_and_none_inherits(self):
        from Psience.VPT2.Evaluators import AnalyticCorrectionCompiler as Compiler, _validate_evaluation_mode
        for compiled in (False,True):
            evaluator=self.harmonic(7,compile=compiled)
            store=evaluator.expression_store
            original=store.compile
            def validate(mode,**kwargs):
                self.assertNotIn('nmodes',kwargs)
                return _validate_evaluation_mode(mode,**kwargs)
            with mock.patch('Psience.VPT2.Evaluators._validate_evaluation_mode',side_effect=validate):
                expected=evaluator.get_energy_corrections(self.states(7),order=0,evaluation_mode=None)
            with (mock.patch.object(Compiler,'evaluate_action_expansion',side_effect=AssertionError('actions')),
                  mock.patch.object(store,'compile',wraps=original) as compile_call):
                actual=evaluator.get_energy_corrections(self.states(7),order=0,evaluation_mode='direct')
            self.assertEqual(compile_call.call_count>0,compiled)
            self.assertValues(actual,expected)
            self.assertEqual(evaluator.evaluation_options['evaluation_mode'],'actions')

    def test_full_run_auto_and_run_simple_forwarding(self):
        from Psience.VPT2.Evaluators import AnalyticCorrectionCompiler as Compiler
        for modes in (6,7):
            runner=self.harmonic_runner(modes)
            states=self.states(modes)
            expected=runner.run_VPT(states,evaluation_mode='direct',order=0,
                                   clear_caches=False,force_return_on_crash=False)
            with (mock.patch.object(AnalyticVPTRunner,'construct',return_value=(runner,states)) as construct,
                  mock.patch.object(Compiler,'evaluate_action_expansion',wraps=Compiler.evaluate_action_expansion) as route):
                actual=AnalyticVPTRunner.run_simple('fixture',states,evaluation_mode=None,
                    order=0,clear_caches=False,force_return_on_crash=False)
            self.assertIsNone(construct.call_args.kwargs['evaluation_mode'])
            self.assertEqual(route.call_count>0,modes>6)
            for name in ('energy_corrections','transition_moment_corrections'):
                self.assertValues(getattr(actual,name),getattr(expected,name))

    def test_direct_with_each_resonance_handling_method(self):
        from Psience.VPT2.Evaluators import AnalyticCorrectionCompiler as Compiler
        fixture=FilteredBlockRecurrenceTests()
        for branch in ('filtered','projected','conditional'):
            for compiled in (False,True):
                runner=fixture.runner(compile=compiled,degeneracy_handling=branch)
                space=runner.prep_states(fixture.states,degeneracy_specs=fixture.groups)
                expected=fixture.values(runner)
                with mock.patch.object(Compiler,'evaluate_action_expansion',side_effect=AssertionError('actions')):
                    actual=(runner.get_energy_corrections(space,order=2,evaluation_mode='direct'),
                            runner.get_transition_moment_corrections(space,order=2,evaluation_mode='direct'),
                            runner.get_reexpressed_hamiltonian(space,order=2,evaluation_mode='direct'))
                self.assertValues(actual,expected)
                self.assertEqual(runner.eval.degeneracy_handling,branch)

    def test_auto_does_not_reroute_unsupported_resonance_methods(self):
        states=self.states(7)
        groups={'groups':[[states[1].tolist(),states[2].tolist()]],'group_filter':'unfiltered'}
        for branch in ('projected','conditional'):
            runner=self.harmonic_runner(7,degeneracy_handling=branch)
            self.assertEqual(runner.eval.evaluation_options['evaluation_mode'],'actions')
            space=runner.prep_states(states,degeneracy_specs=groups)
            for call in (runner.get_energy_corrections,runner.get_transition_moment_corrections,
                         runner.get_reexpressed_hamiltonian):
                with self.assertRaisesRegex(ValueError,'native filtered'):
                    call(space,order=0)
                self.assertEqual(runner.eval.degeneracy_handling,branch)

    def test_action_export_and_frequency_helpers_consume_controller_mode(self):
        from Psience.VPT2.Evaluators import AnalyticCorrectionCompiler as Compiler
        for mode in ('direct','actions'):
            for compiled in (False,True):
                evaluator=self.harmonic(7,compile=compiled,evaluation_mode=mode)
                with mock.patch.object(Compiler,'evaluate_action_expansion',side_effect=AssertionError('projected twice')):
                    tensors,_=evaluator.get_action_expansion(order=0)
                self.assertAlmostEqual(tensors[0],0.,places=14)
                np.testing.assert_allclose(tensors[1],evaluator.freqs,rtol=0,atol=1e-14)
                if compiled:
                    initial=np.zeros(7,dtype=int);target=initial.copy();target[0]=1
                    values=evaluator.get_frequency_corrections(initial,target,order=0)
                    np.testing.assert_allclose(values,[evaluator.freqs[0]],rtol=0,atol=1e-14)


class SharedActionPolynomialTests(unittest.TestCase):
    flat=SymbolicBlockRecurrenceTests.flat
    assertValues=SymbolicBlockRecurrenceTests.assertValues

    @staticmethod
    def model(compile=True):
        evaluator=AnyOrderActionExpansionTests.model([
            (1,1,[((0,),.001)]),(2,2,[((0,0),.0007)])],compile=compile)
        evaluator.degeneracy_handling='filtered'
        evaluator.compilation_options['free_index_reduction']=False
        return evaluator

    @staticmethod
    def binding():
        return [[np.array([1]),np.array([2])]]

    def test_sparse_subset_counts_match_exhaustive_union(self):
        from Psience.VPT2.Evaluators import _AnchoredModeSubset
        for n in (3,6):
            for supports in ((),((),),((0,),),((0,1),(1,2)),((0,),(0,1),(2,))):
                selector=_AnchoredModeSubset((),supports)
                for rank in range(n+1):
                    actual=list(selector.iter_subsets(n,0,rank))
                    expected={s for s in itertools.combinations(range(n),rank)
                              if any(set(t)<=set(s) for t in supports)}
                    self.assertEqual(len(actual),len(set(actual)))
                    self.assertEqual(selector.count(n,0,rank),len(expected))
                    self.assertEqual({tuple(sorted(s)) for s in actual},expected)

    def test_floating_retained_patterns_prune_before_child_expansion(self):
        primitive=A.HamiltonianExpansionTerm([['x']],order=1,identities=[0],logger=False)
        leaf=primitive.get_poly_terms((1,)).poly_obj
        poison=A.PTTensorCoeffProductDAG._from_node('must_not_expand',(leaf,),ndim=1)
        root=poison.with_change_domain((3,),True)
        stats={}
        selected,_=root.select_change_domains([(np.array([0,0]),np.array([[0,1]]))],
            ((((1,0),(0,1)),),),0,2,statistics=stats)
        self.assertEqual(selected,0)
        self.assertEqual(stats['change_domains_pattern_pruned'],1)

    def test_uncompiled_and_compiled_blocks_through_sixth_order(self):
        states=np.array([[0],[1],[2],[3]])
        for compiled in (False,True):
            evaluator=self.model(compiled)
            for order in (2,4):
                options=dict(order=order,degenerate_blocks=self.binding())
                expected=evaluator.get_energy_corrections(states,evaluation_mode='direct',**options)
                actual=evaluator.get_energy_corrections(states,evaluation_mode='actions',**options)
                self.assertValues(actual,expected)
            # A pure quadratic perturbation reaches sixth order with three
            # vertices and supplies a cheap independent higher-order control.
            evaluator=AnyOrderActionExpansionTests.model([(2,2,[((0,0),.0007)])],compile=compiled)
            evaluator.degeneracy_handling='filtered'
            evaluator.compilation_options['free_index_reduction']=False
            options=dict(order=6,degenerate_blocks=[[[0],[2]]])
            expected=evaluator.get_energy_corrections(states,evaluation_mode='direct',**options)
            actual=evaluator.get_energy_corrections(states,evaluation_mode='actions',**options)
            self.assertValues(actual,expected)

    def test_cubic_quartic_fourth_order_matches_independent_matrix_blocks(self):
        evaluator=AnyOrderActionExpansionTests.model([
            (1,3,[((0,0,0),.0002)]),(2,4,[((0,0,0,0),.00001)])])
        evaluator.compilation_options['free_index_reduction']=False
        states=np.array([[0],[1],[2],[3]])
        options=dict(order=4,degenerate_blocks=self.binding())
        evaluator.degeneracy_handling='projected'
        expected=evaluator.get_energy_corrections(states,evaluation_mode='direct',**options)
        evaluator.degeneracy_handling='filtered'
        actual=evaluator.get_energy_corrections(states,evaluation_mode='actions',**options)
        self.assertValues(actual,expected)

    def test_symbolic_residual_coefficient_derivative_rebinds_parameters(self):
        evaluator=self.model()
        kernel=evaluator.solver.action_expansion_terms(4,resonance_correction=True)[4,()]
        derivative_terms={}
        for key,poly in A.PTTensorCoeffProductDAGEvaluationPlan(kernel.poly_obj).iter_terms():
            count=sum(c[:2]==(1,0) for c in key)
            if count:
                part=poly.scale(count)
                derivative_terms[key]=derivative_terms.get(key,0)+part
        derivative=kernel.mutate(poly_obj=A.PTTensorCoeffProductSum(derivative_terms,canonicalize=False))
        requests=[(np.array([1]),np.array([[0]]))]
        bindings={'projectors':((((1,),(2,)),),),'scalar_count':0,'scalar_order':3}
        def evaluate(poly,scale):
            coefficients=evaluator._prep_expansions(None)
            coefficients=[[c.copy() if isinstance(c,np.ndarray) else c for c in row] for row in coefficients]
            coefficients[1][0]*=scale
            return np.asarray(A.PerturbationTheoryExpressionEvaluator(None,poly,(),logger=False).evaluate(
                requests,coefficients,evaluator.freqs,projection_bindings=bindings,evaluation_mode='direct'))
        h=1e-4
        finite=(evaluate(kernel,1+h)-evaluate(kernel,1-h))/(2*h)
        exact=evaluate(derivative,1.)
        self.assertGreater(float(np.max(abs(exact))),1e-12)
        np.testing.assert_allclose(exact,finite,atol=1e-12,rtol=1e-6)

    def test_split_is_symbolic_and_shared_at_arbitrary_order(self):
        evaluator=self.model();solver=evaluator.solver
        solver.filtered_block_recurrence=True
        with (mock.patch.object(A.PTTensorCoeffProductDAG,'to_eager',side_effect=AssertionError('eager')),
              mock.patch.object(A.PolyPath,'evaluate_polynomial',side_effect=AssertionError('sampling')),
              mock.patch.object(A.ConditionalTransformationStack,'extend',side_effect=AssertionError('Conditional'))):
            full=solver.energy_correction(4).get_poly_terms(())
            common,residual=full.split_change_domains()
            again=full.split_change_domains()
            self.assertIs(common.poly_obj,again[0].poly_obj)
            self.assertIs(residual.poly_obj,again[1].poly_obj)
            self.assertFalse(common.poly_obj.has_change_domains)
            self.assertTrue(residual.poly_obj.has_change_domains)
            coefficient=residual.project_coefficients((1,),shift=0.,preserve_domains=True)
            self.assertTrue(coefficient.poly_obj.has_change_domains)
        self.assertTrue(list(coefficient.change_equations()))

    def test_public_energy_and_operator_coefficients_reuse_polynomial_objects(self):
        evaluator=self.model();solver=evaluator.solver
        for correction in ('energy','hamiltonian'):
            for resonance in (False,True):
                first=solver.action_expansion_terms(4,correction,resonance_correction=resonance)
                second=solver.action_expansion_terms(4,correction,resonance_correction=resonance)
                self.assertEqual(set(first),set(second));self.assertTrue(first)
                for key in first:self.assertIs(first[key].poly_obj,second[key].poly_obj)
                self.assertTrue(any(k[0]==4 for k in first))
                self.assertEqual(any(p.poly_obj.has_change_domains for p in first.values()),resonance)
        for resonance in (False,True):
            first=solver.operator_action_expansion_terms(2,(1,),resonance_correction=resonance)
            second=solver.operator_action_expansion_terms(2,(1,),resonance_correction=resonance)
            self.assertTrue(first);self.assertEqual(set(first),set(second))
            for key in first:self.assertIs(first[key].poly_obj,second[key].poly_obj)

    def test_coefficients_reconstruct_full_domain_polynomial(self):
        evaluator=self.model();evaluator.solver.filtered_block_recurrence=True
        polynomial=evaluator.solver.energy_correction(4).get_poly_terms(())
        common,residual=polynomial.split_change_domains()
        states=np.array([[0],[1],[2],[3]])
        requests=[(s,np.array([[0]])) for s in states]
        coefficients=evaluator._prep_expansions(None)
        bindings={'projectors':(tuple(tuple(tuple(s) for s in g) for g in self.binding()),),
                  'scalar_order':len(coefficients),'scalar_count':0}
        def evaluate(poly):
            return np.asarray(A.PerturbationTheoryExpressionEvaluator(None,poly,(),logger=False).evaluate(
                requests,coefficients,evaluator.freqs,evaluation_mode='direct',projection_bindings=bindings))
        np.testing.assert_allclose(evaluate(polynomial),evaluate(common)+evaluate(residual),atol=1e-13,rtol=1e-11)
        # Q=1-P is an identity on the physical oscillator space. At its lower
        # boundary individual coefficients of differently domain-partitioned
        # expressions need not coincide; their complete polynomial must.
        from Psience.VPT2.Evaluators import _polynomial_degree
        reconstructed=np.zeros((len(states),1))
        degree=_polynomial_degree(polynomial.poly_obj)//2
        for power in range(degree+1):
            powers=() if power==0 else (power,)
            base=common.project_coefficients(powers,shift=0.)
            delta=residual.project_coefficients(powers,shift=0.,preserve_domains=True)
            reconstructed+=(evaluate(base)+evaluate(delta))*states[:,0,None]**power
        np.testing.assert_allclose(evaluate(polynomial),reconstructed,atol=1e-13,rtol=1e-11)

    def test_rebinding_keeps_symbolic_split_and_reuses_compiled_kernels(self):
        evaluator=self.model();states=np.array([[0],[1],[2],[3]])
        for index,groups in enumerate((self.binding(),[[np.array([0]),np.array([1])]],self.binding())):
            if index:
                evaluator.expansions[1][0]*=1.1;evaluator.freqs*=1.01
            expected=evaluator.get_energy_corrections(states,order=4,degenerate_blocks=groups,evaluation_mode='direct')
            actual=evaluator.get_energy_corrections(states,order=4,degenerate_blocks=groups,evaluation_mode='actions')
            self.assertValues(actual,expected)
            full=evaluator.solver.energy_correction(4).get_poly_terms(())
            pair=full.split_change_domains()
            if index:self.assertIs(pair[0].poly_obj,saved[0].poly_obj);self.assertIs(pair[1].poly_obj,saved[1].poly_obj)
            saved=pair
        before=evaluator.compilation_statistics()['compilations']
        evaluator.expansions[1][0]*=.9;evaluator.freqs*=.99
        evaluator.get_energy_corrections(states,order=4,degenerate_blocks=self.binding(),evaluation_mode='actions')
        self.assertEqual(evaluator.compilation_statistics()['compilations'],before)

    def test_polynomial_definition_reuses_disk_kernel_after_lazy_analyses(self):
        import pickle
        from Psience.VPT2.Evaluators import AnalyticExpressionStore,_OccupationCoefficientProjection,_fingerprint
        evaluator=self.model();evaluator.solver.filtered_block_recurrence=True
        poly=evaluator.solver.energy_correction(2).get_poly_terms(()).project_coefficients(
            (),shift=0.,preserve_domains=True)
        wrapper=A.PerturbationTheoryExpressionEvaluator(None,poly,(),logger=False)
        options=dict(projection=_OccupationCoefficientProjection((),0.,(),True),
                     free_index_reduction=False,mode_dimension=1)
        before=_fingerprint(poly)
        with tempfile.TemporaryDirectory() as folder:
            store=AnalyticExpressionStore(folder)
            first=store.compile(wrapper,**options)
            hash(poly.poly_obj);poly.poly_obj.operator_keys;poly.poly_obj.has_change_domains
            # Projection/compilation materialize one-dimensional polynomial axes
            # and fill hash, index and operator caches. These are not equations.
            self.assertEqual(_fingerprint(poly),before)
            restored=pickle.loads(pickle.dumps(poly))
            self.assertEqual(_fingerprint(restored),before)
            warm=AnalyticExpressionStore(folder)
            second=warm.compile(A.PerturbationTheoryExpressionEvaluator(None,restored,(),logger=False),**options)
            self.assertEqual(first.manifest['signature'],second.manifest['signature'])
            self.assertEqual(warm.statistics()['compilations'],0)
            self.assertEqual(warm.statistics()['cache_hits'],1)

    def test_second_order_support_is_previous_retained_neighbor_schedule(self):
        from Psience.VPT2.Evaluators import AnalyticCorrectionCompiler as Compiler
        evaluator=SymbolicActionExpansionTests.model(ndim=3)
        evaluator.solver.filtered_block_recurrence=True
        term=evaluator.solver.energy_correction(2)
        wrapper=A.PerturbationTheoryExpressionEvaluator(term,term.get_poly_terms(()),(),logger=False)
        groups=(((0,0,0),(1,0,0),(0,1,1)),((2,0,0),(0,0,1)))
        for state in itertools.product(range(3),repeat=3):
            selector=Compiler._resonance_subsets(wrapper,np.array(state),np.arange(3),groups)
            supports=set()
            for group in groups:
                if state not in group:continue
                for other in group:
                    change=np.asarray(other)-state
                    if np.sum(abs(change)) in (1,3):supports.add(tuple(np.flatnonzero(change)))
            for rank in range(4):
                expected={indices for indices in itertools.combinations(range(3),rank)
                          if any(set(s)<=set(indices) for s in supports)}
                self.assertEqual(selector.count(3,0,rank),len(expected))


class WignerEnergyRuleTests(unittest.TestCase):
    """energy_rule='wigner' rebuilds E[2n] from Y[0..n]; values must equal the recursion."""

    @staticmethod
    def expansions(nmodes, order, max_rank, seed=3):
        rng = np.random.default_rng(seed)
        w = np.array([.041, .0263, .0177][:nmodes])
        def tensor(rank, scale):
            t = np.zeros((nmodes,) * rank)
            for idx in itertools.combinations_with_replacement(range(nmodes), rank):
                value = rng.normal() * scale
                for p in set(itertools.permutations(idx)): t[p] = value
            return t
        exps = [[np.diag(w) / 2, np.diag(w) / 2], [tensor(3, 3e-4), 0]]
        for o in range(2, order + 1):
            exps.append([tensor(o + 2, 1e-4 / 3 ** (o - 2)) if o + 2 <= max_rank else 0, 0, 0, 0, 0])
        return w, exps

    @staticmethod
    def rayleigh_schrodinger(w, exps, order, state, basis=120):
        # independent single-mode reference: dense RS energies through `order`
        a = np.diag(np.sqrt(np.arange(1, basis)), 1); x = (a + a.T) / np.sqrt(2)
        H = [None] + [None if np.ndim(exps[o][0]) == 0 else
                      exps[o][0].reshape(-1)[0] * np.linalg.matrix_power(x, o + 2)
                      for o in range(1, order + 1)]
        e0 = w[0] * (np.arange(basis) + .5)
        psi = [np.eye(basis)[state]]; E = [e0[state]]
        den = e0[state] - e0; den[state] = np.inf
        for k in range(1, order + 1):
            E.append(sum(psi[0] @ H[p] @ psi[k - p] for p in range(1, k + 1) if H[p] is not None))
            src = (sum(H[p] @ psi[k - p] for p in range(1, k + 1) if H[p] is not None)
                   - sum(E[p] * psi[k - p] for p in range(1, k + 1)))
            v = src / den; v[state] = 0; psi.append(v)
        return E

    def runner(self, nmodes, order, max_rank, rule, compile=False, folder=None, intermediate=None, **opts):
        from Psience.VPT2 import AnalyticVPTRunner
        w, exps = self.expansions(nmodes, order, max_rank)
        return w, exps, AnalyticVPTRunner(exps, order=order, freqs=w, internals=False, logger=False,
                                          compile=compile, expressions_folder=folder, energy_rule=rule,
                                          intermediate_normalization=intermediate, **opts)

    def test_fourth_order_matches_recursion_for_both_normalizations(self):
        states = [[0, 0], [1, 0], [0, 1]]
        for intermediate in (None, True):
            values = []
            for rule in ('recursive', 'wigner'):
                _, _, runner = self.runner(2, 4, 6, rule, intermediate=intermediate)
                values.append(np.asarray(runner.eval.get_energy_corrections(states, order=4)))
            np.testing.assert_allclose(values[0], values[1], rtol=1e-11, atol=1e-16)

    def test_zero_target_contraction_is_the_native_zero_channel(self):
        states = [[0, 0], [1, 0]]
        values = []
        for flag in (False, True):
            with mock.patch.object(Analytic.EnergyCorrection, 'zero_target_contractions', flag):
                Analytic.AnalyticPerturbationTheorySolver.clear_caches()
                _, _, runner = self.runner(2, 4, 6, 'recursive')
                values.append(np.asarray(runner.eval.get_energy_corrections(states, order=4)))
        np.testing.assert_allclose(values[0], values[1], rtol=1e-12, atol=1e-18)

    def test_compiled_sixth_order_uses_only_third_order_wavefunctions(self):
        from Psience.VPT2.Evaluators import AnalyticCorrectionCompiler
        with tempfile.TemporaryDirectory() as folder:
            w, exps, runner = self.runner(1, 6, 6, 'wigner', compile=True, folder=folder)
            solver = runner.eval.solver
            compiled = AnalyticCorrectionCompiler(runner.eval).precompile(order=6, orders=[6])
            built = {key[2] for key in solver._op_maps
                     if isinstance(key, tuple) and len(key) > 2 and key[1] in ('proj_wfn', 'wfn')}
            self.assertEqual(max(built), 3)
            coeffs = runner.eval._prep_expansions(None)
            for state in (0, 1):
                value = compiled[6, ()].evaluate([[np.array([state]), np.arange(1)[None]]], [coeffs], w)
                reference = self.rayleigh_schrodinger(w, exps, 6, state)[6]
                np.testing.assert_allclose(np.ravel(value[0])[0], reference, rtol=1e-10)

    def test_unsupported_rearrangements_are_rejected(self):
        with self.assertRaises(ValueError):
            Analytic.AnalyticPerturbationTheorySolver.from_order(4, internals=False, logger=False,
                energy_rule='wigner', allowed_energy_changes=[(1,)])
        with self.assertRaises(ValueError):
            Analytic.AnalyticPerturbationTheorySolver.from_order(4, internals=False, energy_rule='bloch')
        # only the scalar filtered recurrence removes resonant denominators term by term
        _, _, runner = self.runner(2, 4, 4, 'wigner', degeneracy_handling='filtered', block_recurrence=False)
        with self.assertRaises(ValueError):
            runner.eval.get_energy_corrections([[1, 0]], order=4, degenerate_states=[[[1, 0], [0, 2]]])


if __name__ == '__main__':
    unittest.main()
