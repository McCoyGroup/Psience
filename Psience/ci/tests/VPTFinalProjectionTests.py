"""Final discovery endpoints can be projected without enlarging the model space."""
import inspect
from pathlib import Path
from unittest import mock
import unittest

import numpy as np

from McUtils.Numputils import SparseArray
from McUtils.Scaffolding import NullCheckpointer, NullLogger
from Psience.BasisReps import BasisStateSpace, HarmonicOscillatorProductBasis
from Psience.VPT2 import PerturbationTheorySolver, VPTRunner, VPTSolverOptions

DegeneracySpec = inspect.getmodule(PerturbationTheorySolver).DegeneracySpec


class VPTFinalProjectionTests(unittest.TestCase):
    @staticmethod
    def model(enabled=False, iterations=1, storage='dense', memory=False,
              sparse_low=False, block=True):
        # T discovers A. Only when A has its own correction row does A discover
        # its near-degenerate partner Q. T's direct, weak Q coupling must survive.
        basis = HarmonicOscillatorProductBasis(2)
        space = BasisStateSpace(basis, [[0, 0], [1, 0], [2, 0], [3, 0]])
        targets = space.take_subspace([1])
        e0 = np.array([0., .0100, .0108, .01079999])
        h1 = np.zeros((4, 4))
        h1[1, 2] = h1[2, 1] = .0004
        h1[2, 3] = h1[3, 2] = .0002
        h1[1, 3] = h1[3, 1] = .000001
        spec = DegeneracySpec.from_spec(dict(wfc_threshold=.3, iterations=iterations,
            test_modes=[0], group_filter='unfiltered', uncoupled_states=[]))
        solver = PerturbationTheorySolver(
            [basis.representation('x', 'x'), basis.representation('x'), 0], targets,
            order=2, flat_total_space=space, degeneracy_handlers=[spec],
            handle_strong_couplings=True, correction_storage=storage,
            memory_constrained=memory, sparse_low_order_corrections=sparse_low,
            use_block_recurrence=block, project_new_state_resonances=enabled,
            logger=NullLogger(), checkpointer=NullCheckpointer(), results=NullCheckpointer(),
            zero_element_warning=False,
        )
        solver._reps = solver.PastIndexableTuple([
            SparseArray.from_diag(e0), SparseArray.from_data(h1), 0])
        solver._zo_engs = e0
        solver._total_dim = len(space)
        solver._deg_states = [targets]
        extensions = []

        def extend(spec, groups, states):
            # The complete finite matrix basis is already registered. Exercise
            # native discovery and grouping; no oscillator selection-rule growth.
            extensions.append(groups)
            solver.states = states.union(groups.to_single())
            return solver.states, solver._reps, space, len(space)

        solver._extend_strong_coupling_spaces = extend
        return solver, extensions

    def test_final_projection_removes_pole_without_adding_the_partner(self):
        for storage, memory, sparse_low, block in [
            ('dense', False, False, True),
            ('dense', True, False, True),
            ('sparse', True, False, True),
            ('compact', True, False, True),
            ('compact', True, True, True),
            ('dense', False, False, False),
        ]:
            with self.subTest(storage=storage, memory=memory, sparse_low=sparse_low, block=block):
                opts = dict(storage=storage, memory=memory, sparse_low=sparse_low, block=block)
                off, _ = self.model(False, **opts)
                on, extensions = self.model(True, **opts)
                original, projected = off.apply_VPT(), on.apply_VPT()
                np.testing.assert_array_equal(projected.states.excitations, [[1, 0], [2, 0]])
                np.testing.assert_array_equal(projected.states.indices, original.states.indices)
                np.testing.assert_array_equal(on.flat_total_space.indices, off.flat_total_space.indices)
                self.assertEqual(len(extensions), 1)
                self.assertEqual([len(g) for g in projected.degenerate_states], [2])
                self.assertEqual(np.asarray(projected.degenerate_hamiltonians[0]).shape[-2:], (2, 2))
                self.assertGreater(abs(original.energy_corrs[1, 2]), 1.)
                self.assertLess(abs(projected.energy_corrs[1, 2]), 1e-12)
                np.testing.assert_allclose(projected.energy_corrs[0], original.energy_corrs[0], atol=1e-14)
                c1 = projected.wfn_corrections[1].asarray()
                self.assertEqual(c1[1, 3], 0.)
                self.assertGreater(abs(c1[0, 3]), .001)
                self.assertLess(np.max(abs(np.asarray(projected.degenerate_hamiltonians[0]))), .1)

    def test_configured_discovery_iterations_still_add_the_partner(self):
        solver, extensions = self.model(True, iterations=2)
        result = solver.apply_VPT()
        self.assertEqual(len(extensions), 2)
        np.testing.assert_array_equal(result.states.excitations, [[1, 0], [2, 0], [3, 0]])
        self.assertEqual(np.asarray(result.degenerate_hamiltonians[0]).shape[-2:], (3, 3))

    def test_only_added_sources_and_endpoints_outside_all_retained_states_qualify(self):
        solver, _ = self.model(True)
        full = solver.flat_total_space
        retained = full.take_subspace([1, 2])
        sc = {int(full.indices[1]): [None, full.take_subspace([3])],
              int(full.indices[2]): [None, full.take_subspace([1, 3])]}  # includes another retained root
        module = inspect.getmodule(PerturbationTheorySolver)
        corrs = object.__new__(module.PerturbationTheoryCorrections)
        exclusions = solver._get_final_state_projections(sc, corrs, retained)
        self.assertEqual(set(exclusions), {int(full.indices[2])})
        np.testing.assert_array_equal(exclusions[int(full.indices[2])], [3])

    def test_disabled_default_keeps_the_existing_result(self):
        self.assertFalse(inspect.signature(VPTRunner.run_simple).parameters[
            'project_new_state_resonances'].default)
        solver, _ = self.model()
        self.assertFalse(solver.project_new_state_resonances)
        self.assertGreater(abs(solver.apply_VPT().energy_corrs[1, 2]), 1.)
        self.assertTrue(VPTSolverOptions(project_new_state_resonances=True).opts[
            'project_new_state_resonances'])

    def test_run_simple_passes_the_flag_to_construct(self):
        # Stop at construction to check the public entry point directly.
        class Constructed(Exception):
            pass
        with mock.patch.object(VPTRunner, 'construct', side_effect=Constructed) as construct:
            with self.assertRaises(Constructed):
                VPTRunner.run_simple('unused.fchk', 1, project_new_state_resonances=True)
        self.assertIs(construct.call_args.kwargs['project_new_state_resonances'], True)

    def test_invalid_flag_is_rejected(self):
        with self.assertRaisesRegex(TypeError, 'project_new_state_resonances must be boolean'):
            PerturbationTheorySolver.__init__(object.__new__(PerturbationTheorySolver),
                [None], None, project_new_state_resonances='yes')


if __name__ == '__main__':
    unittest.main()
