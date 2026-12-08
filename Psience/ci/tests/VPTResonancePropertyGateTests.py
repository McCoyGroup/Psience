"""Switch coverage and preservation of user filter/postprocessor contracts."""
import itertools,inspect,unittest
from unittest import mock
import numpy as np
from Psience.VPT2 import VPTRunner,VPTStateSpace,PerturbationTheorySolver
from Psience.BasisReps import BasisStateSpace,HarmonicOscillatorProductBasis,PropertyCorrectionFilter

class VPTResonancePropertyGateTests(unittest.TestCase):
    @staticmethod
    def model(flag=None,**opts):
        f=np.array([.005,.0101,.027]);v3=np.zeros((3,)*3);v4=np.zeros((3,)*4)
        for inds in set(itertools.permutations((0,0,1))):v3[inds]=.0002
        v4[0,0,0,0]=.00001
        d=np.zeros((3,3));d[0,0]=.2
        if flag is not None:opts['complete_resonance_property_spaces']=flag
        return VPTRunner.construct([['H']*3,np.zeros((3,3))],2,order=2,
            modes={'freqs':f,'matrix':np.zeros((9,3))},potential_terms=[np.diag(f),v3,v4],
            kinetic_terms=[np.diag(f),0,0],dipole_terms=[[0.,d[:,a],np.zeros((3,3)),np.zeros((3,)*3)] for a in range(3)],
            include_coriolis_coupling=False,include_pseudopotential=False,
            logger=False,zero_element_warning=False,degeneracy_specs={'wfc_threshold':.05},**opts)[0]

    def test_omitted_is_identical_to_enabled(self):
        runner=self.model()
        self.assertTrue(runner.get_solver().complete_resonance_property_spaces)
        a=runner.get_wavefunctions();b=self.model(True).get_wavefunctions()
        np.testing.assert_array_equal(a.energies,b.energies)
        for x,y in zip(a.deperturbed_transition_moment_corrections,b.deperturbed_transition_moment_corrections):
            np.testing.assert_array_equal(x,y)

    def test_new_filter_defaults_and_frequency_opt_out(self):
        basis=HarmonicOscillatorProductBasis(2)
        states=BasisStateSpace(basis,[[0,0],[2,0],[0,1]])
        self.assertTrue(PropertyCorrectionFilter.from_property(states).complete_resonance_property_spaces)
        self.assertTrue(VPTStateSpace(states).filter_generator('intensities').complete_resonance_property_spaces)
        self.assertIs(inspect.signature(PerturbationTheorySolver).parameters['complete_resonance_property_spaces'].default,True)
        from Psience.BasisReps import BasisStateSpaceFilter
        with mock.patch.object(BasisStateSpaceFilter,'from_property_rules',return_value=None) as planner:
            VPTStateSpace.get_state_space_filter(states,target='frequencies',complete_resonance_property_spaces=False)
            self.assertIs(planner.call_args.kwargs['complete_resonance_property_spaces'],False)

    def test_new_filter_support_is_actually_gated_at_second_order(self):
        a=self.model(False).get_wavefunctions();b=self.model(True).get_wavefunctions()
        np.testing.assert_allclose(a.energies,b.energies,rtol=0,atol=1e-12)
        from Psience.VPT2 import VPTAnalyzer
        self.assertGreater(np.max(abs(VPTAnalyzer(a).spectrum.intensities-VPTAnalyzer(b).spectrum.intensities)),1e-6)

    def test_older_saved_objects_keep_the_previous_filtering(self):
        solver=object.__new__(PerturbationTheorySolver)
        self.assertFalse(solver.complete_resonance_property_spaces)
        basis=HarmonicOscillatorProductBasis(2)
        states=BasisStateSpace(basis,[[0,0],[1,0]])
        screen=PropertyCorrectionFilter.from_property(states)
        del screen.complete_resonance_property_spaces
        del screen.degenerate_spaces
        self.assertTrue(screen.uses)

    def test_per_solve_flag_override_matches_constructed_flag(self):
        for constructed in [False,True]:
            enabled=not constructed
            runner=self.model(constructed)
            actual=runner.get_wavefunctions(complete_resonance_property_spaces=enabled)
            expected=self.model(enabled).get_wavefunctions()
            np.testing.assert_array_equal(actual.energies,expected.energies)
            for a,b in zip(actual.deperturbed_transition_moment_corrections,
                           expected.deperturbed_transition_moment_corrections):
                np.testing.assert_array_equal(a,b)
            # Toggle back after a completed solve on the same Hamiltonian.
            restored=runner.get_wavefunctions(complete_resonance_property_spaces=constructed)
            original=self.model(constructed).get_wavefunctions()
            np.testing.assert_array_equal(restored.energies,original.energies)
            for a,b in zip(restored.deperturbed_transition_moment_corrections,
                           original.deperturbed_transition_moment_corrections):
                np.testing.assert_array_equal(a,b)

    def test_solver_group_override_is_used_by_the_owned_screen(self):
        basis=HarmonicOscillatorProductBasis(3)
        groups=[BasisStateSpace(basis,[[2,0,0],[0,1,0]])]
        solver=self.model(True,degenerate_states=groups).get_solver()
        self.assertEqual(solver.strong_coupling_correction_filter.degenerate_spaces,groups)
        self.assertTrue(solver.strong_coupling_correction_filter.complete_resonance_property_spaces)

    def test_flag_rejects_strings(self):
        with self.assertRaisesRegex(TypeError,'must be boolean'):self.model('off').get_wavefunctions()

    def test_native_postprocessor_labels_match_rebuilt_references(self):
        seen=[]
        def callback(refs,spaces,groups):
            seen.append(len(refs))
            for space in spaces:
                if space is not None:
                    self.assertTrue(set(map(tuple,refs.excitations)).issubset(set(map(tuple,space.representative_space.excitations))))
            return spaces
        r=self.model(True,extended_state_space_postprocessor=callback)
        r.get_wavefunctions()
        self.assertTrue(seen)
        self.assertTrue(all(n>=10 for n in seen))

    def test_custom_correction_filter_is_not_replaced(self):
        def custom(source,endpoints,order):return endpoints
        seen=[]
        owner=inspect.getmodule(PerturbationTheorySolver)
        original=PerturbationTheorySolver._extend_strong_coupling_spaces
        def check(solver,*args):
            result=original(solver,*args);seen.append(solver.strong_coupling_correction_filter)
            return result
        with mock.patch.object(PerturbationTheorySolver,'_extend_strong_coupling_spaces',check):
            self.model(True,strong_coupling_correction_filter=custom).get_wavefunctions()
        self.assertTrue(seen);self.assertTrue(all(f is custom for f in seen))

    def test_custom_correction_filter_subclass_keeps_its_identity(self):
        class CustomFilter(PropertyCorrectionFilter):
            pass
        runner=self.model(True)
        base=runner.pt_opts.opts['strong_coupling_correction_filter']
        custom=CustomFilter(base.initial_space,base.target_space,base.perturbation_rules,
            base.property_rules,order=base.order,complete_resonance_property_spaces=True)
        runner.pt_opts.opts['strong_coupling_correction_filter']=custom
        original=PerturbationTheorySolver._extend_strong_coupling_spaces
        seen=[]
        def check(solver,*args):
            result=original(solver,*args)
            seen.append(solver.strong_coupling_correction_filter)
            return result
        with mock.patch.object(PerturbationTheorySolver,'_extend_strong_coupling_spaces',check):
            runner.get_wavefunctions()
        self.assertTrue(seen)
        self.assertTrue(all(screen is custom for screen in seen))

    def test_explicit_group_override_and_factory_reuse(self):
        basis=HarmonicOscillatorProductBasis(2)
        states=BasisStateSpace(basis,[[0,0],[3,0],[1,1]])
        space=VPTStateSpace(states)
        factory=space.filter_generator('intensities',order=3,complete_resonance_property_spaces=True)
        original=dict(factory.__dict__)
        group=states.take_subspace([1,2])
        with mock.patch.object(VPTStateSpace,'get_state_space_filter',return_value=None) as planner:
            factory(states,degenerate_spaces=[group])
            self.assertEqual(planner.call_args.kwargs['degenerate_spaces'],[group])
            factory(states,degenerate_spaces=[])
            self.assertEqual(planner.call_args.kwargs['degenerate_spaces'],[])
        self.assertEqual(factory.__dict__,original)

if __name__=='__main__':unittest.main()
