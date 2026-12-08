"""New resonance partners extend property support for existing initial states."""
import itertools
import tempfile
import unittest
import numpy as np
from Psience.VPT2 import VPTRunner, VPTAnalyzer

class StrongCouplingPropertyExtensionTests(unittest.TestCase):
    def test_auto_extension_matches_fresh_resolved_group_transition_moments(self):
        frequencies=np.array([.005,.0101,.027])
        cubic=np.zeros((3,)*3);quartic=np.zeros((3,)*4)
        for indices in set(itertools.permutations((0,0,1))):cubic[indices]=.0002
        quartic[0,0,0,0]=.00001
        dipole=np.zeros((3,3));dipole[0,0]=.2
        # Cartesian geometry is unused because every normal-coordinate term is supplied.
        system=[['H']*3,np.zeros((3,3))]
        options=dict(complete_resonance_property_spaces=True,order=2,modes={'freqs':frequencies,'matrix':np.zeros((9,3))},
            potential_terms=[np.diag(frequencies),cubic,quartic],
            kinetic_terms=[np.diag(frequencies),0,0],
            dipole_terms=[[0.,dipole[:,axis],np.zeros((3,3)),np.zeros((3,3,3))] for axis in range(3)],
            include_coriolis_coupling=False,include_pseudopotential=False,
            logger=False,zero_element_warning=False)
        for storage in ['memory','external']:
            with self.subTest(storage=storage),tempfile.TemporaryDirectory() as scratch:
                opts=dict(options,state_space_storage=storage,state_space_scratch=scratch)
                auto,_=VPTRunner.construct(system,2,degeneracy_specs={'wfc_threshold':.05},**opts)
                discovered=auto.get_wavefunctions()
                states=discovered.corrs.states.excitations
                groups=[group.excitations for group in discovered.corrs.degenerate_states if len(group)>1]
                self.assertGreater(len(states),10)
                self.assertTrue(np.any(np.sum(states,axis=1)==3))
                self.assertTrue(groups)
                explicit,_=VPTRunner.construct(system,states,
                    degeneracy_specs={'groups':groups,'group_filter':'unfiltered'},**opts)
                reference=explicit.get_wavefunctions()
                actual_spectrum=VPTAnalyzer(discovered).spectrum
                expected_spectrum=VPTAnalyzer(reference).spectrum
                np.testing.assert_allclose(actual_spectrum.frequencies,expected_spectrum.frequencies,rtol=0,atol=1e-9)
                np.testing.assert_allclose(actual_spectrum.intensities,expected_spectrum.intensities,rtol=1e-10,atol=1e-10)
                # In particular, retain the ground C2 branch that reaches a new
                # three-quanta final state through the linear dipole.
                for actual,expected in zip(discovered.deperturbed_transition_moment_corrections,
                                           reference.deperturbed_transition_moment_corrections):
                    for a,e in zip(actual,expected):
                        np.testing.assert_allclose(a,e,rtol=1e-10,atol=1e-12)

if __name__=='__main__':unittest.main()
