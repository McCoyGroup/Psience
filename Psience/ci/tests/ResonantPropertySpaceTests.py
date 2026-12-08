"""Property planning retains the full requested effective resonance Hamiltonian."""
import itertools
import tempfile
import unittest
import numpy as np
from Psience.VPT2 import VPTRunner

class ResonantPropertySpaceTests(unittest.TestCase):
    @staticmethod
    def run_model(frequencies,cubic,quartic,states,spec,target,order=3,storage='memory',scratch=None):
        ndim=len(frequencies)
        runner,_=VPTRunner.construct([['H']*3,np.zeros((3,3))],states,
            complete_resonance_property_spaces=True,order=order,expansion_order=2,target_property=target,degeneracy_specs=spec,
            modes={'freqs':frequencies,'matrix':np.zeros((9,ndim))},
            potential_terms=[np.diag(frequencies),cubic,quartic],
            kinetic_terms=[np.diag(frequencies),0,0],include_coriolis_coupling=False,
            include_pseudopotential=False,ignore_odd_order_energies=False,
            logger=False,zero_element_warning=False,state_space_storage=storage,
            state_space_scratch=scratch)
        return runner.get_wavefunctions()

    def test_mixed_quanta_peer_returns_explicit_and_auto_without_new_states(self):
        frequencies=np.array([.005,.0101]);cubic=np.zeros((2,)*3);quartic=np.zeros((2,)*4)
        for indices in set(itertools.permutations((0,0,1))):cubic[indices]=.0002
        quartic[0,0,0,0]=.00001
        states=np.array([[0,0],[3,0],[1,1]])
        explicit={'groups':[states[1:]],'group_filter':'unfiltered'}
        reference=self.run_model(frequencies,cubic,quartic,states,explicit,'wavefunctions')
        expected=reference.corrs.degenerate_hamiltonians[0]
        self.assertGreater(np.max(abs(expected[3])),1e-10)
        for storage in ['memory','external']:
            for target in ['intensities','frequencies']:
                for spec in [explicit,{'wfc_threshold':.05}]:
                    with self.subTest(storage=storage,target=target,spec=spec),tempfile.TemporaryDirectory() as scratch:
                        result=self.run_model(frequencies,cubic,quartic,states,spec,target,
                                              storage=storage,scratch=scratch)
                        # Discovery merged only already-present references.
                        self.assertEqual(len(result.corrs.states),len(states))
                        self.assertEqual([len(b) for b in result.corrs.degenerate_states if len(b)>1],[2])
                        for actual,wanted in zip(result.corrs.degenerate_hamiltonians[0],expected):
                            np.testing.assert_allclose(actual,wanted,rtol=1e-10,atol=1e-13)

    def test_odd_order_frequency_planning_without_a_resonance(self):
        frequencies=np.array([.01,.023]);cubic=np.zeros((2,)*3);quartic=np.zeros((2,)*4)
        cubic[0,0,0]=.0002;quartic[0,0,0,0]=.00003
        states=np.array([[0,0],[1,0],[0,1]])
        reference=self.run_model(frequencies,cubic,quartic,states,None,'wavefunctions')
        result=self.run_model(frequencies,cubic,quartic,states,None,'frequencies')
        np.testing.assert_allclose(result.energies,reference.energies,rtol=0,atol=1e-13)

    def test_frequency_planning_keeps_direct_same_quanta_quartic_coupling(self):
        frequencies=np.array([.01,.0101]);cubic=np.zeros((2,)*3);quartic=np.zeros((2,)*4)
        cubic[0,0,0]=.000001
        for indices in set(itertools.permutations((0,0,0,1))):quartic[indices]=.00012
        states=np.array([[0,0],[1,0],[0,1]])
        spec={'groups':[states[1:]],'group_filter':'unfiltered'}
        reference=self.run_model(frequencies,cubic,quartic,states,spec,'wavefunctions',order=2)
        result=self.run_model(frequencies,cubic,quartic,states,spec,'frequencies',order=2)
        expected=reference.corrs.degenerate_hamiltonians[0]
        self.assertGreater(abs(expected[2][0,1]),1e-9)
        for actual,wanted in zip(result.corrs.degenerate_hamiltonians[0],expected):
            np.testing.assert_allclose(actual,wanted,rtol=1e-10,atol=1e-13)

if __name__=='__main__':unittest.main()
