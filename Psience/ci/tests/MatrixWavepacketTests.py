import unittest
import numpy as np
from Psience.Wavefun import MatrixWavefunctions

class MatrixWavepacketTests(unittest.TestCase):
    def test_complex_eigenvectors_batched_states_and_global_phase(self):
        vectors=np.array([[1,1],[1j,-1j]])/np.sqrt(2.)
        wavefunctions=MatrixWavefunctions([.2,1.1],vectors)
        initial=np.array([[1.,0.],[.3j,np.sqrt(.91)]])
        times=np.array([0.,.3,1.7])
        propagated=wavefunctions.propagate(initial,times)
        expected=np.array([[(vectors@np.diag(np.exp(-1j*np.array([.2,1.1])*t))@vectors.conj().T)@x
            for x in initial] for t in times])
        np.testing.assert_allclose(propagated,expected,atol=1.e-14)
        np.testing.assert_allclose(np.sum(abs(propagated)**2,axis=-1),1.,atol=1.e-14)
        np.testing.assert_allclose(wavefunctions.propagate(initial,times,energy_shift=.4),
            propagated*np.exp(1j*times*.4)[:,None,None],atol=1.e-14)
        np.testing.assert_allclose(wavefunctions.propagate(initial,0.),initial,atol=1.e-14)

    def test_partial_spectrum_preserves_projection_without_renormalization(self):
        wavefunctions=MatrixWavefunctions([.2],np.array([[1.],[0.]]))
        initial=np.array([.6,.8j])
        result=wavefunctions.propagate(initial,[0.,1.])
        np.testing.assert_allclose(result[0],[.6,0.])
        np.testing.assert_allclose(np.sum(abs(result)**2,axis=-1),.36)
        with self.assertRaises(ValueError):wavefunctions.propagate([1.,0.,0.],[0.])
        with self.assertRaises(ValueError):wavefunctions.propagate(initial,[[0.]])

    def test_sparse_hamiltonian_uses_full_basis_with_partial_eigenpairs(self):
        import scipy.sparse as sparse
        h=np.array([[.2,.3j],[-.3j,.8]])
        energies,vectors=np.linalg.eigh(h)
        full=MatrixWavefunctions(energies,vectors,hamiltonian=sparse.csr_matrix(h))
        partial=MatrixWavefunctions(energies[:1],vectors[:,:1],hamiltonian=sparse.csr_matrix(h))
        initial=np.array([[1.,0.],[.6,.8j]])
        for times in [np.linspace(0,3,7),np.array([1.,0.,2.3]),np.array(.4)]:
            expected=full.propagate(initial,times)
            np.testing.assert_allclose(partial.propagate(initial,times,method='hamiltonian'),expected,atol=2.e-13)
        full.hamiltonian=sparse.csr_matrix([[0.,1.],[0.,0.]])
        with self.assertRaises(ValueError):full.propagate(initial,[0.,1.],method='hamiltonian')
