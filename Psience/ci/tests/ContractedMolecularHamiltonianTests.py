"""Reference energies and mixed momenta in contracted DVR Hamiltonians."""
import unittest
import numpy as np
from Psience.DVR import CartesianDVR
from Psience.BasisReps import (ContractedDVRHarmonicRepresentation, HarmonicOscillatorProductBasis,
    HarmonicOscillatorBasis,BasisStateSpace,BraKetSpace,ContractedBasisHarmonicRepresentation)
from Psience.Modes import NormalModes


class ContractedMolecularHamiltonianTests(unittest.TestCase):
    def test_separable_assembly_matches_blocks_with_potential_and_mixed_momenta(self):
        wavefunctions=self.wfns[:4]
        basis=HarmonicOscillatorProductBasis(2)
        external=wavefunctions.momentum()
        operator=basis.representation('p',coeffs=np.array([.03,-.02]),axes=[[0],[0]],real_momentum=True)
        def potential(q):
            return [.01*q*q,np.stack([.02*q,.03*q*q],axis=-1),
                np.broadcast_to([[.04,.01],[.01,.02]],(len(q),2,2))]
        def kinetic(q):return [np.broadcast_to([[.01,.005],[.005,-.01]],(len(q),2,2))]
        representation=ContractedDVRHarmonicRepresentation(wavefunctions,basis=basis,max_quanta=3,
            coupling_potential=potential,coupling_kinetic=kinetic,operator_couplings=[(external,operator)])
        actual=representation.build_total_matrix().toarray()
        expected=ContractedBasisHarmonicRepresentation.build_total_matrix(representation).toarray()
        np.testing.assert_allclose(actual,expected,atol=1.e-13)
        np.testing.assert_allclose(actual,actual.T,atol=1.e-13)

    def test_directed_real_momentum_preserves_antisymmetry(self):
        basis=HarmonicOscillatorProductBasis(1)
        states=BasisStateSpace(basis,np.array([[2],[0],[1],[3]]))
        operator=basis.representation('p',coeffs=np.ones(1),axes=[[0],[0]],real_momentum=True)
        actual=operator.get_representation_matrix(states,states,zero_element_warning=False,
            assume_symmetric=False).asarray()
        expected=HarmonicOscillatorBasis.pmatrix_ho(4).toarray()[np.ix_([2,0,1,3],[2,0,1,3])]
        np.testing.assert_allclose(actual,expected,atol=1.e-14)
        np.testing.assert_allclose(actual,-actual.T,atol=1.e-14)
        with self.assertRaises(ValueError):basis.representation('p')

    def test_directed_pair_deduplication_does_not_identify_reverse_pair(self):
        basis=HarmonicOscillatorProductBasis(1)
        pairs=BraKetSpace(BasisStateSpace(basis,[[0],[1],[0],[2]]),
                          BasisStateSpace(basis,[[1],[0],[1],[2]]))
        directed=pairs.remove_duplicates(assume_symmetric=False)
        self.assertEqual(len(directed),3)
        self.assertEqual(set(zip(directed.bras.excitations[:,0],directed.kets.excitations[:,0])),
            {(0,1),(1,0),(2,2)})

    def setUp(self):
        self.dvr=CartesianDVR(domain=(-8.,8.),divs=121,mass=1.,logger=False)
        self.wfns=self.dvr.run(potential_function=lambda x:.5*.8**2*x*x,num_wfns=14).wavefunctions

    def test_uncoupled_reference_energies_follow_state_order(self):
        rep=ContractedDVRHarmonicRepresentation(self.wfns[:4],n_ho=2,max_quanta=2)
        frequencies=np.array([.7,1.1])
        actual=rep.build_hamiltonian(self.wfns.energies[:4],frequencies).toarray()
        expected=(self.wfns.energies[:4,None]+(rep.state_space.excitations+.5)@frequencies).ravel()
        np.testing.assert_allclose(actual,np.diag(expected),atol=1.e-12)
        self.assertEqual(rep.build_total_matrix().nnz,0)
        with self.assertRaises(ValueError):rep.build_hamiltonian([0.],[.7,1.1])
        with self.assertRaises(ValueError):rep.build_hamiltonian(self.wfns.energies[:4],[.7,-1.1])

    def test_mixed_momentum_matches_exact_quadratic_frequencies(self):
        frequency=.6;cross=.09;potential_cross=.07
        basis=HarmonicOscillatorProductBasis(1)
        p=self.wfns.momentum()
        def coupling(n,m):
            return cross*p[n,m]*basis.representation('p',coeffs=np.ones(1),axes=[[0],[0]],real_momentum=True)
        rep=ContractedDVRHarmonicRepresentation(self.wfns,n_ho=1,basis=basis,max_quanta=13,
            coupling_potential=lambda x:[None,(potential_cross*x)[:,None]],
            basis_operator_coupling=coupling)
        h=rep.build_hamiltonian(self.wfns.energies,[frequency])
        np.testing.assert_allclose(h.toarray(),h.toarray().T,atol=1.e-12)
        actual=self.dvr.wavefunctions(hamiltonian=h,num_wfns=6)[0]
        modes=NormalModes.from_fg(None,np.array([[.8**2,potential_cross],[potential_cross,frequency]]),
            np.array([[1.,cross],[cross,frequency]]),remove_transrot=False)
        exact=np.sort([(.5+i)*modes.freqs[0]+(.5+j)*modes.freqs[1]
                       for i in range(5) for j in range(5)])[:6]
        np.testing.assert_allclose(actual,exact,atol=2.e-7,rtol=0)

    def test_energy_selected_sparse_assembly_includes_vacuum_mode_terms(self):
        basis=HarmonicOscillatorProductBasis(5)
        states=BasisStateSpace(basis,[[0,0,0,0,0],[1,0,0,0,0],
            [0,1,0,0,0],[1,1,0,0,0],[2,0,0,0,0]])
        rng=np.random.default_rng(710)
        quadratic=rng.normal(size=(5,5));quadratic=(quadratic+quadratic.T)*.02
        kinetic=rng.normal(size=(5,5));kinetic=(kinetic+kinetic.T)*.01
        representation=ContractedDVRHarmonicRepresentation(self.wfns[:2],basis=basis,state_space=states,
            coupling_potential=lambda q:[.01*q*q,np.broadcast_to(np.arange(5)*.01,(len(q),5)),
                np.broadcast_to(quadratic,(len(q),5,5))],
            coupling_kinetic=lambda q:[np.broadcast_to(kinetic,(len(q),5,5))])
        actual=representation.build_total_matrix().toarray()
        expected=ContractedBasisHarmonicRepresentation.build_total_matrix(representation).toarray()
        np.testing.assert_allclose(actual,expected,atol=1e-13)
        # Three unexcited modes still contribute their projected x^2 / p^2
        # matrix elements; zero occupation does not remove the coordinates.
        vacuum_basis=HarmonicOscillatorProductBasis(5)
        vacuum=BasisStateSpace(vacuum_basis,[[0]*5])
        only=ContractedDVRHarmonicRepresentation(self.wfns[:1],basis=vacuum_basis,state_space=vacuum,
            coupling_potential=lambda q:[None,None,np.broadcast_to(np.eye(5),(len(q),5,5))])
        np.testing.assert_allclose(only.build_total_matrix().toarray(),[[5/4]],atol=1e-13)

    def test_identical_nonzero_occupation_columns_preserve_index_aliases(self):
        basis=HarmonicOscillatorProductBasis(3)
        states=BasisStateSpace(basis,[[0,0,0],[1,1,0],[2,2,0]])
        coefficients=np.arange(27,dtype=float).reshape(3,3,3)/100
        representation=ContractedDVRHarmonicRepresentation(self.wfns[:2],basis=basis,state_space=states,
            coupling_potential=lambda q:[None,None,np.broadcast_to([[.1,.2,.3],[.2,.4,.5],[.3,.5,.6]],(len(q),3,3))],
            coupling_kinetic=lambda q:[None,np.broadcast_to(coefficients,(len(q),3,3,3))])
        actual=representation.build_total_matrix().toarray()
        expected=ContractedBasisHarmonicRepresentation.build_total_matrix(representation).toarray()
        np.testing.assert_allclose(actual,expected,atol=1e-13)

    def test_targeted_transformations_match_unrestricted_projected_matrices(self):
        basis=HarmonicOscillatorProductBasis(4)
        states=BasisStateSpace(basis,[[0,0,0,0],[1,0,0,0],[0,1,0,0],
            [2,0,0,0],[1,1,0,0],[0,0,0,1]])
        for factors,indices in [(('x',),(0,)),(('x','x'),(0,1)),(('x','x'),(2,2)),(('p',),(3,))]:
            coefficients=np.zeros((4,)*len(indices));coefficients[indices]=1.
            opts={'real_momentum':True} if factors==('p',) else {}
            operator=basis.representation(*factors,coeffs=coefficients,
                axes=[list(range(len(indices)))]*2,contraction_method='direct',**opts)
            full=operator.get_transformed_space(states,filter_space=states)[0]
            representation=ContractedDVRHarmonicRepresentation(self.wfns[:1],basis=basis,state_space=states)
            expected=operator.get_representation_matrix(full,states,zero_element_warning=False,
                assume_symmetric=factors!=('p',)).asarray()
            actual=representation._matrix_from_representation(operator,assume_symmetric=factors!=('p',),
                target_dimensions=np.unique(indices))
            np.testing.assert_allclose(actual,expected,atol=1e-13)

    def test_path_centering_retains_induced_mixed_kinetic_terms(self):
        # y -> y-a*x has unit coordinate Jacobian determinant. It removes the
        # harmonic potential's moving center but changes the inverse masses.
        frequency=.6;a=.3
        basis=HarmonicOscillatorProductBasis(1)
        external=-a*np.sqrt(frequency)*self.wfns.momentum()
        operator=basis.representation('p',coeffs=np.ones(1),axes=[[0],[0]],real_momentum=True)
        rep=ContractedDVRHarmonicRepresentation(self.wfns,n_ho=1,basis=basis,max_quanta=13,
            coupling_kinetic=lambda x:[np.full((len(x),1,1),frequency*a*a)],
            operator_couplings=[(external,operator)])
        h=rep.build_hamiltonian(self.wfns.energies,[frequency])
        actual=self.dvr.wavefunctions(hamiltonian=h,num_wfns=6)[0]
        modes=NormalModes.from_fg(None,np.array([[.8**2+frequency**2*a*a,-frequency**2*a],
            [-frequency**2*a,frequency**2]]),np.eye(2),remove_transrot=False)
        exact=np.sort([(.5+i)*modes.freqs[0]+(.5+j)*modes.freqs[1]
            for i in range(5) for j in range(5)])[:6]
        np.testing.assert_allclose(actual,exact,atol=2e-7,rtol=0)


if __name__=='__main__':unittest.main()
