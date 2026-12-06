"""A constant potential offset must not change the selected DVR states."""
import unittest
import numpy as np
from Psience.DVR import DVR, FiniteBasisDVR
from Psience.BasisReps import LegendreBasis


class DVRGroundStateTests(unittest.TestCase):
    def test_finite_legendre_grid_and_kinetic_scaling(self):
        dvr = FiniteBasisDVR(LegendreBasis(9), mass=2., logger=False)
        grid, tf = dvr.grid()
        nodes, weights = np.polynomial.legendre.leggauss(9)
        np.testing.assert_allclose(grid, nodes, atol=1.e-14)
        np.testing.assert_allclose(2*tf[0]**2, weights, atol=1.e-14)
        ke = dvr.kinetic_energy((grid,tf),mass=2.,hb=3.)
        np.testing.assert_allclose(np.linalg.eigvalsh(ke), 9*np.arange(9)*(np.arange(9)+1)/4, atol=1.e-11)

    def test_negative_energy_offset_preserves_lowest_states(self):
        from scipy.sparse import issparse
        dvr = DVR(domain=[(-8.,8.)]*2, divs=[41]*2, mass=[1.,1.], logger=False)
        base = dvr.run(potential_function=lambda q: np.sum(q**2,axis=-1)/2, num_wfns=5)
        shifted = dvr.run(potential_function=lambda q: np.sum(q**2,axis=-1)/2-20., num_wfns=5)
        self.assertTrue(issparse(shifted.hamiltonian))
        np.testing.assert_allclose(base.wavefunctions.energies, [1,2,2,3,3], atol=1.e-7)
        np.testing.assert_allclose(shifted.wavefunctions.energies+20., base.wavefunctions.energies, atol=1.e-7)


if __name__ == '__main__':
    unittest.main()
