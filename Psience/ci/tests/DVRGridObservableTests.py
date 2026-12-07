import unittest
import numpy as np
from Psience.DVR import DVRWavefunctions

class DVRGridObservableTests(unittest.TestCase):
    def test_cartesian_product_observable_receives_flat_three_dimensional_points(self):
        axes=[np.linspace(-1,1,3),np.linspace(-2,2,4),np.linspace(-3,3,5)]
        grid=np.stack(np.meshgrid(*axes,indexing='ij'),axis=-1)
        coefficients=np.linalg.qr(np.random.default_rng(721).normal(size=(60,4)))[0]
        wavefunctions=DVRWavefunctions(np.arange(4.),coefficients,grid=grid)
        def dipole(points):
            self.assertEqual(points.shape,(60,3))
            return points
        actual=wavefunctions.expectation(dipole)
        expected=np.einsum('ia,ij,ib->abj',coefficients,grid.reshape(-1,3),coefficients)
        np.testing.assert_allclose(actual,expected,atol=1.e-14)

    def test_scalar_grid_remains_one_dimensional(self):
        grid=np.linspace(-2,2,7);coefficients=np.eye(7)[:,:3]
        wavefunctions=DVRWavefunctions(np.arange(3.),coefficients,grid=grid)
        actual=wavefunctions.expectation(lambda points:points**2)
        np.testing.assert_allclose(actual,np.diag(grid[:3]**2))
