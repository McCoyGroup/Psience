import unittest
import numpy as np
from Psience.BasisReps import HarmonicOscillatorBasis
from Psience.DVR import FiniteBasisDVR

class HarmonicBasisCacheTests(unittest.TestCase):
    def test_public_basis_operators_and_dvr_coordinate_transform(self):
        basis=HarmonicOscillatorBasis(12)
        x=basis.x(12).toarray();p=basis.p(12).toarray()
        np.testing.assert_allclose(x,x.T)
        np.testing.assert_allclose(p,-p.T)
        grid,transform=FiniteBasisDVR(basis,logger=False).grid()
        np.testing.assert_allclose(transform.T@x@transform,np.diag(grid),atol=1.e-13)
        np.testing.assert_allclose(transform.T@transform,np.eye(12),atol=1.e-13)
