"""Rigid embedding must preserve identical-state Franck–Condon overlaps."""
import unittest
import numpy as np
import McUtils.Numputils as nput
from Psience.Molecools import Molecule
from Psience.Vibronic import FranckCondonModel

class FranckCondonEmbeddingTests(unittest.TestCase):
    @staticmethod
    def molecule():
        coords=np.array([[.2,-.3,.1],[2.01,.9,-.2],[-.47,1.49,.6]])
        jac=nput.internal_coordinate_tensors(coords,[(0,1),(0,2),(1,0,2)],order=1)[1]
        hessian=jac@np.diag([.4,.45,.1])@jac.T
        return Molecule(['O','H','H'],coords,bonds=[(0,1,1),(0,2,1)],
            potential_derivatives=[np.zeros_like(coords),hessian])

    def assert_identity_spectrum(self,ground,excited):
        model=FranckCondonModel.from_mols(ground,excited,use_internals=False,logger=False)
        spectrum,(_,states)=model.get_spectrum([0,1,2],return_states=True,duschinsky_cutoff=1.e-12)
        states=np.asarray(states);quanta=states.sum(axis=1)
        np.testing.assert_allclose(spectrum.intensities[quanta==0],1.,atol=1.e-11)
        np.testing.assert_allclose(spectrum.intensities[quanta>0],0.,atol=1.e-11)
        np.testing.assert_allclose(np.asarray(model.gs_nms.origin),np.asarray(model.es_nms.origin),atol=1.e-11)

    def test_identical_molecular_states_have_unit_zero_zero_overlap(self):
        molecule=self.molecule()
        self.assert_identity_spectrum(molecule,molecule)

    def test_rigidly_rotated_state_has_the_same_overlap(self):
        molecule=self.molecule()
        transform=np.eye(4)
        transform[:3,:3]=[[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]]
        transform[:3,3]=[.4,-.7,.2]
        rotated=molecule.apply_affine_transformation(transform,embed_properties=True)
        self.assert_identity_spectrum(molecule,rotated)

if __name__=='__main__':unittest.main()
