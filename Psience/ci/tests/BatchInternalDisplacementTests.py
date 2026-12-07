"""Whole and selected stripped-coordinate batches retain their geometry axes."""
import unittest
import numpy as np
import McUtils.Numputils as nput
from Psience.Molecools import Molecule


class BatchInternalDisplacementTests(unittest.TestCase):
    def test_whole_and_selected_stripped_internal_batches(self):
        mol=Molecule(['O','H','H'],[[0.,0.,0.],[1.8,0.,0.],[-.45,1.74,0.]],
            internals=[[0,-1,-1,-1],[1,0,-1,-1],[2,0,1,-1]])
        reference=np.asarray(mol.get_internals(strip_embedding=True)).reshape(-1)
        displacements=np.array([[.02,-.03,.01],[-.04,.01,-.02],[0.,.02,.03],[.05,.03,0.]])
        coordinates=np.asarray(mol.get_displaced_coordinates(displacements,use_internals='convert',
            strip_embedding=True,shift=True))
        self.assertEqual(coordinates.shape,(4,3,3))
        values=nput.internal_coordinate_tensors(coordinates,[(0,1),(0,2),(1,0,2)],order=0)[0]
        np.testing.assert_allclose(values,reference+displacements,atol=1.e-12)
        selected=np.asarray(mol.get_displaced_coordinates(displacements[:,[0,2]],which=[0,2],
            use_internals='convert',strip_embedding=True,shift=True))
        values=nput.internal_coordinate_tensors(selected,[(0,1),(0,2),(1,0,2)],order=0)[0]
        expected=np.broadcast_to(reference,displacements.shape).copy();expected[:,[0,2]]+=displacements[:,[0,2]]
        np.testing.assert_allclose(values,expected,atol=1.e-12)


if __name__=='__main__':unittest.main()
