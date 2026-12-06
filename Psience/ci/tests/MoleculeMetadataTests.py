import unittest
import numpy as np
from Psience.Molecools import Molecule


class MoleculeMetadataTests(unittest.TestCase):
    def test_modify_preserves_flat_metadata_and_merges_optimizer_status(self):
        mol=Molecule(['H','F'],[[0,0,0],[0,0,1.7]],bonds=[(0,1,1)],record='input')
        copy=mol.modify(coords=np.asarray(mol.coords),meta={'optimized':True})
        self.assertEqual(copy.metadata['record'],'input')
        self.assertTrue(copy.metadata['optimized'])
        self.assertNotIn('meta',copy.metadata)
        again=copy.modify(coords=np.asarray(copy.coords))
        self.assertEqual(again.metadata,copy.metadata)
        self.assertNotIn('optimized',mol.metadata)


if __name__=='__main__':unittest.main()
