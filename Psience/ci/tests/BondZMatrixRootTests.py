"""get_bond_zmatrix(root=<int>) on a two-fragment molecule (cyclopentadiene + ethylene).

Uses the endpoint data added by psience_reaction_search_certification_tests.patch.
Run only this file.
"""
import json, os, unittest
import numpy as np
from Psience.Molecools import Molecule

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "TestData", "cpd_ethylene_reaction_endpoints.json")


class BondZMatrixRootTests(unittest.TestCase):

    def test_integer_root_in_each_fragment(self):
        with open(DATA) as f:
            d = json.load(f)
        mol = Molecule(d["atoms"], np.array(d["reactant"]), bonds=d["reactant_bonds"])
        self.assertEqual(len(mol.fragment_indices), 2)
        for root in (3, 5):                 # one atom in each fragment
            with self.subTest(root=root):
                zm = np.asarray(mol.get_bond_zmatrix(root=root))
                self.assertEqual(sorted(zm[:, 0].tolist()), list(range(len(d["atoms"]))))


if __name__ == "__main__":
    unittest.main()
