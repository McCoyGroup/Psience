"""Path checks of ZMatrixReactionInterpolator.

Regression data: cyclopentadiene + ethylene endpoints (17 atoms) whose linear
Z-matrix path is far from singular, but which the former interval certificate
rejected. Run only this file.
"""
import json, os, unittest
import numpy as np
from Psience.Reactions import ZMatrixReactionInterpolator

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "TestData", "cpd_ethylene_reaction_endpoints.json")


class ZMatrixPathCheckTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        with open(DATA) as f:
            d = json.load(f)
        cls.react, cls.prod = np.array(d["reactant"]), np.array(d["product"])
        cls.zmatrix = np.array(d["zmatrix"], dtype=int)

    def test_nonsingular_path_accepted(self):
        interp = ZMatrixReactionInterpolator(self.react, self.prod, self.zmatrix)
        images = interp(np.linspace(0, 1, 11))
        np.testing.assert_allclose(images[0], self.react, atol=1e-7)
        np.testing.assert_allclose(images[-1], self.prod, atol=1e-7)

    def test_margin_rejects(self):
        """A margin above the smallest reference-plane sine on this path (about 0.08) rejects it"""
        with self.assertRaises(ValueError):
            ZMatrixReactionInterpolator(self.react, self.prod, self.zmatrix, path_margin=0.2)

    def test_options_validated(self):
        with self.assertRaises(ValueError):
            ZMatrixReactionInterpolator(self.react, self.prod, self.zmatrix, path_margin=0)
        with self.assertRaises(ValueError):
            ZMatrixReactionInterpolator(self.react, self.prod, self.zmatrix, path_samples=1)


if __name__ == "__main__":
    unittest.main()
