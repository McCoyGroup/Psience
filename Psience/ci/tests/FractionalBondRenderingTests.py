import unittest
import numpy as np
from Psience.Molecools import Molecule


class FractionalBondRenderingTests(unittest.TestCase):
    def cylinders(self, order, **options):
        molecule = Molecule(['H', 'H'], [[0., 0., 0.], [4., 0., 0.]],
                            bonds=[(0, 1, order)])
        _, _, bonds, _ = molecule.plot(backend='x3d', objects=True,
            return_objects=True, bond_center_radius_offset=None, **options)
        return bonds[0][0]

    def test_half_bond_is_centered_and_shorter_with_both_endpoint_colors(self):
        whole = self.cylinders(1)
        half = self.cylinders(.5)
        self.assertEqual(len(half), 2)
        whole_length = sum(np.linalg.norm(c.pos2-c.pos1) for c in whole)
        half_length = sum(np.linalg.norm(c.pos2-c.pos1) for c in half)
        self.assertAlmostEqual(half_length / whole_length, .55)
        np.testing.assert_allclose(half[0].pos2, half[1].pos1)
        np.testing.assert_allclose((half[0].pos1+half[1].pos2)/2,
                                   (whole[0].pos1+whole[1].pos2)/2)

    def test_fractional_rendering_can_be_disabled(self):
        half = self.cylinders(.5, render_fractional_bonds=False)
        whole = self.cylinders(1)
        for actual, expected in zip(half, whole):
            np.testing.assert_allclose(actual.pos1, expected.pos1)
            np.testing.assert_allclose(actual.pos2, expected.pos2)

    def test_multiple_fractional_and_absent_bonds_keep_their_conventions(self):
        double = self.cylinders(2)
        aromatic = self.cylinders(1.5)
        absent = self.cylinders(0)
        self.assertEqual(len(double), 4)
        self.assertEqual(len(aromatic), 4)
        lengths = lambda cs: [np.linalg.norm(c.pos2-c.pos1) for c in cs]
        self.assertLess(sum(lengths(aromatic)[:2]), sum(lengths(double)[:2]))
        np.testing.assert_allclose(lengths(aromatic)[2:], lengths(double)[2:])
        self.assertTrue(all(c.rad == 0 for c in absent))
