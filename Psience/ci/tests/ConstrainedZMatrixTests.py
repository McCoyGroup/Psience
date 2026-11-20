"""Constrained conversion keeps atom labels physical across dummy embedding."""
import unittest
from unittest import mock
import numpy as np

from McUtils import Coordinerds as co, Numputils as nput, Zachary
from Psience.Molecools import Molecule, MolecularZMatrixCoordinateSystem


class MolecularConstrainedZMatrixTests(unittest.TestCase):
    def setUp(self):
        self.xyz = np.array([[0., 0., 0.], [1.4, 0., 0.], [1.8, 1.3, 0.],
                             [2.1, 1.8, 1.2], [1.2, 2.6, 1.4], [.2, 1.9, .8]])
        self.molecule = Molecule(['C'] * 6, self.xyz, internals=co.chain_zmatrix(6))
        self.z = self.molecule.internal_coordinates
        self.constraints = {(0, 5): 1.5, (0, 1): {'fixed': True},
                            (2, 1, 0): {'delta_bounds': (-.02, .02)}}

    def test_molecular_projection_preserves_embedding_and_input(self):
        before = np.array(self.z)
        cartesian_before = np.array(self.molecule.coords)
        with mock.patch.object(Zachary, 'FiniteDifferenceDerivative',
                               side_effect=AssertionError('solver used finite differences')):
            result = self.z.convert(self.z.system, constraints=self.constraints)
        self.assertTrue(result.converter_options['constraint_result']['converged'])
        embedding = MolecularZMatrixCoordinateSystem.embedding_coords
        np.testing.assert_array_equal(np.array(result).ravel()[embedding], before.ravel()[embedding])
        np.testing.assert_array_equal(self.z, before)
        np.testing.assert_array_equal(self.molecule.coords, cartesian_before)
        self.assertAlmostEqual(result[1, 0], before[1, 0], places=12)
        self.assertEqual(result.converter_options['constraint_result']['zmatrix'].shape, self.z.shape)

    def test_molecular_cartesian_and_inverse_paths(self):
        projected = self.z.convert(self.z.system, constraints=self.constraints)
        expected = projected.convert(self.molecule.coords.system)
        carts = self.z.convert(self.molecule.coords.system, constraints=self.constraints)
        np.testing.assert_allclose(carts, expected, atol=1.e-9)
        self.assertAlmostEqual(np.linalg.norm(carts[0] - carts[5]), 1.5, places=8)
        extracted = self.molecule.coords.convert(self.z.system, constraints=self.constraints)
        np.testing.assert_allclose(extracted, projected, atol=1.e-9)
        self.assertTrue(extracted.converter_options['constraint_result']['converged'])
        self.assertNotIn('constraints', carts.converter_options)

    def test_molecular_batch_and_derivative_request(self):
        batch = co.CoordinateSet(np.stack([self.z, self.z]), self.z.system,
                                 converter_options=self.z.converter_options)
        result = batch.convert(self.z.system, constraints=self.constraints)
        self.assertEqual(result.shape, batch.shape)
        self.assertEqual(result.converter_options['constraint_result'].shape, (2,))
        carts = result.convert(self.molecule.coords.system)
        np.testing.assert_allclose(np.linalg.norm(carts[:, 0] - carts[:, 5], axis=-1), 1.5, atol=1.e-8)
        for target in (self.z.system, self.molecule.coords.system):
            result = self.z.convert(target, constraints=self.constraints, return_derivs=True)
            self.assertEqual(len(result.converter_options['derivs']), 1)

    def test_molecular_curvatures_and_both_jacobian_directions(self):
        with mock.patch.object(Zachary, 'FiniteDifferenceDerivative',
                               side_effect=AssertionError('local derivatives used finite differences')):
            result = self.z.convert(self.molecule.coords.system, constraints=self.constraints, order=3)
        expansion = co.InternalSpec([(0, 5), (0, 1)]).get_expansion(result, order=3, orthogonalize=False)
        tensors = [e.reshape((self.z.size,) * n + (result.size,))
                   for n, e in enumerate(result.converter_options['derivs'], 1)]
        for residual in nput.tensor_reexpand(tensors, expansion[1:], 3):
            np.testing.assert_allclose(residual, 0., atol=2.e-9)
        direct = self.z.jacobian(self.molecule.coords.system, order=[1, 2],
                                 converter_options={'constraints': self.constraints},
                                 reembed=False, allow_fd=False)
        for a, b in zip(direct, result.converter_options['derivs']):
            np.testing.assert_allclose(a, b, atol=2.e-9)
        inverse = self.molecule.coords.jacobian(self.z.system, order=[1, 2],
                                                converter_options={'constraints': self.constraints}, allow_fd=False)
        extracted = self.molecule.coords.convert(self.z.system, constraints=self.constraints, order=2)
        for a, b in zip(inverse, extracted.converter_options['derivs']):
            np.testing.assert_allclose(a, b, atol=2.e-9)
        projected = self.z.convert(self.z.system, constraints=self.constraints, order=2)
        direct_values, direct_options = self.z.system.constrain_coords(
            self.z, constraints=self.constraints, order=2
        )
        np.testing.assert_allclose(direct_values, projected, atol=2.e-9)
        for a, b in zip(direct_options['derivs'], projected.converter_options['derivs']):
            np.testing.assert_allclose(a, b, atol=2.e-9)
        for n, tensor in enumerate(projected.converter_options['derivs'], 1):
            flat = tensor.reshape((self.z.size,) * (n + 1))
            for index in (0, 1, 2, 3, 4, 5, 8):
                np.testing.assert_array_equal(flat[..., index], 0.)


if __name__ == '__main__':
    unittest.main()
