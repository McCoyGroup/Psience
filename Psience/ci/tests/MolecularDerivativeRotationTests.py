"""Molecular rigid transformations retain Cartesian derivative tensor meaning."""
import unittest
import numpy as np
from Psience.Molecools import Molecule

class MolecularDerivativeRotationTests(unittest.TestCase):
    def test_atom_shaped_gradient_does_not_hide_flat_hessian_axes(self):
        rng=np.random.default_rng(43);coords=rng.normal(size=(3,3));gradient=rng.normal(size=(3,3))
        a=rng.normal(size=(9,9));hessian=a+a.T
        rotation=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]])
        transform=np.eye(4);transform[:3,:3]=rotation;transform[:3,3]=[.4,-.7,.2]
        mol=Molecule(['O','H','H'],coords,potential_derivatives=[gradient,hessian])
        changed=mol.apply_affine_transformation(transform,embed_properties=True)
        block=np.kron(np.eye(3),rotation)
        np.testing.assert_allclose(np.asarray(changed.coords),coords@rotation.T+transform[:3,3],atol=1.e-13)
        np.testing.assert_allclose(changed.potential_derivatives[0],gradient@rotation.T,atol=1.e-13)
        np.testing.assert_allclose(changed.potential_derivatives[1],block@hessian@block.T,atol=1.e-13)

    def test_atom_pair_hessian_layout_and_dipole_property_axis(self):
        rng=np.random.default_rng(80);coords=rng.normal(size=(3,3));gradient=rng.normal(size=9)
        a=rng.normal(size=(9,9));hessian=a+a.T;dipole=rng.normal(size=3);derivative=rng.normal(size=(9,3))
        rotation=np.array([[0.,0.,1.],[1.,0.,0.],[0.,1.,0.]])
        mol=Molecule(['O','H','H'],coords,potential_derivatives=[gradient,hessian.reshape(3,3,3,3)],
            dipole_derivatives=[dipole,derivative])
        changed=mol.apply_rotation(rotation,load_properties=False,embed_properties=True)
        block=np.kron(np.eye(3),rotation)
        self.assertEqual(changed.potential_derivatives[1].shape,(3,3,3,3))
        np.testing.assert_allclose(changed.potential_derivatives[1].reshape(9,9),block@hessian@block.T,atol=1.e-13)
        np.testing.assert_allclose(changed.dipole_derivatives[0],rotation@dipole,atol=1.e-13)
        np.testing.assert_allclose(changed.dipole_derivatives[1],block@derivative@rotation.T,atol=1.e-13)

if __name__=='__main__':unittest.main()
