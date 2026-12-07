"""Selected analytic internals retain their correct Cartesian derivative axes."""
import unittest
import numpy as np
from Psience.Molecools import Molecule


class ReducedAnalyticMolecularModelTests(unittest.TestCase):
    def test_molecular_metric_keeps_its_property_axes(self):
        mol=Molecule(['O','H','H'],[[0.,0.,0.],[1.8,0.,0.],[-.45,1.74,0.]],
            internals=[[0,-1,-1,-1],[1,0,-1,-1],[2,0,1,-1]])
        model=mol.get_model({0:{'harmonic':{'k':.3}},1:{'harmonic':{'k':.3}},2:{'harmonic':{'k':.05}}})
        actual=model.gmatrix(np.asarray(mol.coords))
        self.assertEqual(actual.shape,(3,3))
        np.testing.assert_allclose(actual,mol.get_gmatrix(),atol=1.e-12)

    def test_nonfirst_bond_potential_and_dipole_cartesian_derivatives(self):
        mol=Molecule(['C','O','H','H'],[[0.,0.,0.],[2.2,0.,0.],[-.8,1.8,0.],[-.8,-1.75,.15]],
            internals=[[0,-1,-1,-1],[1,0,-1,-1],[2,0,1,-1],[3,0,1,2]])
        model=mol.get_model({3:{'morse':{'De':.2,'a':1.4}}},dipole=[{3:{'linear':{'k':.8}}},0,0])
        coords=np.broadcast_to(np.asarray(mol.coords),(3,4,3)).copy()
        coords[:,3]+=np.array([[.1,.02,-.04],[-.05,.04,.02],[.02,-.03,.01]])
        eq=np.linalg.norm(np.asarray(mol.coords)[3]-np.asarray(mol.coords)[0])
        delta=coords[:,3]-coords[:,0];length=np.linalg.norm(delta,axis=-1);direction=delta/length[:,None]
        exponential=np.exp(-1.4*(length-eq))
        expected_energy=.2*(1-exponential)**2
        radial_first=2*.2*1.4*exponential*(1-exponential)
        radial_second=2*.2*1.4**2*(2*exponential**2-exponential)
        expected_gradient=np.zeros((3,4,3));expected_gradient[:,3]=radial_first[:,None]*direction
        expected_gradient[:,0]=-expected_gradient[:,3]
        outer=direction[:,:,None]*direction[:,None,:]
        block=radial_second[:,None,None]*outer+(radial_first/length)[:,None,None]*(np.eye(3)-outer)
        expected_hessian=np.zeros((3,4,3,4,3))
        for i,si in [(0,-1),(3,1)]:
            for j,sj in [(0,-1),(3,1)]:expected_hessian[:,i,:,j,:]=si*sj*block
        energy,gradient,hessian=model.potential(coords,order=2)
        np.testing.assert_allclose(energy,expected_energy,atol=1.e-12)
        np.testing.assert_allclose(gradient.reshape(3,4,3),expected_gradient,atol=1.e-11)
        np.testing.assert_allclose(hessian.reshape(3,4,3,4,3),expected_hessian,atol=1.e-10)
        mu,dmu=model.dipole(coords,order=1)
        np.testing.assert_allclose(mu[:,0],.8*(length-eq),atol=1.e-12)
        np.testing.assert_allclose(dmu.reshape(3,4,3,3)[:,3,:,0],.8*direction,atol=1.e-11)
        self.assertEqual(model.coordinate_indices,(3,))


if __name__=='__main__':unittest.main()
