"""Analytic molecular surfaces must work as native energy-evaluator functions."""
import unittest
from unittest import mock
import numpy as np
from Psience.Molecools import Molecule
from McUtils.Zachary import FiniteDifferenceDerivative


class AnalyticModelFunctionTests(unittest.TestCase):
    def setUp(self):
        self.molecule=Molecule(['O','H','H'],[[0.,0.,0.],[1.8,0.,0.],[-.5,1.7,0.]],
            internals=[[0,-1,-1,-1],[1,0,-1,-1],[2,0,1,-1]])
        self.potential=self.molecule.get_model({
            0:{'harmonic':{'k':.5}},1:{'harmonic':{'k':.6}},2:{'harmonic':{'k':.02}}
        }).potential
        self.coordinates=np.asarray(self.molecule.coords)

    def test_native_order_and_legacy_derivative_keyword(self):
        legacy=self.potential(self.coordinates,deriv_order=2)
        actual=self.potential(self.coordinates,order=2)
        for left,right in zip(actual,legacy):np.testing.assert_allclose(left,right,atol=1.e-12)
        self.assertEqual(np.shape(actual[1]),(9,))
        self.assertEqual(np.shape(actual[2]),(9,9))
        self.assertLess(np.linalg.norm(actual[1]),1.e-10)
        with self.assertRaisesRegex(ValueError,'must agree'):
            self.potential(self.coordinates,deriv_order=1,order=2)

    def test_cartesian_derivatives_transform_with_the_molecule(self):
        coordinates=self.coordinates.copy();coordinates[1,0]+=.03
        rotation=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]])
        rotated=coordinates@rotation.T+np.array([1.,-.3,.7])
        reference=self.potential(coordinates,order=2)
        actual=self.potential(rotated,order=2)
        np.testing.assert_allclose(actual[0],reference[0],atol=1.e-12)
        np.testing.assert_allclose(actual[1].reshape(3,3),reference[1].reshape(3,3)@rotation.T,atol=1.e-10)
        transform=np.kron(np.eye(3),rotation)
        np.testing.assert_allclose(actual[2],transform@reference[2]@transform.T,atol=1.e-10)

    def test_native_energy_evaluator_accepts_the_model_directly(self):
        evaluator=self.molecule.get_energy_evaluator({'potential_function':self.potential,
            'batched_orders':True,'analytic_derivative_order':2,'use_internals':False,
            'distance_units':'BohrRadius'})
        coordinates=np.stack([self.coordinates,self.coordinates+np.array([.3,-.1,.2])])
        actual=evaluator.evaluate(coordinates,order=2)
        expected=self.potential(coordinates,deriv_order=2)
        for left,right in zip(actual,expected):np.testing.assert_allclose(left,right,atol=1.e-12)

    def test_cartesian_force_and_hessian_match_energy_differences(self):
        coordinates=self.coordinates.copy();coordinates[1,0]+=.03;coordinates[2,1]-=.02
        expected=FiniteDifferenceDerivative(lambda q:self.potential(q.reshape(q.shape[:-1]+(3,3))),
            function_shape=((9,),()),mesh_spacing=1.e-3,stencil=5).derivatives(coordinates.ravel()).derivative_tensor([1,2])
        actual=self.potential(coordinates,order=2)
        np.testing.assert_allclose(actual[1],expected[0],atol=1.e-7,rtol=1.e-6)
        np.testing.assert_allclose(actual[2],actual[2].T,atol=1.e-10)
        np.testing.assert_allclose(actual[2],expected[1],atol=1.e-5,rtol=1.e-4)

    def test_different_geometries_have_the_same_derivatives_in_a_batch(self):
        coordinates=np.broadcast_to(self.coordinates,(5,3,3)).copy()
        coordinates[:,1,0]+=np.linspace(-.04,.05,5)
        coordinates[:,2,1]+=np.linspace(.02,-.03,5)
        batch=self.potential(coordinates,order=2)
        individual=[self.potential(c,order=2) for c in coordinates]
        for order in range(3):
            np.testing.assert_allclose(batch[order],np.asarray([v[order] for v in individual]),atol=1.e-10,rtol=1.e-9)
        np.testing.assert_allclose(batch[2],np.swapaxes(batch[2],-1,-2),atol=1.e-10)

    def test_compiled_potential_derivatives_are_reused(self):
        with mock.patch.object(self.potential,'deriv_evaluator',wraps=self.potential.deriv_evaluator) as evaluator:
            self.potential(self.coordinates,order=2)
            self.potential(self.coordinates,order=2)
            self.assertEqual(evaluator.call_count,1)

    def test_dipole_derivative_orders_extend_and_reuse_the_axis_cache(self):
        from Psience.AnalyticModels import MolecularModel
        dipole=self.molecule.get_model({0:{'harmonic':{'k':.5}},1:{'harmonic':{'k':.6}},
            2:{'harmonic':{'k':.02}}},dipole=[MolecularModel.r(0,1),MolecularModel.r(0,2),
                                           MolecularModel.a(1,0,2)]).dipole
        with mock.patch.object(dipole,'deriv_evaluator',wraps=dipole.deriv_evaluator) as evaluator:
            dipole(self.coordinates,order=0)
            actual=dipole(self.coordinates,order=2)
            repeated=dipole(self.coordinates,deriv_order=2)
            self.assertEqual(evaluator.call_count,2)
        self.assertEqual(np.shape(actual[0]),(3,))
        self.assertEqual(np.shape(actual[1]),(9,3))
        self.assertEqual(np.shape(actual[2]),(9,9,3))
        for left,right in zip(actual,repeated):np.testing.assert_allclose(left,right,atol=1.e-12)
