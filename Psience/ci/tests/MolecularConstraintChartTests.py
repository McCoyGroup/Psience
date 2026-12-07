"""Molecools integrates finite intrinsic charts with its public coordinate APIs."""
import copy
import unittest
import numpy as np
from McUtils import Coordinerds as co, Numputils as nput
from McUtils.Zachary import CoordinateFunction, PolynomialFunction, FiniteDifferenceDerivative
from Psience.Molecools import Molecule


class MolecularConstraintChartTests(unittest.TestCase):
    @staticmethod
    def water():
        return Molecule(['O','H','H'],np.array([[0.,0,0],[1.8,0,0],[-.5,1.7,0]]),
            bonds=[(0,1),(0,2)],internals={'zmatrix':[[0,-1,-1,-1],[1,0,-1,-1],[2,0,1,-1]],'constraints':[(1,2)]})

    @staticmethod
    def peroxide():
        zmat=co.chain_zmatrix(4)
        geometry=co.ZMatrixCoordinateConversion(zmat,[(0,2),(1,3)])
        product=PolynomialFunction.from_coefficients([np.zeros(2),np.array([[0.,.5],[.5,0.]])],
                                                     center=np.zeros(2),ref=0.)
        return Molecule(['H','O','O','H'],np.array([[-.8,1.5,.3],[0.,0,0],[2.7,0,0],[3.2,.6,1.7]]),
            bonds=[(0,1),(1,2),(2,3)],internals={'zmatrix':zmat,
                'constraints':[(0,3),(0,2,1,3),CoordinateFunction(geometry,product)]})

    def test_water_roundtrip_and_public_displacements(self):
        mol=self.water()
        self.assertEqual(mol.internal_coordinates.shape,(2,))
        self.assertIs(mol.constraint_chart,mol.embedding.constraint_chart)
        self.assertIsNone(mol.embedding.embedding_coords)
        self.assertEqual(len(mol.to_string('zmat').splitlines()),3)
        np.testing.assert_allclose(mol.embedding.get_cartesians(coords=mol.internal_coordinates),mol.coords,atol=3.e-14)
        reference=np.linalg.norm(mol.coords[1]-mol.coords[2])
        for which,displacements in [(None,np.array([[.02,-.01],[-.01,.03]])),([0],np.array([[.02],[-.03]]))]:
            coords=mol.get_displaced_coordinates(displacements,which=which,use_internals='convert',strip_embedding=True)
            self.assertEqual(coords.shape,(2,3,3))
            np.testing.assert_allclose(np.linalg.norm(coords[...,1,:]-coords[...,2,:],axis=-1),reference,atol=2.e-10)
        nested=mol.get_displaced_coordinates(np.zeros((2,3,2)),use_internals='convert')
        self.assertEqual(nested.shape,(2,3,3,3))

    def test_molecular_coordinate_jets_include_implicit_constraint_curvature(self):
        mol=self.water()
        x=np.asarray(mol.get_displaced_coordinates(np.array([.02,-.015]),use_internals='convert'))
        jac,hess=mol.embedding.get_cartesians_by_internals(order=2,coords=x,strip_embedding=True,reembed=False,allow_fd=False)
        self.assertEqual(jac.shape,(2,9))
        self.assertEqual(hess.shape,(2,2,9))
        q=mol.embedding.get_internals(coords=x,strip_embedding=True)
        direction=np.array([.3,-.2]);h=1.e-4
        def evaluate(u):return np.asarray(co.CoordinateSet(u,q.system,converter_options=q.converter_options).convert(mol.coords.system)).ravel()
        np.testing.assert_allclose(direction@jac,(evaluate(q+h*direction)-evaluate(q-h*direction))/(2*h),atol=2.e-8)
        np.testing.assert_allclose(np.einsum('i,j,ijo->o',direction,direction,hess),
            (evaluate(q+h*direction)-2*evaluate(q)+evaluate(q-h*direction))/h**2,atol=3.e-6)
        forward=mol.embedding.get_internals_by_cartesians(order=2,coords=x,strip_embedding=True,allow_fd=False)
        np.testing.assert_allclose(jac@forward[0],np.eye(2),atol=3.e-11)
        for term in nput.tensor_reexpand([jac,hess],forward,2)[1:]:
            np.testing.assert_allclose(term,0,atol=3.e-9)
        with self.assertRaisesRegex(ValueError,'explicit inverse'):
            mol.embedding.get_cartesians_by_internals(order=2,method='fast')

    def test_copying_displaced_molecule_preserves_free_labels_and_current_embedding(self):
        mol=self.water()
        displacement=np.array([.025,-.02])
        xyz=mol.get_displaced_coordinates(displacement,use_internals='convert')
        displaced=mol.modify(coords=xyz)
        np.testing.assert_allclose(displaced.internal_coordinates,displacement,atol=3.e-12)
        np.testing.assert_allclose(displaced.constraint_chart.reference,mol.constraint_chart.reference,atol=2.e-14)
        np.testing.assert_allclose(np.asarray(displaced.embedding.get_cartesians(coords=displaced.internal_coordinates)),np.asarray(xyz),atol=3.e-12)
        self.assertEqual(len(displaced.get_internals_by_cartesians(order=2,strip_embedding=True)),2)

    def test_nonlinear_omitted_function_distance_and_signed_torsion_constraints(self):
        mol=self.peroxide()
        chart=mol.constraint_chart
        self.assertEqual(chart.dimension,3)
        u=np.array([[.01,-.01,.015],[-.015,.01,-.01]])
        values=chart(u,order=3)
        constraints=nput.constraint_expansion(chart.constraints,values[0],order=3)
        np.testing.assert_allclose(constraints[0],chart.target+np.zeros((2,3)),atol=2.e-10)
        for t in nput.tensor_reexpand(values[1:],constraints[1:],3):
            np.testing.assert_allclose(t,0,atol=2.e-8)
        xyz=mol.get_displaced_coordinates(u,use_internals='convert')
        np.testing.assert_allclose(np.linalg.norm(xyz[...,0,:]-xyz[...,3,:],axis=-1),chart.target[0],atol=2.e-10)
        torsions=nput.pts_dihedrals(xyz[...,0,:],xyz[...,2,:],xyz[...,1,:],xyz[...,3,:])
        np.testing.assert_allclose(torsions,chart.target[1],atol=2.e-10)
        product=np.linalg.norm(xyz[...,0,:]-xyz[...,2,:],axis=-1)*np.linalg.norm(xyz[...,1,:]-xyz[...,3,:],axis=-1)
        np.testing.assert_allclose(product,chart.target[2],atol=3.e-10)
        j=mol.internal_coordinates.jacobian(mol.coords.system,order=[1,2,3],allow_fd=False)
        self.assertEqual(j[2].shape,(3,3,3,4,3))

    def test_user_spec_is_not_mutated(self):
        spec={'zmatrix':[[0,-1,-1,-1],[1,0,-1,-1],[2,0,1,-1]],'constraints':[(1,2)],
              'converter_options':{'use_rad':True}}
        before=copy.deepcopy(spec)
        mol=Molecule(['O','H','H'],np.array([[0.,0,0],[1.8,0,0],[-.5,1.7,0]]),internals=spec)
        _=mol.internal_coordinates
        self.assertEqual(spec,before)
        self.assertIn('constraint_reference',mol.embedding.internals)

    def test_alternate_queries_keep_the_original_chart(self):
        mol=self.water();original=mol.internal_coordinates.system
        displacements=np.array([[.03,-.02],[-.02,.035],[.01,.04],[-.04,-.015]])
        xyz=mol.get_displaced_coordinates(displacements,use_internals='convert')
        query=mol.embedding.get_internals(coords=xyz,strip_embedding=False)
        self.assertIs(query.system,original)
        np.testing.assert_allclose(query,displacements,atol=3.e-11)
        np.testing.assert_allclose(mol.embedding.get_cartesians(coords=query),xyz,atol=3.e-11)

    def test_alternate_jacobians_use_the_original_free_labels(self):
        mol=self.water();original=mol.internal_coordinates.system
        q=np.array([[.03,-.02],[-.02,.035],[.01,.04]])
        xyz=mol.get_displaced_coordinates(q,use_internals='convert')
        expected=co.CoordinateSet(q,original).jacobian(mol.coords.system,order=[1,2],allow_fd=False)
        actual=mol.embedding.get_cartesians_by_internals(order=2,coords=xyz,
            strip_embedding=True,reembed=False,allow_fd=False)
        for i,(left,right) in enumerate(zip(actual,expected)):
            right=right.reshape((len(q),)+(2,)*(i+1)+(9,))
            np.testing.assert_allclose(left,right,atol=3.e-10)

    def test_physical_zmatrix_cartesian_jets_match_energy_independent_differences(self):
        mol=self.peroxide().modify(internals=co.chain_zmatrix(4))
        coordinates=np.asarray(mol.coords)
        function=lambda x:np.asarray(mol.embedding.get_internals(
            coords=x.reshape(x.shape[:-1]+(4,3)),strip_embedding=True))
        expected=FiniteDifferenceDerivative(function,function_shape=((12,),(6,)),
            mesh_spacing=1.e-3,stencil=5).derivatives(coordinates.ravel()).derivative_tensor([1,2])
        actual=mol.embedding.get_internals_by_cartesians(order=2,strip_embedding=True)
        for left,right in zip(actual,expected):np.testing.assert_allclose(left,right,atol=2.e-6,rtol=2.e-5)

    def test_physical_jets_remain_available_through_the_cache_api(self):
        mol=self.water().modify(internals=co.chain_zmatrix(3))
        self.assertEqual(mol.embedding.get_internals_by_cartesians(strip_embedding=True),[])
        actual=mol.embedding.get_internals_by_cartesians(order=2,strip_embedding=True)
        cached=mol.embedding.get_internals_by_cartesians(strip_embedding=True)
        self.assertEqual(len(cached),2)
        for left,right in zip(actual,cached):np.testing.assert_array_equal(left,right)


if __name__=='__main__':unittest.main()
