"""Angular metric and flat-measure kinetic energy conventions."""
import unittest
import numpy as np
from Psience.AnalyticModels import AnalyticKineticEnergyConstructor as K,AnalyticModel
import McUtils.Numputils as nput
from McUtils.Zachary import FiniteDifferenceDerivative

class RotationalMetricTests(unittest.TestCase):
    def test_polar_and_spherical_pseudopotentials(self):
        s=K.sym;r,theta,phi=s.symbols('r theta phi',positive=True);m=s.symbols('m',positive=True)
        polar=s.diag(1/m,1/(m*r*r))
        self.assertEqual(s.simplify(K.pseudopotential_from_metric([r,theta],polar)+1/(8*m*r*r)),0)
        sphere=s.diag(1/m,1/(m*r*r),1/(m*r*r*s.sin(theta)**2))
        actual=K.pseudopotential_from_metric([r,theta,phi],sphere)
        expected=-(1+1/s.sin(theta)**2)/(8*m*r*r)
        self.assertEqual(s.trigsimp(actual-expected),0)
    def test_euler_metric_matches_embedded_mass_metric(self):
        s=K.sym;q=s.symbols('a b c',real=True)
        # Three unequal fixed-origin moments from three unit point masses.
        positions=np.array([[1.,0.,0.],[0.,2.,0.],[0.,0.,3.]])
        moments=np.array([13.,10.,5.])
        symbolic=K.rigid_rotor_gmatrix(q,moments)
        functions=[[AnalyticModel.lambdify(q,symbolic[i,j]) for j in range(3)] for i in range(3)]
        def embedding(points):
            points=np.asarray(points);rot=np.moveaxis(np.asarray(nput.euler_matrix(np.moveaxis(points,-1,0),'xyz')),(0,1),(-2,-1))
            return np.einsum('...ij,nj->...ni',rot,positions).reshape(points.shape[:-1]+(9,))
        for point in [np.array([.2,-.3,.4]),np.array([-.5,.4,-.2])]:
            jac=FiniteDifferenceDerivative(embedding,function_shape=((3,),(9,)),stencil=5).derivatives(point,mesh_spacing=1e-4).derivative_tensor(1).T
            cov=nput.metric_tensor(jac,masses=np.ones(3))
            actual=np.array([[float(f(point)) for f in row] for row in functions])
            np.testing.assert_allclose(actual,np.linalg.inv(cov),atol=1e-10,rtol=1e-8)
    def test_flat_measure_operator_equals_laplace_beltrami(self):
        s=K.sym;r,t=s.symbols('r t',positive=True);coordinates=[r,t]
        G=s.Matrix([[1,0],[0,1/r**2]]);w=r
        psi=s.exp(-r*r)*(1+s.sin(t));chi=s.sqrt(w)*psi
        laplace=-sum(s.diff(w*sum(G[i,j]*s.diff(psi,coordinates[j]) for j in range(2)),coordinates[i]) for i in range(2))/(2*w)
        flat=-sum(s.diff(sum(G[i,j]*s.diff(chi,coordinates[j]) for j in range(2)),coordinates[i]) for i in range(2))/2+K.pseudopotential_from_metric(coordinates,G)*chi
        self.assertEqual(s.simplify(s.sqrt(w)*laplace-flat),0)
if __name__=='__main__':unittest.main()
