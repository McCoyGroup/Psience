import unittest
import numpy as np
from Psience.AnalyticModels import AnalyticModel
from McUtils.Data import UnitsData

class AnalyticModelSpectrumTests(unittest.TestCase):
    def test_dimensionless_rotation_diagonalizes_potential_and_metric(self):
        q1=AnalyticModel.r(0,1);q2=AnalyticModel.r(2,3)
        f=np.array([[.5,.06],[.06,.3]])
        model=AnalyticModel([q1,q2],.5*f[0,0]*q1*q1+f[0,1]*q1*q2+.5*f[1,1]*q2*q2,
            values={q1:0.,q2:0.,AnalyticModel.m(0):1800.,AnalyticModel.m(1):20000.,
                    AnalyticModel.m(2):2500.,AnalyticModel.m(3):30000.})
        rotated,frequencies=model.to_normal_modes()
        np.testing.assert_allclose(rotated.v(order=2,evaluate=True)[2],np.diag(frequencies),atol=1.e-13)
        np.testing.assert_allclose(rotated.g(evaluate=True)[0],np.diag(frequencies),atol=1.e-13)
        q=np.array([[0.,0.],[.2,-.3]])
        potential=rotated.get_DVR_parameters()['potential_function']
        np.testing.assert_allclose(potential(q),.5*np.sum(q*q*frequencies,axis=1),atol=1.e-13)

    def test_explicit_normal_coordinate_dipole_reaches_wavefunctions(self):
        import sympy as sym
        coords=[AnalyticModel.r(2*i,2*i+1) for i in range(3)]
        frequencies=[.012,.009,.0163];depths=[.2,.24,.3];alpha=1.4
        values={};potential=0
        for i,(q,omega,depth) in enumerate(zip(coords,frequencies,depths)):
            equilibrium=1.8+.2*i
            inverse_mass=omega**2/(2*depth*alpha**2)
            values.update({q:equilibrium,AnalyticModel.m(2*i):2/inverse_mass,
                AnalyticModel.m(2*i+1):2/inverse_mass})
            potential+=depth*(1-sym.exp(-alpha*(q-equilibrium)))**2
        model=AnalyticModel(coords,potential,dipole=[coords[0]-1.8,0,0],values=values)
        analyzer=model.run_VPT(states=1,logger=False,zero_element_warning=False)
        spectrum=analyzer.spectrum
        expected=(frequencies[0]-frequencies[0]**2/(2*depths[0]))*UnitsData.convert('Hartrees','Wavenumbers')
        index=int(np.argmin(abs(spectrum.frequencies-expected)))
        np.testing.assert_allclose(spectrum.frequencies[index],expected,rtol=1.e-9)
        self.assertTrue(np.all(np.isfinite(spectrum.intensities)))
        self.assertGreater(spectrum.intensities[index],0.)
