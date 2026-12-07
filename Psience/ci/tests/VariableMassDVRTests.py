import unittest
import numpy as np
from Psience.DVR import RingDVR,CartesianDVR,DirectProductDVR

class VariableMassDVRTests(unittest.TestCase):
    def test_self_consistent_modals_inherit_product_masses(self):
        from Psience.DVR import CartesianDVR, DirectProductDVR, SelfConsistentDVR
        masses=[2.,3.]
        base=DirectProductDVR([CartesianDVR(domain=(-7.,7.),divs=40) for _ in masses],
            mass=masses,potential_function=lambda q:np.sum(q*q,axis=-1)/2,logger=False)
        result=SelfConsistentDVR(base).run()
        for i,w in enumerate(result.wavefunctions):
            np.testing.assert_allclose(np.diff(w.energies[:3]),1/np.sqrt(masses[i]),atol=1.e-6)

    def test_cartesian_grid_is_centered_between_domain_boundaries(self):
        from Psience.DVR import CartesianDVR
        for divisions in [10, 11, 32]:
            dvr = CartesianDVR(domain=(-2., 3.), divs=divisions, mass=1., logger=False)
            grid = dvr.grid()
            self.assertEqual(len(grid), divisions-1)
            np.testing.assert_allclose(grid+grid[::-1], 1., atol=1.e-14)
            np.testing.assert_allclose([grid[0]+2.,3.-grid[-1]], 5./divisions, atol=1.e-14)
            kinetic = dvr.kinetic_energy(grid=grid,mass=1.)
            np.testing.assert_allclose(kinetic, kinetic[::-1,::-1], atol=1.e-14)

    def test_periodic_divergence_operator_and_hbar(self):
        dvr=RingDVR(domain=(-np.pi,np.pi),divs=65,logger=False)
        q=dvr.grid();g=lambda x:1+.2*np.cos(x);g2=lambda x:-.2*np.cos(x)
        for hb in [1.,1.7]:
            t=dvr.kinetic_energy(grid=q,g=g,g_deriv=g2,hb=hb)
            for mode in [1,2,5]:
                psi=np.sin(mode*q)
                expected=hb**2*(.5*g(q)*mode**2*psi+.1*mode*np.sin(q)*np.cos(mode*q))
                np.testing.assert_allclose(t@psi,expected,atol=2.e-12)

    def test_cartesian_and_single_product_agree_with_analytic_action(self):
        dvr=CartesianDVR(domain=(-9.,9.),divs=151,logger=False)
        q=dvr.grid();g=lambda x:1+.05*x*x;g2=lambda x:np.full_like(x,.1)
        psi=np.exp(-q*q/2)
        for hb in [1.,1.7]:
            t=dvr.kinetic_energy(grid=q,g=g,g_deriv=g2,hb=hb)
            expected=hb**2*.5*(g(q)*(1-q*q)+.1*q*q)*psi
            np.testing.assert_allclose(t@psi,expected,atol=1.e-11)
            product=DirectProductDVR([dvr],g=[[lambda x:g(x[:,0])]],g_deriv=[lambda x:g2(x[:,0])],logger=False)
            actual=product.kinetic_energy(grid=q[:,None],g=product.opts['g'],g_deriv=product.opts['g_deriv'],hb=hb)
            np.testing.assert_allclose(actual.toarray(),t,atol=1.e-12)
