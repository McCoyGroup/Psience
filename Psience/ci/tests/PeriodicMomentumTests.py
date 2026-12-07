"""Periodic and Cartesian momentum phases agree in mixed-coordinate kinetic energy."""
import unittest
import numpy as np
from Psience.DVR import RingDVR,CartesianDVR,DirectProductDVR


class PeriodicMomentumTests(unittest.TestCase):
    def test_periodic_momentum_differentiates_fourier_modes(self):
        dvr=RingDVR(domain=(-np.pi,np.pi),divs=17,logger=False)
        grid=dvr.grid();p=dvr.real_momentum(grid=grid)
        for frequency in [1,2,5,8]:
            np.testing.assert_allclose(p@np.sin(frequency*grid),-frequency*np.cos(frequency*grid),atol=3.e-13)
            np.testing.assert_allclose(p@np.cos(frequency*grid),frequency*np.sin(frequency*grid),atol=3.e-13)
        np.testing.assert_allclose(p,-p.T,atol=1.e-14)
        np.testing.assert_allclose(-p@p/2,dvr.get_kinetic_energy(grid=grid),atol=2.e-13)

    def test_mixed_periodic_cartesian_kinetic_coupling(self):
        cross=.12
        dvr=DirectProductDVR([RingDVR(divs=17),CartesianDVR(domain=(-8.,8.),divs=61)],
            mass=[1.,1.],g=[[1.,cross],[cross,1.]],g_deriv=[0,0],logger=False)
        result=dvr.run(potential_function=lambda q:np.zeros(len(q)),result='kinetic_energy')
        phi=result.grid[...,0];x=result.grid[...,1]
        wave=np.sin(phi)*np.exp(-x*x/2)
        exact=(.5*np.sin(phi)*(2-x*x)+cross*x*np.cos(phi))*np.exp(-x*x/2)
        actual=(result.kinetic_energy@wave.ravel()).reshape(wave.shape)
        np.testing.assert_allclose(actual,exact,atol=2.e-9)


if __name__=='__main__':unittest.main()
