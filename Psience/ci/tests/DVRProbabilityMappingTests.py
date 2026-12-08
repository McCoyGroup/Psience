"""Mapped DVR coefficient probabilities, including nonuniform PO grids."""
import unittest
import numpy as np
from Psience.DVR import DVRWavefunctions,CartesianDVR,PotentialOptimizedDVR

class DVRProbabilityMappingTests(unittest.TestCase):
    def test_nonuniform_grid_masses_are_not_multiplied_by_spacing(self):
        grid=np.array([-.9,-.2,.1,.8])[:,None]
        probability=np.array([.1,.2,.3,.4])
        wf=DVRWavefunctions(energies=[0.],wavefunctions=np.sqrt(probability)[:,None],grid=grid)
        field=wf.probability_distribution(lambda q:q,bins=4,range=[(-1.,1.)],states=0)
        np.testing.assert_allclose(field.values*field.element_volume,[.1,.2,.3,.4],atol=1e-14)
        self.assertAlmostEqual(field.integrate(method='sum'),1.)
        excluded=wf.probability_distribution(lambda q:q,bins=2,range=[(-.5,.5)],states=0)
        self.assertAlmostEqual(excluded.integrate(method='sum'),.5)
    def test_actual_potential_optimized_grid_and_two_particle_count(self):
        primitive=CartesianDVR(domain=(-6.,6.),divs=81,mass=1.,logger=False)
        modals=primitive.run(potential_function=lambda x:.5*x*x+.05*x**4,num_wfns=12).wavefunctions
        po=PotentialOptimizedDVR([modals],mass=1.,potential_function=lambda q:.5*q[:,0]**2+.05*q[:,0]**4,logger=False)
        wf=po.run(num_wfns=2).wavefunctions
        self.assertGreater(np.std(np.diff(wf.grid[0][:,0])),1e-3)
        first=wf.probability_distribution(lambda q:q,bins=30,range=[(-6.,6.)],states=[0,1])
        second=wf.probability_distribution(lambda q:-q,bins=30,range=[(-6.,6.)],states=[0,1])
        for a,b in zip(first,second):
            self.assertAlmostEqual(a.integrate(method='sum'),1.,places=12)
            self.assertAlmostEqual(b.integrate(method='sum'),1.,places=12)
            self.assertAlmostEqual((a.values+b.values).sum()*a.element_volume,2.,places=12)
    def test_invalid_mapping_and_bins(self):
        wf=DVRWavefunctions(energies=[0.],wavefunctions=np.ones((3,1))/np.sqrt(3),grid=np.arange(3.)[:,None])
        for mapping,bins in [(lambda q:q[:,0],3),(lambda q:q,1),(lambda q:q,[2.5])]:
            with self.assertRaises(ValueError):wf.probability_distribution(mapping,bins=bins)
if __name__=='__main__':unittest.main()
