"""Energy pruning honors requested thresholds through the public constructor."""
import unittest
import numpy as np
from Psience.DGB import DGB

class DGBPotentialPruningTests(unittest.TestCase):
    def test_explicit_cutoffs_change_retained_centers(self):
        centers=np.arange(-2.,3.)[:,None]
        potential=lambda q,deriv_order=None:.001*np.sum(q*q,axis=-1)
        counts=[]
        for cutoff in [.002,.01]:
            model=DGB.construct(centers,potential,masses=[1.],alphas=1.,logger=False,
                optimize_centers={'method':'energy-cutoff','cutoff':cutoff})
            kept=np.asarray(model.gaussians.coords.centers).reshape(-1)
            np.testing.assert_array_equal(kept,[-1.,0.,1.] if cutoff==.002 else centers[:,0])
            counts.append(len(kept))
        self.assertEqual(counts,[3,5])

    def test_default_cutoff_and_unpruned_limit(self):
        centers=np.arange(-4.,5.)[:,None]
        potential=lambda q,deriv_order=None:.001*np.sum(q*q,axis=-1)
        default=DGB.construct(centers,potential,masses=[1.],alphas=1.,logger=False,
            optimize_centers='energy-cutoff')
        np.testing.assert_array_equal(np.asarray(default.gaussians.coords.centers).reshape(-1),np.arange(-2.,3.))
        original=DGB.construct(centers,potential,masses=[1.],alphas=1.,logger=False)
        all_kept=DGB.construct(centers,potential,masses=[1.],alphas=1.,logger=False,
            optimize_centers={'method':'energy-cutoff','cutoff':1.})
        np.testing.assert_allclose(original.S,all_kept.S,atol=1e-14)
        np.testing.assert_allclose(original.T,all_kept.T,atol=1e-14)

if __name__=='__main__':unittest.main()
