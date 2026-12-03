"""Only the actual Pysis TS target may acquire optimizer convergence metadata."""
import inspect
import tempfile
import types
import unittest
from unittest import mock
import numpy as np
from Psience.Molecools import Molecule
from Psience.Reactions import ProfileGenerator
import McUtils.ExternalPrograms as external
profiles=inspect.getmodule(ProfileGenerator)

def molecule():
    return Molecule(['C']*4,np.array([[0.,0.,0.],[0.,2.5,0.],[4.,0.,0.],[4.,2.5,0.]]))


class TSMetadataTests(unittest.TestCase):
    def exercise(self,converged):
        base=[molecule() for _ in range(3)]
        geoms=[types.SimpleNamespace(cart_coords=np.asarray(m.coords).reshape(-1).copy()) for m in base]
        generator=profiles.PysisTSGenerator.__new__(profiles.PysisTSGenerator)
        generator._energy_evaluator=None;generator.opts={}
        generator.prep_images=mock.Mock(return_value=(base,geoms))
        optimizer=types.SimpleNamespace(is_converged=converged,cur_cycle=4)
        with tempfile.TemporaryDirectory() as work, \
             mock.patch.object(external,'patch_pysis_logging'), \
             mock.patch.object(external,'run_pysisyphus',return_value=(geoms[1],optimizer,None)):
            output=generator.generate(base_images=base,out_dir=work)
        self.assertEqual(len(output),3)
        self.assertNotIn('optimized',output[0].metadata.get('meta',{}))
        self.assertIs(output[1].metadata['meta']['optimized'],converged)
        self.assertEqual(output[1].metadata['meta']['optimization_cycles'],5)
        self.assertNotIn('optimized',output[2].metadata.get('meta',{}))

    def test_converged_target_is_labeled_without_labeling_untouched_images(self):
        self.exercise(True)

    def test_failed_target_retains_failed_convergence_status(self):
        self.exercise(False)


if __name__=='__main__':
    unittest.main()
