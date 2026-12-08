import unittest
import numpy as np
from Psience.Modes import ReactionPathModes
from Psience.Molecools import Molecule


class ReactionPathDirectionTests(unittest.TestCase):
    def test_explicit_direction_at_zero_gradient_uses_the_mass_metric(self):
        masses=np.array([1.,4.,16.]);root=np.repeat(np.sqrt(masses),3)
        direction=np.arange(1.,10.)
        unit=root*direction;unit/=np.linalg.norm(unit)
        K=np.diag(np.arange(1.,10.))
        H=K*root[:,None]*root[None,:]
        frequencies,modes,inverse=ReactionPathModes.get_rp_modes(np.zeros(9),H,masses,
            reaction_path=direction,zero_freq_cutoff=1.e-7)
        self.assertEqual(len(frequencies),9)
        self.assertAlmostEqual(frequencies[0]**2,unit@K@unit)
        mw_modes=root[:,None]*inverse.T
        np.testing.assert_allclose(mw_modes.T@mw_modes,np.eye(9),atol=1.e-12)
        np.testing.assert_allclose(abs(mw_modes[:,0]@unit),1.)
        np.testing.assert_allclose(mw_modes[:,1:].T@unit,0.,atol=1.e-12)
        P=np.eye(9)-np.outer(unit,unit)
        expected=np.linalg.eigvalsh(P@K@P)[1:]
        np.testing.assert_allclose(frequencies[1:]**2,expected,atol=1.e-12)

    def test_gradient_defined_curvature_is_a_mass_weighted_rayleigh_quotient(self):
        masses=np.array([1.,4.,16.]);root=np.repeat(np.sqrt(masses),3)
        gradient=np.arange(1.,10.);unit=gradient/root;unit/=np.linalg.norm(unit)
        K=np.diag(np.arange(1.,10.));H=K*root[:,None]*root[None,:]
        frequencies,_,_=ReactionPathModes.get_rp_modes(gradient,H,masses,zero_freq_cutoff=1.e-7)
        self.assertAlmostEqual(frequencies[0]**2,unit@K@unit)

    def test_molecular_saddle_retains_path_and_two_orthogonal_positive_modes(self):
        mol=Molecule(['O','H','H'],[[0.,0.,0.],[1.8,0.,0.],[-.45,1.7,0.]])
        root=np.repeat(np.sqrt(mol.atomic_masses),3)
        P=mol.get_translation_rotation_projector(mass_weighted=True)
        values,basis=np.linalg.eigh(P);basis=basis[:,values>.5]
        K=(basis*np.array([-1.e-6,2.e-6,3.e-6]))@basis.T
        H=K*root[:,None]*root[None,:]
        mol=mol.modify(potential_derivatives=[np.zeros(9),H])
        mode,status=ReactionPathModes.from_molecule(mol,use_internals=False,
            reaction_path=(basis[:,0]/root).reshape(3,3),return_status=True)
        self.assertTrue(status)
        np.testing.assert_allclose(mode.freqs,[-.001,np.sqrt(2.e-6),np.sqrt(3.e-6)],atol=1.e-12)
        mw_modes=mode.coords_by_modes*root
        np.testing.assert_allclose(mw_modes@mw_modes.T,np.eye(3),atol=1.e-12)
        with self.assertRaisesRegex(ValueError,'nonzero'):
            ReactionPathModes.from_molecule(mol,use_internals=False,reaction_path=np.zeros(9))
