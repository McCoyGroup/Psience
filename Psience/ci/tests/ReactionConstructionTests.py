"""
`Psience.Reactions.Reaction` construction: the constructor only stores state, and complex preparation
(atom mapping, fragment expansion, placing reactants at the product geometry, optimization, alignment)
happens in `from_molecules`/`from_smiles` or the follow-up methods. Run only this file.
"""
import unittest
import warnings

import numpy as np
from numpy.testing import assert_allclose

from Psience.Molecools import Molecule
from Psience.Reactions import Reaction, ProfileGenerator, CompositeProfileGenerator

DA = 'C=CC=C.C=C>>C1=CCCCC1'


def interfragment_distance(mol):
    frags = mol.fragment_indices
    return min(
        np.min(np.linalg.norm(mol.coords[frags[i]][:, None] - mol.coords[frags[j]][None], axis=-1))
        for i in range(len(frags)) for j in range(i + 1, len(frags))
    )


def model_evaluator(calls=None):
    # a one-atom double well with minima at x = -1, 1 along y = .6 x^2 (as in CompositeProfileTests)
    def potential(coords, order=0):
        if calls is not None:
            calls.append(order)
        x, y, z = np.moveaxis(coords[..., 0, :], -1, 0)
        residual = y - .6 * x ** 2
        if order == 0:
            return (x ** 2 - 1) ** 2 + 2 * residual ** 2 + z ** 2 / 2
        if order == 1:
            return np.stack([4 * x * (x * x - 1) - 4.8 * x * residual, 4 * residual, z], axis=-1)
        hessian = np.zeros(x.shape + (3, 3))
        hessian[..., 0, 0] = 12 * x * x - 4 - 4.8 * residual + 5.76 * x * x
        hessian[..., 0, 1] = hessian[..., 1, 0] = -4.8 * x
        hessian[..., 1, 1] = 4
        hessian[..., 2, 2] = 1
        return hessian
    return dict(potential_function=potential, analytic_derivative_order=2,
                distance_units='BohrRadius', property_units='Hartrees', reembed_cartesians=False)


def model_atom(x, calls=None):
    return Molecule(['H'], [[x, .6 * x ** 2, 0.]], bonds=[], guess_bonds=False,
                    energy_evaluator=model_evaluator(calls))


def formed_bonds(rxn):
    formed = np.sort(np.asarray(rxn.get_reaction_core().formed), axis=1)
    return {tuple(b) for b in formed.tolist()}


class ReactionConstructionTests(unittest.TestCase):

    def test_constructor_only_stores_state(self):
        a = Molecule.from_string('CCO', 'smi')
        b = a.modify(coords=a.coords + np.random.default_rng(0).normal(scale=.3, size=a.coords.shape))
        rxn = Reaction([a], [b], energy_evaluator='rdkit', profile_generator='neb')
        # the complexes are the given structures, not the product geometry or a realignment
        self.assertIs(rxn.reactant_complex, a)
        self.assertIs(rxn.product_complex, b)
        self.assertEqual(rxn.energy_evaluator, 'rdkit')
        self.assertEqual(rxn.profile_generator, 'neb')
        self.assertIsNone(rxn.atom_mapping)

    def test_concatenation(self):
        na = Molecule.from_string('[Na+]', 'smi')
        cl = Molecule.from_string('[Cl-]', 'smi')
        cplx = Reaction.concatenate_molecules([na, cl])
        self.assertEqual(tuple(cplx.atoms), ('Na', 'Cl'))
        self.assertEqual(cplx.charge, 0)
        self.assertEqual(len(cplx.fragment_indices), 2)  # no bonds at all used to crash
        bd = Molecule.from_string('C=CC=C', 'smi')
        cplx = Reaction.concatenate_molecules([bd, na])
        self.assertEqual(len(cplx.atoms), 11)
        self.assertEqual(cplx.charge, 1)
        self.assertEqual(len(cplx.bonds), len(bd.bonds))

    def test_from_smiles(self):
        # (smiles, number of new bonds between heavy atoms)
        cases = {
            DA: 2,
            'C1=CC=CC1.C=C>>C1=CC2CCC1C2': 2,
            'C1=CC=CC1.C1=CC=CC1>>C1=CC2C3C=CC(C3)C2C1': 2,
            'C=C.C=C.C=C>>C1CCCCC1': 3,
            'C1=CCCCC1>>C=CC=C.C=C': 0,
            'CCCC>>CCCC': 0,
        }
        for smi, n_formed in cases.items():
            with self.subTest(smiles=smi):
                rxn = Reaction.from_smiles(smi)
                rc, pc = rxn.reactant_complex, rxn.product_complex
                self.assertEqual(tuple(rc.atoms), tuple(pc.atoms))
                self.assertTrue(np.all(np.isfinite(rc.coords)))
                heavy = {(i, j) for i, j in formed_bonds(rxn) if rc.atoms[i] != 'H' and rc.atoms[j] != 'H'}
                self.assertEqual(len(heavy), n_formed)
                for cplx in (rc, pc):  # fragments are pushed at least 5 Bohr apart by default
                    if len(cplx.fragment_indices) > 1:
                        self.assertGreater(interfragment_distance(cplx), 5 - 1e-6)

    def test_mapped_smiles(self):
        rxn = Reaction.from_smiles('[H:1][C:2]#[N:3]>>[C-:2]#[N+:3][H:1]')
        self.assertEqual(formed_bonds(rxn), {(0, 2)})  # atoms ordered by map number: H moves from C (1) to N (2)
        rxn = Reaction.from_smiles('[Cl-:1].[CH3:2][Br:3]>>[Cl:1][CH3:2].[Br-:3]')
        self.assertEqual((rxn.reactant_complex.charge, rxn.product_complex.charge), (-1, -1))
        self.assertEqual(formed_bonds(rxn), {(0, 1)})
        with self.assertRaises(ValueError):  # bonds break and form within species: needs a mapping
            Reaction.from_smiles('[Cl-].CBr>>ClC.[Br-]')

    def test_preparation_options(self):
        rxn = Reaction.from_smiles(DA, use_product_structure=False, energy_evaluator='rdkit', optimize=True)
        self.assertEqual(tuple(rxn.reactant_complex.atoms), tuple(rxn.product_complex.atoms))
        grad = rxn.reactant_complex.calculate_energy(evaluator='rdkit', order=1)[1]
        self.assertLess(np.max(np.abs(grad)), 1e-4)
        for method in ['nearest', 'attractive', 'centroid', None]:
            with self.subTest(method=method):
                rxn = Reaction.from_smiles(DA, fragment_expansion_method=method)
                self.assertTrue(np.all(np.isfinite(rxn.reactant_complex.coords)))
        rxn = Reaction.from_smiles(DA, fragment_expansion_method='centroid', min_distance=.4, add_radius=False,
                                   expansion_factor=.01)
        self.assertEqual(len(rxn.reactant_complex.fragment_indices), 2)

    def test_follow_ups_return_new_reactions(self):
        bd = Molecule.from_string('C=CC=C', 'smi')
        et = Molecule.from_string('C=C', 'smi')
        ch = Molecule.from_string('C1=CCCCC1', 'smi')
        rxn = Reaction([bd, et], [ch])
        mapped = rxn.map_atoms()
        self.assertIsNot(mapped, rxn)
        self.assertIsNone(rxn.atom_mapping)
        self.assertEqual(tuple(mapped.reactant_complex.atoms), tuple(ch.atoms))
        placed = mapped.place_reactants_from_products()
        self.assertGreater(interfragment_distance(placed.reactant_complex), 5 - 1e-6)
        assert_allclose(np.asarray(mapped.reactant_complex.coords),
                        np.asarray(Reaction.concatenate_molecules([bd, et]).coords)[mapped.atom_mapping])
        aligned = placed.align()
        self.assertEqual(aligned.reactant_complex.coords.shape, placed.reactant_complex.coords.shape)
        with self.assertRaises(ValueError):  # unmapped complexes can't be placed or aligned
            rxn.place_reactants_from_products()
        with self.assertRaises(ValueError):
            rxn.map_atoms(atom_mapping=np.arange(16)[::-1])  # pairs different elements
        explicit = Reaction([bd, et], [ch], atom_mapping=mapped.atom_mapping)
        self.assertEqual(tuple(explicit.reactant_complex.atoms), tuple(ch.atoms))

    def test_profile_generators(self):
        rxn = Reaction.from_smiles(DA, energy_evaluator='rdkit')
        neb = rxn.get_profile_generator('neb')
        self.assertIsInstance(neb, ProfileGenerator.get_profile_generators()["neb"])
        self.assertEqual(neb._energy_evaluator, 'rdkit')  # passed on from the reaction
        path = rxn.get_profile_generator('reaction-path')  # needs one atom order on both ends
        self.assertEqual(path.natoms, len(rxn.reactant_complex.atoms))
        interp = rxn.get_profile_generator('interpolate')  # takes no evaluator
        self.assertIsInstance(interp, ProfileGenerator.get_profile_generators()["interpolate"])
        images = interp.generate(num_images=4)
        self.assertGreaterEqual(len(images), 2)

    def test_optional_evaluators_are_not_overridden(self):
        rxn = Reaction([model_atom(-1.)], [model_atom(1.)], energy_evaluator=model_evaluator())
        # IRC falls back on the transition state's own evaluator
        irc = rxn.get_profile_generator('irc', transition_state=model_atom(0.))
        self.assertIsNone(irc._energy_evaluator)
        # a composite pipeline keeps its registered default evaluator
        registered = model_evaluator()
        CompositeProfileGenerator.register_pipeline('test-reaction-default-evaluator', ['reaction-path'],
                                                    defaults=dict(options=dict(energy_evaluator=registered)))
        composite = rxn.get_profile_generator('test-reaction-default-evaluator')
        self.assertIs(composite.configuration['defaults']['options']['energy_evaluator']['potential_function'],
                      registered['potential_function'])

    def test_reaction_runs_a_composite_pipeline(self):
        coarse_calls, fine_calls = [], []
        coarse, fine = model_evaluator(coarse_calls), model_evaluator(fine_calls)
        rxn = Reaction([model_atom(-1.)], [model_atom(1.)], energy_evaluator=model_evaluator())

        def displace(coords, displacement):
            result = coords.copy()
            result[..., 0, 0] += displacement[0]
            return result

        def projection(coords):
            return np.diag([0., 1., 1.])

        generator = rxn.get_profile_generator(
            'scan-neb-ts-irc',
            defaults=dict(generate_options=dict(optimizer_settings=dict(logger=False))),
            option_sets=dict(coarse=dict(options=dict(energy_evaluator=coarse)),
                             fine=dict(options=dict(energy_evaluator=fine))),
            stage_options=dict(
                scan=dict(inherit='coarse', options=dict(scan_values=[0., 2., 9], scan_coordinates=(displace, projection)),
                          generate_options=dict(orthogonal_projection_generator=projection, method='quasi-newton',
                                                tol=1e-7, max_iterations=100, prevent_oscillations=False)),
                neb=dict(inherit='coarse', options=dict(remove_rigid_motion=False),
                         generate_options=dict(step_finder_options=dict(step_size=.01),
                                               optimizer_settings=dict(max_iterations=1500, tol=3e-3))),
                ts=dict(inherit='fine', options=dict(remove_rigid_motion=False),
                        generate_options=dict(optimizer_settings=dict(max_iterations=100, tol=1e-8))),
                irc=dict(inherit='fine', options=dict(remove_translation_rotations=False),
                         generate_options=dict(optimizer_settings=dict(max_iterations=300, tol=1e-5)))
            )
        )
        images, info = generator.generate(return_info=True)
        self.assertTrue(info['converged'], info)
        self.assertEqual([s['name'] for s in info['stages']], ['scan', 'neb', 'ts', 'irc'])
        self.assertTrue(coarse_calls)
        self.assertIn(2, fine_calls)
        coords = np.asarray([image.coords for image in images])[:, 0]
        assert_allclose(sorted(coords[[0, -1], 0]), [-1., 1.], atol=1e-4)

    def test_checkpointed_pipeline_resumes_in_process(self):
        import os
        import tempfile
        rxn = Reaction.from_smiles(DA)
        stages = [dict(name='a', profile_generator='interpolate', generate_options=dict(num_images=3)),
                  dict(name='b', profile_generator='interpolate', generate_options=dict(num_images=3))]
        generator = rxn.get_profile_generator('composite', stages=stages)
        with tempfile.TemporaryDirectory() as tmp:
            checkpoint = os.path.join(tmp, 'profile.nptar')
            generator.generate(return_info=True, checkpoint=checkpoint)
            # needs stable function fingerprints (McUtils): the first stage is reused, not rejected as changed
            _, info = generator.generate(return_info=True, checkpoint=checkpoint, resume_from='b')
        self.assertTrue(info['stages'][0]['checkpoint_reused'])

    def test_expansion_methods(self):
        two = [np.array([0]), np.array([1])]
        for d0 in [0., 2., 3.]:  # close or coinciding fragments are pushed apart, not together
            x = np.array([[0, 0, 0.], [0, 0, d0]])
            for name in ['attractive', 'nearest']:
                with self.subTest(method=name, distance=d0):
                    y = Reaction.get_expansion_methods()[name](two, x)
                    self.assertGreater(np.linalg.norm(y[1] - y[0]), 4.)
        four = [np.array([i]) for i in range(4)]  # more fragment pairs than fragments
        x = np.array([[0, 0, 0.], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
        y = Reaction.get_expansion_methods()['centroid'](four, x)
        self.assertTrue(np.all(np.isfinite(y)))


if __name__ == '__main__':
    unittest.main()
