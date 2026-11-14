import unittest
import numpy as np
from McUtils.Data import PotentialData
from Psience.AIMD import AIMDSimulator, PairwisePotential, CoarseGrainedMapping
from Psience.Molecools import Molecule


def finite_difference_force(energy, coords, h=1.e-6):
    result = np.zeros_like(coords)
    for index in np.ndindex(coords.shape):
        plus, minus = coords.copy(), coords.copy()
        plus[index] += h
        minus[index] -= h
        result[index] = -(energy(plus) - energy(minus)) / (2*h)
    return result


class ManyBodyMDTests(unittest.TestCase):
    def test_legacy_site_energy_and_pair_counting(self):
        coords = np.array([[0., 0., 0.], [1., 0., 0.], [3., 0., 0.]])
        potential = PairwisePotential(lambda r: r*r, lambda r: 2*r)
        np.testing.assert_allclose(potential(coords), [10., 5., 13.])
        self.assertEqual(potential.energy(coords), 14.)
        np.testing.assert_allclose(potential.forces(coords), [[8, 0, 0], [2, 0, 0], [-10, 0, 0]])
        for n in (0, 1):
            self.assertEqual(potential.energy(coords[:n]), 0)
            np.testing.assert_array_equal(potential.forces(coords[:n]), np.zeros((n, 3)))

    def test_callable_derivative_protocol(self):
        class Potential:
            def __call__(self, r, k=1.): return .5*k*r*r
            def deriv(self): return lambda r, k=1.: k*r
        potential = PairwisePotential(Potential(), parameters={'k': 3.})
        np.testing.assert_allclose(potential.forces([[0., 0., 0.], [2., 0., 0.]]), [[6, 0, 0], [-6, 0, 0]])

    def test_lennard_jones_parameters_and_radial_derivatives(self):
        lj = PotentialData['LennardJonesPotential']
        sigma, epsilon = 1.3, .7
        minimum = sigma*2**(1/6)
        energy, first, second = lj(np.array([minimum]), sigma=sigma, epsilon=epsilon, deriv_order=2)
        np.testing.assert_allclose(energy, [-epsilon])
        np.testing.assert_allclose(first, 0., atol=1.e-13)
        self.assertGreater(second[0], 0)
        r, h = np.array([1.1, 1.8, 2.3]), 1.e-5
        f = lambda r: lj(r, sigma=sigma, epsilon=epsilon, deriv_order=2)
        np.testing.assert_allclose(f(r)[1], (f(r+h)[0]-f(r-h)[0])/(2*h), rtol=2.e-8)
        np.testing.assert_allclose(f(r)[2], (f(r+h)[1]-f(r-h)[1])/(2*h), rtol=2.e-8)

    def test_type_mixing_and_pair_override(self):
        types = ['A', 'B', 'A']
        options = dict(particle_types=types, type_parameters={'A': {'sigma': 1., 'epsilon': .25},
                                                             'B': {'sigma': 2., 'epsilon': 1.}},
                       mixing_rules={'sigma': 'arithmetic', 'epsilon': 'geometric'},
                       pair_parameters={('B', 'A'): {'sigma': 1.4}})
        potential = PairwisePotential('LennardJonesPotential', **options)
        coords = np.array([[0., 0, 0], [1.8, 0, 0], [4.1, 0, 0]])
        expected = 0.
        for i, j in ((0, 1), (0, 2), (1, 2)):
            sigma, epsilon = (1., .25) if types[i] == types[j] else (1.4, .5)
            s = (sigma/np.linalg.norm(coords[i]-coords[j]))**6
            expected += 4*epsilon*(s*s-s)
        np.testing.assert_allclose(potential.energy(coords), expected)
        np.testing.assert_allclose(potential.forces(coords), finite_difference_force(potential.energy, coords), atol=1.e-8)
        options.pop('mixing_rules')
        with self.assertRaisesRegex(ValueError, 'mixing'):
            PairwisePotential('LennardJonesPotential', **options).energy(coords)

    def test_sparse_batched_switched_forces_against_independent_energy(self):
        rng = np.random.default_rng(915)
        coords = rng.normal(size=(2, 3, 9, 3)) * 1.3
        # Use a nonsingular harmonic radial interaction to cover dense clusters.
        potential = PairwisePotential(lambda r, k: .5*k*r*r, lambda r, k: k*r,
                                      parameters={'k': .7}, cutoff=2.5, switch_start=1.5,
                                      skin=.4, exclusions=[(0, 1)])
        def reference(x):
            value = 0.
            for i in range(len(x)):
                for j in range(i+1, len(x)):
                    if (i, j) == (0, 1): continue
                    r = np.linalg.norm(x[i]-x[j])
                    if r >= 2.5: continue
                    t = np.clip((r-1.5), 0., 1.)
                    value += .35*r*r*(1-10*t**3+15*t**4-6*t**5)
            return value
        energies, forces = potential.energy_and_forces(coords)
        self.assertEqual(energies.shape, (2, 3))
        self.assertEqual(forces.shape, coords.shape)
        for index in np.ndindex(coords.shape[:-2]):
            np.testing.assert_allclose(energies[index], reference(coords[index]), atol=1.e-13)
            np.testing.assert_allclose(forces[index], finite_difference_force(reference, coords[index]), atol=2.e-8)
        np.testing.assert_allclose(forces.sum(axis=-2), 0., atol=2.e-14)
        # Change particle count, then return to the original batch shape.
        potential.forces(coords[..., :4, :])
        np.testing.assert_allclose(potential.forces(coords), forces)

    def test_fixed_pairs_exclusions_and_periodic_geometry(self):
        potential = PairwisePotential(lambda r: r*r, lambda r: 2*r, pairs=[(0, 1), (1, 2)],
                                      exclusions=[(2, 1)], cutoff=2., box=[10., 12., 14.])
        coords = np.array([[.1, 0., 0.], [9.8, 0., 0.], [9., 0., 0.]])
        np.testing.assert_allclose(potential.energy(coords), .09, atol=1.e-14)
        np.testing.assert_allclose(potential.forces(coords), [[-.6, 0, 0], [.6, 0, 0], [0, 0, 0]], atol=1.e-14)
        sparse = PairwisePotential(lambda r: r*r, lambda r: 2*r, exclusions=[(1, 2), (0, 2)], cutoff=2., box=10.)
        np.testing.assert_allclose(sparse.forces(coords), potential.forces(coords), atol=1.e-14)

    def test_switch_matches_energy_gradient_and_vanishes_at_cutoff(self):
        potential = PairwisePotential('LennardJonesPotential', cutoff=3., switch_start=2.)
        for r in (1.4, 2., 2.4, 2.999, 3., 3.2):
            coords = np.array([[0., 0, 0], [r, 0, 0]])
            np.testing.assert_allclose(potential.forces(coords), finite_difference_force(potential.energy, coords), atol=2.e-8)
        self.assertEqual(potential.energy([[0, 0, 0], [3, 0, 0]]), 0)

    def test_invalid_pair_specs_and_overlaps(self):
        for pairs in ([(0, 0)], [(0, 1), (1, 0)], [(0., 1.)], [(-1, 2)]):
            with self.assertRaises(ValueError): PairwisePotential(lambda r: r, pairs=pairs)
        with self.assertRaises(ValueError): PairwisePotential(lambda r: r, box=10.)
        with self.assertRaises(ValueError): PairwisePotential(lambda r: r, cutoff=1., switch_start=1.)
        with self.assertRaises(ValueError): PairwisePotential(lambda r: r).forces(np.zeros((2, 3)))
        with self.assertRaises(ValueError): PairwisePotential(lambda r: r, pairs=[(0, 2)]).energy(np.ones((2, 3)))
        with self.assertRaises(ValueError): PairwisePotential(lambda r: r, particle_types=['A']).energy(np.ones((2, 3)))

    def test_coarse_mapping_momentum_force_and_chain_rule(self):
        rng = np.random.default_rng(23)
        mapping = CoarseGrainedMapping([[2, 0], [1, 3]], [2., 3., 5., 7.])
        coords = rng.normal(size=(3, 4, 3))
        velocities = rng.normal(size=coords.shape)
        forces = rng.normal(size=coords.shape)
        np.testing.assert_allclose(mapping.masses, [7., 10.])
        mapped = mapping.map_positions(coords)
        np.testing.assert_allclose(mapped[:, 0], (2*coords[:, 0]+5*coords[:, 2])/7)
        np.testing.assert_allclose((mapping.map_velocities(velocities)*mapping.masses[:, None]).sum(axis=-2),
                                   (velocities*mapping.atom_masses[:, None]).sum(axis=-2))
        np.testing.assert_allclose(mapping.map_forces(forces).sum(axis=-2), forces.sum(axis=-2))
        # A genuinely nonadditive bead energy, without forcing it into PairwisePotential.
        def energy(x):
            r = mapping.map_positions(x)
            return .5*np.sum(r*r) + .2*np.sum(r[0]*r[1])**2
        r = mapped[0]
        bead_force = -r - .4*np.sum(r[0]*r[1])*r[::-1]
        pulled = mapping.pullback_forces(bead_force)
        np.testing.assert_allclose(pulled, finite_difference_force(energy, coords[0]), atol=1.e-9)
        np.testing.assert_allclose(mapping.map_forces(pulled), bead_force)

    def test_coarse_from_molecule_and_validation(self):
        molecule = Molecule(['O', 'H', 'H'], [[0., 0., 0.], [1.8, 0., 0.], [-.4, 1.7, 0.]],
                            bonds=[(0, 1, 1), (0, 2, 1)])
        mapping = CoarseGrainedMapping.from_molecule(molecule)
        self.assertEqual(len(mapping.groups), 1)
        np.testing.assert_allclose(mapping.masses.sum(), molecule.atomic_masses.sum())
        for groups in ([[0, 1]], [[0, 1], [1, 2]], [[0], [], [1, 2]], [[0.], [1, 2]]):
            with self.assertRaises(ValueError): CoarseGrainedMapping(groups, [1., 2., 3.])

    def test_bead_md_uses_existing_integrator_and_conserves_energy(self):
        mapping = CoarseGrainedMapping([[0, 1], [2, 3]], [1., 2., 1., 2.])
        positions = np.array([[-.7, 0., 0.], [-.6, 0, 0], [.6, 0, 0], [.7, 0, 0]])
        velocities = np.array([[0., .02, 0], [0, .02, 0], [0, -.02, 0], [0, -.02, 0]])
        potential = PairwisePotential(lambda r: .5*(r-1.)**2, lambda r: r-1., cutoff=3., switch_start=2., skin=.2)
        errors = []
        for timestep, steps in ((.005, 400), (.0025, 800)):
            sim = mapping.setup_AIMD(positions, potential.forces, velocities=velocities, timestep=timestep,
                                     track_velocities=True, track_kinetic_energy=True)
            self.assertIsInstance(sim, AIMDSimulator)
            initial = potential.energy(sim.coords) + sim.kinetic_energies[0]
            sim.propagate(steps)
            final = potential.energy(sim.coords) + sim.kinetic_energies[-1]
            errors.append(abs(float((final-initial).item())))
            self.assertEqual(sim.coords.shape, (1, 2, 3))
        self.assertLess(errors[1], .3*errors[0])  # second-order integration error
        np.testing.assert_allclose(final, initial, rtol=2.e-6)


if __name__ == '__main__':
    unittest.main()
