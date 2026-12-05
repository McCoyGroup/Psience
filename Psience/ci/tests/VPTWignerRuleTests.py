"""2n+1 (Wigner) rules in the classic matrix VPT: energies, resonance blocks and properties."""
import inspect
import io
import itertools
import unittest
from pathlib import Path

import numpy as np

from McUtils.Scaffolding import Logger
from Psience.VPT2 import AnalyticVPTRunner, MatrixWignerRules, VPTRunner


class FermiModel:
    """Two oscillators with w1 ~ 2 w2, cubic/quartic couplings and a quadratic dipole."""

    def __init__(self, nb=18, seed=4):
        rng = np.random.default_rng(seed)
        w = np.array([.041, .0201])
        a = np.diag(np.sqrt(np.arange(1, nb)), 1)
        x1, eye = (a + a.T) / np.sqrt(2), np.eye(nb)
        self.X = [np.kron(x1, eye), np.kron(eye, x1)]
        grid = np.array(list(itertools.product(range(nb), repeat=2)))
        self.e0 = (grid + .5) @ w
        index = {tuple(s): i for i, s in enumerate(grid)}
        self.ground, self.block = [index[(0, 0)]], [index[(1, 0)], index[(0, 2)]]
        self.H1, self.H2 = self.op(self.sym(rng, 3, 3e-4)), self.op(self.sym(rng, 4, 1e-4))
        self.d1, self.d2 = self.op(np.array([.3, .2])), self.op(self.sym(rng, 2, .05))

    @staticmethod
    def sym(rng, rank, scale):
        t = np.zeros((2,) * rank)
        for idx in itertools.combinations_with_replacement(range(2), rank):
            v = rng.normal() * scale
            for p in set(itertools.permutations(idx)):
                t[p] = v
        return t

    def op(self, t):
        M = 0
        for idx in itertools.product(range(2), repeat=t.ndim):
            if t[idx]:
                m = self.X[idx[0]]
                for j in idx[1:]:
                    m = m @ self.X[j]
                M = M + t[idx] * m
        return M

    def rules(self, lam, order):
        return MatrixWignerRules([self.e0, lam * self.H1, lam ** 2 * self.H2], order)

    def dipole(self, lam):
        return self.d1 + lam * self.d2

    def exact(self, lam):
        E, U = np.linalg.eigh(np.diag(self.e0) + lam * self.H1 + lam ** 2 * self.H2)
        g = np.argmax(np.abs(U[self.ground[0]]))
        b = np.argsort(-np.sum(U[self.block] ** 2, axis=0))[:2]
        b = b[np.argsort(E[b])]
        mu = self.dipole(lam)
        return E[g], E[b], np.array([U[:, k] @ mu @ U[:, g] for k in b])


class MatrixWignerRuleTests(unittest.TestCase):
    model = FermiModel()
    lams = (.5, .25)

    def slope(self, errors):
        return np.log2(errors[0] / errors[1])

    def test_energies_follow_the_2n_plus_1_rule_with_a_resonance(self):
        for order in (2, 4):
            n = order // 2
            ground, block = [], []
            for lam in self.lams:
                eg, eb, _ = self.model.exact(lam)
                rules = self.model.rules(lam, order)
                ground.append(abs(sum(rules.hamiltonian_series(self.model.ground))[0, 0] - eg))
                block.append(np.max(np.abs(np.linalg.eigvalsh(sum(rules.hamiltonian_series(self.model.block))) - eb)))
            with self.subTest(order=order):
                self.assertGreater(self.slope(ground), 2 * n + 1.5)
                self.assertGreater(self.slope(block), 2 * n + 1.5)

    def test_lagrangian_transition_moments_follow_the_2n_plus_1_rule(self):
        for order in (2, 4):
            n = order // 2
            plain, corrected = [], []
            for lam in self.lams:
                _, _, tm = self.model.exact(lam)
                rules = self.model.rules(lam, order)
                mu = self.model.dipole(lam)
                p, _, _ = rules.transition_moments(mu, self.model.ground, self.model.block, lagrangian=False)
                c, _, _ = rules.transition_moments(mu, self.model.ground, self.model.block, lagrangian=True)
                plain.append(np.max(np.abs(np.abs(p[:, 0]) - np.abs(tm))))
                corrected.append(np.max(np.abs(np.abs(c[:, 0]) - np.abs(tm))))
            with self.subTest(order=order):
                self.assertGreater(self.slope(corrected), 2 * n + 1.5)
                self.assertLess(corrected[-1], plain[-1])

    def test_fourth_order_block_matches_the_full_recurrence(self):
        rules = self.model.rules(.5, 4)
        _, F = rules.columns(self.model.block, order=4)
        np.testing.assert_allclose(np.linalg.eigvalsh(sum(rules.hamiltonian_series(self.model.block))),
                                   np.linalg.eigvalsh(sum(F)), atol=1e-14)


class PropertySeriesTests(unittest.TestCase):
    """`WignerPropertySeries` coefficients against the full-order block recurrence (explicit matrices)."""

    @staticmethod
    def model(order, size=60, seed=5):
        rng = np.random.default_rng(seed + order)
        e0 = np.sort(rng.uniform(0, 10, size))
        e0[3] = e0[2] + .05  # a quasi-degenerate pair

        def sym(scale):
            a = rng.normal(size=(size, size)) * scale
            return (a + a.T) / 2
        H = [np.diag(e0)] + [sym(.3 / p) for p in range(1, order + 1)]
        mu = [[sym(1.)] + [sym(.2) for _ in range(order)] for _ in range(3)]
        return H, mu

    @staticmethod
    def full(engine, mu, lower, upper, order):
        CI = engine.columns(lower, order=order)[0]
        CF = engine.columns(upper, order=order)[0]
        return [[sum(CI[a] @ mu[ax][c] @ CF[q - a - c].T for c in range(q + 1) for a in range(q - c + 1))
                 for q in range(order + 1)] for ax in range(3)]

    def test_coefficients_are_exact_through_2n_plus_1(self):
        from Psience.VPT2.Corrections import WignerPropertySeries
        for order in (3, 4, 5):
            H, mu = self.model(order)
            n = order // 2
            engine = MatrixWignerRules(H, order)
            series = WignerPropertySeries(H, order, n)

            def block(groups):
                cols = [engine.columns(g, order=n)[0] for g in groups]
                return series.block([np.stack([c[k] for c in cols]) for k in range(n + 1)], np.array(groups))
            sq = lambda M: [sum((M[i] * M[q - i]).sum() for i in range(q + 1)) for q in range(order + 1)]
            for lower_group, upper_groups in (([0], [[5], [9], [1]]), ([0], [[2, 3]]), ([2, 3], [[7]])):
                lower = block([lower_group])
                plain, low, up = series.moments(lower, series.lower_error(lower), block(upper_groups), mu)
                for G, upper_group in enumerate(upper_groups):
                    ref = self.full(engine, mu, lower_group, upper_group, order)
                    for ax in range(3):
                        got = [plain[q][ax, G] - low[q][ax, G] - up[q][ax, G] for q in range(order + 1)]
                        with self.subTest(order=order, lower=lower_group, upper=upper_group, axis=ax):
                            if len(lower_group) == 1 and len(upper_group) == 1:
                                for q in range(order + 1):
                                    np.testing.assert_allclose(got[q], ref[ax][q], rtol=1e-9, atol=1e-9)
                            else:  # resonance blocks: exact up to their rotation
                                np.testing.assert_allclose(sq(got), sq(ref[ax]), rtol=1e-9, atol=1e-9)


class ClassicWignerSolverTests(unittest.TestCase):
    """The run_simple handle: wigner_2n1=True through the classic solver (synthetic force fields)."""

    @staticmethod
    def solve(order, wigner, resonance=False, nm=3, seed=11, nofilter=False, permanent_dipole=0.):
        rng = np.random.default_rng(seed)
        w = np.array([.041, .0201, .0313][:nm])
        if resonance:
            w[0] = 2 * w[1] + .0004

        def sym(rank, scale):
            t = np.zeros((nm,) * rank)
            for idx in itertools.combinations_with_replacement(range(nm), rank):
                v = rng.normal() * scale
                for p in set(itertools.permutations(idx)):
                    t[p] = v
            return t

        exps = [[np.diag(w) / 2, np.diag(w) / 2], [sym(3, 3e-4), 0]]
        for o in range(2, order + 1):
            exps.append([sym(o + 2, 1e-4 / 3 ** (o - 2)), 0, 0, 0, 0])
        dip = [[permanent_dipole, rng.normal(size=nm) * .3, sym(2, .03)] + [sym(r, .01 / 3 ** (r - 3)) for r in range(3, order + 2)]
               for _ in range(3)]
        analytic = AnalyticVPTRunner(exps, order=order, freqs=w, internals=False, logger=False,
                                     compile=False, dipole_expansion=dip)
        states = [[0] * nm] + [list(s) for s in itertools.product(range(3), repeat=nm) if 0 < sum(s) <= 2]
        opts = dict(order=order, coriolis_terms=[0] * (order - 1), pseudopotential_terms=[0] * (order - 1),
                    logger=False, handle_strong_couplings=False,
                    degeneracy_specs={'polyads': [[[1, 0, 0], [0, 2, 0]]]} if resonance else None)
        if wigner:
            opts['wigner_2n1'] = True
        if nofilter:
            opts['state_space_filters'] = {}
        classic, _ = analytic.construct_classic_runner(states, **opts)
        wfns = classic.get_wavefunctions()
        wfns.expansion_options['dipole_terms'] = dip
        wfns._dipole_terms = None
        return wfns

    @staticmethod
    def moments_by_order(wfns, deperturbed=True):
        components = (wfns.deperturbed_transition_moment_corrections if deperturbed
                      else wfns.transition_moment_corrections)
        return np.array([[np.sum([np.asarray(t) for t in axis], axis=0) for axis in q] for q in components])

    @staticmethod
    def group_invariant(moments, group):
        """sum over a resonance block of the squared moments, order by order (rotation invariant)."""
        m = len(moments) - 1
        return [sum((moments[i][..., group] * moments[q - i][..., group]).sum() for i in range(q + 1))
                for q in range(m + 1)]

    def test_energies_and_moments_match_the_full_recurrence(self):
        for order, nofilter in ((4, False), (3, True)):
            native, wigner = self.solve(order, False, nofilter=nofilter), self.solve(order, True, nofilter=nofilter)
            with self.subTest(order=order, nofilter=nofilter):
                self.assertEqual(len(wigner.corrs.wfn_corrections), order // 2 + 1)
                np.testing.assert_allclose(wigner.corrs.energy_corrs, native.corrs.energy_corrs, rtol=0, atol=1e-13)
                full, rule = self.moments_by_order(native), self.moments_by_order(wigner)
                self.assertEqual(rule.shape, full.shape)  # every order, from wavefunctions through n
                np.testing.assert_allclose(rule, full, rtol=0, atol=1e-12)

    def test_permanent_dipole_with_a_truncated_dipole_expansion(self):
        # transition moments through q = m <= n need order-0 operator elements
        # (a permanent dipole) on lower-state components of weight m
        for resonance in (False, True):
            native = self.solve(4, False, resonance=resonance, permanent_dipole=.7)
            wigner = self.solve(4, True, resonance=resonance, permanent_dipole=.7)
            for wfns in (native, wigner):
                wfns.expansion_options['expansion_order'] = {'default': 2, 'dipole': 2}
            with self.subTest(resonance=resonance):
                full, rule = self.moments_by_order(native), self.moments_by_order(wigner)
                self.assertEqual(len(full), 3)
                groups = [g for g in wigner.corrs.wigner_context['groups'] if len(g) > 1]
                self.assertEqual(bool(groups), resonance)
                singles = [i for i in range(full.shape[-1]) if not any(i in g for g in groups)]
                np.testing.assert_allclose(rule[..., singles], full[..., singles], rtol=0, atol=1e-13)
                for g in groups:
                    np.testing.assert_allclose(self.group_invariant(rule, g), self.group_invariant(full, g),
                                               rtol=0, atol=1e-13)

    def test_resonance_blocks_agree_up_to_their_rotation(self):
        native, wigner = self.solve(4, False, resonance=True), self.solve(4, True, resonance=True)
        # through 2n the block eigenvalues are those of the full recurrence up to truncation
        np.testing.assert_allclose(wigner.corrs.energies, native.corrs.energies, rtol=0, atol=5e-6)
        self.assertTrue(wigner.corrs.degenerate)
        full, rule = self.moments_by_order(native), self.moments_by_order(wigner)
        groups = [g for g in wigner.corrs.wigner_context['groups'] if len(g) > 1]
        self.assertTrue(groups)
        singles = [i for i in range(full.shape[-1]) if not any(i in g for g in groups)]
        np.testing.assert_allclose(rule[..., singles], full[..., singles], rtol=0, atol=1e-12)
        for g in groups:
            np.testing.assert_allclose(self.group_invariant(rule, g), self.group_invariant(full, g), rtol=0, atol=1e-14)

    def test_operator_corrections_match_the_full_recurrence(self):
        rng = np.random.default_rng(3)
        quad = rng.normal(size=(3, 3)) * .05
        coeffs = [0, rng.normal(size=3) * .2, (quad + quad.T) / 2]
        native, wigner = self.solve(4, False), self.solve(4, True)

        def by_order(wfns):
            (_, components), _, _, _ = wfns._operator_corrections(coeffs)
            return np.array([np.sum([np.asarray(t) for t in q], axis=0) for q in components])
        np.testing.assert_allclose(by_order(wigner), by_order(native), rtol=0, atol=1e-12)

    def test_term_breakdowns_are_refused(self):
        wigner = self.solve(2, True)
        with self.assertRaises(NotImplementedError):
            wigner.generate_intensity_breakdown()

    def test_option_validation(self):
        from Psience.VPT2 import PerturbationTheorySolver
        with self.assertRaises(TypeError):
            PerturbationTheorySolver.__init__(object.__new__(PerturbationTheorySolver), [None], None,
                                              wigner_2n1='yes')


class RunSimpleWignerTests(unittest.TestCase):
    """wigner_2n1=True through VPTRunner.run_simple on real molecules, with table printing."""

    data = Path(inspect.getfile(VPTRunner)).resolve().parents[2] / 'ci/tests/TestData'
    internals = [[0, -1, -1, -1], [1, 0, -1, -1], [2, 0, 1, -1]]
    h2w = 219474.6313632

    def vpt(self, fchk, wigner, order=4, **opts):
        stream = io.StringIO()
        if wigner:
            opts['wigner_2n1'] = True
        wfns = VPTRunner.run_simple(str(self.data / fchk), 2, order=order,
                                    expansion_order={'default': 2, 'dipole': order},
                                    logger=Logger(log_file=stream), **opts)
        return wfns, stream.getvalue()

    @staticmethod
    def intensities(wfns):
        ints = wfns.intensities
        return np.asarray(list(ints.values())[0] if isinstance(ints, dict) else ints)

    def test_water_internals_energies_and_moments_match_native(self):
        native, _ = self.vpt('HOH_freq.fchk', False, internals=self.internals)
        wigner, log = self.vpt('HOH_freq.fchk', True, internals=self.internals)
        self.assertEqual(len(wigner.corrs.wfn_corrections), 3)
        np.testing.assert_allclose(wigner.corrs.energy_corrs, native.corrs.energy_corrs, rtol=0, atol=1e-14)
        full = ClassicWignerSolverTests.moments_by_order(native)
        rule = ClassicWignerSolverTests.moments_by_order(wigner)
        self.assertEqual(rule.shape[0], 5)
        np.testing.assert_allclose(rule, full, rtol=0, atol=1e-12)
        np.testing.assert_allclose(self.intensities(wigner), self.intensities(native), rtol=1e-10, atol=1e-10)
        # orders n+1..2n+1 appear as totals and the moment tables carry the 2n+1 terms
        self.assertIn('E(4) total', wigner.format_energy_corrections_table())
        self.assertIn('E(4) total', log)
        self.assertIn('-<r|z>(4)', wigner.format_dipole_contribs_tables()[0])

    def test_water_polyad_blocks_agree_up_to_their_rotation(self):
        polyad = {'polyads': [[[0, 0, 1], [0, 1, 0]]]}
        native, _ = self.vpt('HOH_freq.fchk', False, internals=self.internals, degeneracy_specs=polyad)
        wigner, _ = self.vpt('HOH_freq.fchk', True, internals=self.internals, degeneracy_specs=polyad)
        np.testing.assert_allclose(wigner.corrs.energy_corrs[:, :3], native.corrs.energy_corrs[:, :3], rtol=0, atol=1e-14)
        np.testing.assert_allclose(np.asarray(wigner.energies) * self.h2w, np.asarray(native.energies) * self.h2w,
                                   rtol=0, atol=0.05)
        full = ClassicWignerSolverTests.moments_by_order(native)
        rule = ClassicWignerSolverTests.moments_by_order(wigner)
        for g in [g for g in wigner.corrs.wigner_context['groups'] if len(g) > 1]:
            np.testing.assert_allclose(ClassicWignerSolverTests.group_invariant(rule, g),
                                       ClassicWignerSolverTests.group_invariant(full, g), rtol=0, atol=1e-14)
        np.testing.assert_allclose(self.intensities(wigner), self.intensities(native), rtol=0, atol=0.01)

    def test_six_mode_moments_match_native(self):
        native, _ = self.vpt('OCHD_freq.fchk', False)
        wigner, _ = self.vpt('OCHD_freq.fchk', True)
        np.testing.assert_allclose(wigner.corrs.energy_corrs, native.corrs.energy_corrs, rtol=0, atol=1e-13)
        np.testing.assert_allclose(ClassicWignerSolverTests.moments_by_order(wigner),
                                   ClassicWignerSolverTests.moments_by_order(native), rtol=0, atol=1e-12)


if __name__ == '__main__':
    unittest.main()


class FormaldehydeFactoredEnergyTests(unittest.TestCase):
    """Factored analytic E4 (E2 and Y2 expanded) against classic matrix VPT for formaldehyde."""

    data = Path(inspect.getfile(VPTRunner)).resolve().parents[2] / 'ci/tests/TestData'

    def test_factored_E4_matches_matrix_vpt(self):
        runner, _ = AnalyticVPTRunner.construct(str(self.data / 'OCHH_freq.fchk'), 2, order=4, expansion_order=2,
                                                compile=False, logger=False)
        nm = len(runner.eval.freqs)
        states = [list(s) for s in itertools.product(range(3), repeat=nm) if sum(s) <= 2]
        states.sort(key=lambda s: (sum(s), [-x for x in s]))
        classic, _ = runner.construct_classic_runner(states, order=4, expansion_order=2, degeneracy_specs=None,
                                                     handle_strong_couplings=False, logger=False)
        corrs = classic.get_wavefunctions().corrs
        self.assertEqual(np.asarray(corrs.states.excitations).tolist(), states)
        reference = np.asarray(corrs.energy_corrs).sum(axis=1)
        actions = np.array(states) + .5
        for expansion in ((2, 2), (0, 0)):
            tensors, kernels = runner.get_action_expansion(order=4, energy_expansion_order=expansion[0],
                                                           wavefunction_expansion_order=expansion[1])
            self.assertIn((4, None), kernels)
            energies = np.full(len(states), float(tensors[0]))
            for rank, tensor in enumerate(tensors[1:], 1):
                for index in itertools.product(range(nm), repeat=rank):
                    if tensor[index]:
                        energies += tensor[index] * np.prod(actions[:, list(index)], axis=1)
            # agreement well below 1e-9 cm-1 on corrections of hundreds of cm-1
            np.testing.assert_allclose(energies, reference, rtol=0, atol=5e-15)
        self.assertGreater(np.abs(np.asarray(corrs.energy_corrs)[:, 4]).max() * 219474.6313632, 100)
