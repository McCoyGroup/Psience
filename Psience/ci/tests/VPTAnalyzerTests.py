"""Scientific round trips through current/legacy matrix and analytic VPT outputs."""
import dataclasses
import inspect
import io
import os
import re
from pathlib import Path
import tempfile
import unittest

import numpy as np

from McUtils.Data import UnitsData
from McUtils.Scaffolding import Logger, Checkpointer
from McUtils.Readouts import Readout, ReadoutInterface, ReadoutPlot, ReadoutSectionUnavailable, to_readout
from Psience.BasisReps import StateMaker
from Psience.VPT2 import (
    VPTAnalyzer, AnalyticVPTAnalyzer, VPTResultsLoader, VPTResultsSource,
    VPTAnalyzerLogParser, AnalyticVPTLogParser, VPTRunner, AnalyticVPTRunner,
    PerturbationTheoryWavefunctions,
    AnalyticPerturbationTheorySolver,
)


DATA = Path(inspect.getfile(VPTRunner)).resolve().parents[2] / 'ci/tests/TestData'
H2W = UnitsData.convert('Hartrees', 'Wavenumbers')


class VPTAnalyzerTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.native = {}
        for resonant in [False, True]:
            if resonant:
                runner, original, _ = cls.native[False]
                result = dataclasses.replace(original, degenerate_states=[np.array([[0], [1]])],
                    degenerate_hamiltonian_corrections=[np.array([[[0., .0001], [.0001, 0.]]])],
                    _energies=None, _transition_moments=None, _spectra=None,
                    _degenerate_hamiltonians=None, _degenerate_coefficients=None,
                    _degenerate_state_list_transformations=None, _operator_values=None)
                stream = io.StringIO()
                logger = Logger(log_file=stream)
                result.logger = logger
                module = inspect.getmodule(AnalyticVPTRunner)
                states = module.MultiVPTStateSpace(result.state_lists)
                with logger.block(tag='Analytic VPT run (total)'):
                    with logger.block(tag='Running VPT'):
                        with logger.block(tag='Calculating frequency corrections'):
                            logger.log_print(runner.format_energies_table(states.flat_space,
                                result.deperturbed_energies, result.energy_corrections, 0), message_prepper=str.splitlines)
                        with logger.block(tag='Handling degeneracies'):
                            for i, (group, ham, tf) in enumerate(zip(result.degenerate_states,
                                    result.degenerate_hamiltonians, result.degenerate_coefficients)):
                                with logger.block(tag='Degenerate Block {}'.format(i + 1)):
                                    logger.log_print([StateMaker.parse_state(s) for s in group])
                                    with logger.block(tag='Effective Hamiltonian'):
                                        logger.log_print(runner.format_matrix((ham - result.deperturbed_energies[0] * np.eye(len(ham))) * H2W), message_prepper=str.splitlines)
                                    with logger.block(tag='contributions'):
                                        logger.log_print(runner.format_matrix(np.round(100 * tf ** 2)), message_prepper=str.splitlines)
                            logger.log_print(runner.format_degenerate_energies_table(states.flat_space,
                                result.energies, result.deperturbed_energies, 0), message_prepper=str.splitlines)
                        with logger.block(tag='Transition Moments:'):
                            logger.log_print(runner.format_transition_moment_table(states,
                                result.transition_moments, result.transition_moment_corrections), message_prepper=str.splitlines)
                        logger.log_print(runner.format_spectrum_table(states, result.harmonic_spectra,
                            result.spectra, result.deperturbed_spectra), message_prepper=str.splitlines)
                        with logger.block(tag='Operator Corrections:'):
                            logger.log_print(runner.format_operators_table(states, result.operator_keys,
                                result.operator_values, result.operator_corrections), message_prepper=str.splitlines)
                cls.native[True] = runner, result, stream.getvalue()
                continue
            AnalyticPerturbationTheorySolver.clear_caches()
            stream = io.StringIO()
            runner = AnalyticVPTRunner(
                [[np.array([[.02]]), np.array([[.02]])],
                 [np.array([[[.0003]]])], [np.array([[[[.00004]]]])]],
                order=2, freqs=np.array([.04]), compile=False,
                dipole_expansion=[[0., np.array([v]), np.zeros((1, 1)), np.zeros((1, 1, 1))]
                                  for v in [.2, .3, 1.]], logger=Logger(log_file=stream))
            result = runner.run_VPT(
                [[[[0], [1]], [[0], [1], [2]]]], order=2,
                force_return_on_crash=False,
                operator_terms={'q': [0., np.array([1.]), np.zeros((1, 1)), np.zeros((1, 1, 1))]})
            cls.native[resonant] = runner, result, stream.getvalue()

    def test_saved_logs_recover_absolute_energies_and_all_initial_states(self):
        for filename in ['water_vpt_classic.log', 'water_vpt_analytic.log']:
            with self.subTest(filename=filename):
                analyzer = VPTAnalyzer(DATA / filename)
                self.assertEqual(analyzer.target_states.shape, (10, 3))
                self.assertEqual(len(analyzer.spectra), 4)
                self.assertEqual(analyzer.transition_moments.shape, (3, 4, 10))
                self.assertEqual(analyzer.initial_states.shape, (4, 3))
                np.testing.assert_allclose(analyzer.energy_corrections.sum(axis=1),
                                           analyzer.deperturbed_energies, atol=2e-3 / H2W)
                for initial, block in zip(analyzer.initial_states, analyzer.spectrum_blocks):
                    labels = block['states']
                    states = [VPTAnalyzerLogParser.parse_state_label(s, 3) for s in labels]
                    index = {tuple(s): i for i, s in enumerate(analyzer.target_states)}
                    expected = [(analyzer.energies[index[s]] - analyzer.energies[index[tuple(initial)]]) * H2W for s in states]
                    np.testing.assert_allclose(expected, block['anharmonic'][:, 0], atol=.002)
                    self.assertIn('initial_state', block)

    def test_current_analytic_log_matches_native_corrections(self):
        for resonant, (runner, result, log) in self.native.items():
            with self.subTest(resonant=resonant):
                native = AnalyticVPTAnalyzer((runner, result))
                parsed = AnalyticVPTAnalyzer(io.StringIO(log))
                self.assertIs(native.corrections, result)
                self.assertIs(native.runner, runner)
                self.assertEqual(parsed.loader.res_type, VPTResultsSource.AnalyticLogFile)
                np.testing.assert_array_equal(parsed.target_states, native.target_states)
                for field in ['energies', 'zero_order_energies', 'deperturbed_energies', 'energy_corrections']:
                    np.testing.assert_allclose(getattr(parsed, field), getattr(native, field), atol=.002 / H2W)
                for p, n in zip(parsed.spectrum_blocks, native.spectrum_blocks):
                    for key in ['harmonic', 'anharmonic']:
                        np.testing.assert_allclose(p[key], n[key], atol=.001)
                np.testing.assert_allclose(parsed.transition_moments, native.transition_moments, atol=1e-8)
                np.testing.assert_allclose(parsed.deperturbed_transition_moments,
                                           native.deperturbed_transition_moments, atol=2e-8)
                self.assertEqual(parsed.operator_data[0]['keys'], ['q'])
                self.assertEqual(parsed.operator_data[0]['corrections'].shape[0], 3)
                collection = parsed.collect_data()
                self.assertIn('potential_terms', collection['unavailable'])
                self.assertIn('wavefunction_corrections', collection['unavailable'])
                self.assertIn('operator_data', collection)
                native.collect_data()
                if resonant:
                    self.assertEqual(len(parsed.resonance_blocks), 1)
                    np.testing.assert_allclose(parsed.deperturbed_hamiltonians[0][0],
                                               native.deperturbed_hamiltonians[0][0], atol=.002 / H2W)
                    self.assertIn('degenerate_rotations', collection['unavailable'])
                    self.assertEqual(len(parsed.state_transformations), 2)
                    for p, n in zip(parsed.state_transformations, native.state_transformations):
                        np.testing.assert_allclose(p['matrix'], n['matrix'], atol=1e-7)
                    self.assertIsNone(parsed.state_transformations[0]['states'])

    def test_unheaded_single_initial_analytic_tables(self):
        runner, result, _ = self.native[False]
        stream = io.StringIO()
        runner.logger = Logger(log_file=stream)
        # Use the native formatter through the logger; one ground initial has no === heading.
        module = inspect.getmodule(AnalyticVPTRunner)
        states = module.MultiVPTStateSpace([[[[0]], [[1], [2]]]])
        with runner.logger.block(tag='Running VPT'):
            with runner.logger.block(tag='Calculating frequency corrections'):
                runner.logger.log_print(runner.format_energies_table(
                    states.flat_space, result.deperturbed_energies, result.energy_corrections, 0), message_prepper=str.splitlines)
            with runner.logger.block(tag='Transition Moments:'):
                runner.logger.log_print(runner.format_transition_moment_table(
                    states, [[a[0][:1, 1:]] for a in result.transition_moments],
                    [[[o[:1, 1:] for o in a[0]]] for a in result.transition_moment_corrections]), message_prepper=str.splitlines)
            harmonic = [[result.harmonic_spectra[0][0].take_subspectrum([1, 2])]]
            mixed = [[result.spectra[0][0].take_subspectrum([1, 2])]]
            runner.logger.log_print(runner.format_spectrum_table(states, harmonic, mixed), message_prepper=str.splitlines)
        parser = AnalyticVPTLogParser(stream)
        self.assertEqual(len(parser.spectra), 1)
        self.assertEqual(parser.spectra[0]['initial_state'], '()')

    def test_current_classic_tables_round_trip_both_state_formats(self):
        for formatting in ['quanta', 'vector']:
            with self.subTest(formatting=formatting):
                stream = io.StringIO()
                wavefunctions = VPTRunner.run_simple(
                    str(DATA / 'water_freq.fchk'), 1, order=2,
                    initial_states=[[0, 0, 0], [1, 0, 0]],
                    logger=Logger(log_file=stream), state_formatting=formatting)
                parsed = VPTAnalyzer(io.StringIO(stream.getvalue()))
                native = VPTAnalyzer(wavefunctions)
                native_readout = native.to_readout(include=['energies', 'spectrum.lines', 'transition_moments'], strict=True)
                np.testing.assert_allclose(native_readout['energies/table'].data['energy'].values, native.energies)
                self.assertEqual(len(native_readout['spectrum'].children), 2)
                np.testing.assert_allclose(parsed.energies, native.energies, atol=1e-4 / H2W)
                np.testing.assert_allclose(parsed.transition_moments, native.transition_moments, atol=1e-8)
                self.assertEqual(len(parsed.spectra), 2)
                self.assertEqual(len(native.spectra), 2)
                for p, n in zip(parsed.spectrum_blocks, native.spectrum_blocks):
                    np.testing.assert_allclose(p['anharmonic'], n['anharmonic'], atol=1e-4)
                self.assertIs(native.wavefunction_corrections, wavefunctions.corrs.wfn_corrections)
                native.collect_data()
                with self.assertRaises(NotImplementedError):
                    native.kinetic_terms
                runner = VPTRunner.construct(str(DATA / 'water_freq.fchk'), 1, logger=False)[0]
                retained = VPTAnalyzer(wavefunctions, runner=runner)
                self.assertIs(retained.kinetic_terms['pseudopotential'], runner.hamiltonian.pseudopotential_term)

    def test_long_compact_labels_and_sparse_energy_terms(self):
        states = np.zeros((3, 72), dtype=int)
        states[1, -1] = 10
        states[2, 0] = 12
        wavefunctions = object.__new__(PerturbationTheoryWavefunctions)
        from types import SimpleNamespace
        wavefunctions.corrs = SimpleNamespace(total_basis=SimpleNamespace(ndim=72))
        text = wavefunctions._format_energies_table(states[0], [100., 99.], states[1:], [[10., 9.], [20., 19.]])
        stream = io.StringIO()
        logger = Logger(log_file=stream)
        with logger.block(tag='States Energies'):
            logger.log_print(text, message_prepper=str.splitlines)
        with logger.block(tag='Energy Corrections'):
            logger.log_print('State <0|dH(1)|0> <0|dH(2)|0> <0|dH(1)|1>\n() -- 2.0 -3.0\n1(10) 0.0 4.0 -5.0\n72(12) 0.0 6.0 -7.0', message_prepper=str.splitlines)
        analyzer = VPTAnalyzer(stream, ndim=72)
        np.testing.assert_array_equal(analyzer.target_states, states)
        self.assertTrue(np.isnan(analyzer.energy_corrections[0, 1]))
        np.testing.assert_allclose(analyzer.energies * H2W, [99., 108., 118.])
        self.assertEqual(analyzer.log_parser.energy_contributions['values'].shape, (3, 3))

    def test_label_validation_and_dimension_override(self):
        self.assertEqual(VPTAnalyzerLogParser.parse_state_label('1(12)72(2)', 72)[0], 2)
        self.assertEqual(VPTAnalyzerLogParser.parse_state_label('0 10 0'), (0, 10, 0))
        for label in ['3(1)garbage', '0(1)', '1(1)1(2)', 'text', '-1 0 0']:
            with self.subTest(label=label), self.assertRaises(ValueError):
                VPTAnalyzerLogParser.parse_state_label(label, 3)
        with self.assertRaises(ValueError):
            VPTAnalyzerLogParser.parse_state_label('4(1)', 3)

    def test_nested_appended_logs_select_runs_without_losing_tables(self):
        _, _, log = self.native[False]
        parsed = VPTAnalyzer(io.StringIO(log + log))
        first = VPTAnalyzer(io.StringIO(log + log), run_index=0)
        self.assertEqual(len(parsed.spectra), 2)
        np.testing.assert_allclose(first.energies, parsed.energies)
        parser = parsed.log_parser
        self.assertEqual(len(parser.find_blocks('Transition Moments:')), 1)
        self.assertEqual(len(parser.find_blocks('Operator Corrections:')), 1)

    def test_in_memory_logs_preserve_cursor_and_clean_owned_files(self):
        _, _, log = self.native[False]
        stream = io.StringIO(log)
        stream.seek(7)
        parser = AnalyticVPTLogParser(stream)
        self.assertEqual(stream.tell(), 7)
        path = parser.log_file
        self.assertTrue(os.path.exists(path))
        parser._cleanup()
        self.assertFalse(os.path.exists(path))

    def test_unknown_files_and_wrong_analyzer_fail_clearly(self):
        with self.assertRaisesRegex(ValueError, 'recognized VPT'):
            VPTResultsLoader(io.StringIO('arbitrary text'))
        with self.assertRaisesRegex(ValueError, 'requires analytic'):
            AnalyticVPTAnalyzer(DATA / 'water_vpt_classic.log')

    def test_legacy_methanol_resonance_groups_remain_separate(self):
        analyzer = VPTAnalyzer(DATA / 'methanol_vpt_3.out')
        blocks = analyzer.resonance_blocks
        self.assertEqual(len(blocks), 12)
        self.assertEqual([len(b['states']) for b in blocks[:3]], [8, 2, 3])
        for group in blocks:
            self.assertEqual(group['hamiltonian'].shape, (len(group['states']),) * 2)
            self.assertEqual(group['contributions'].shape, group['hamiltonian'].shape)
        self.assertEqual(len(analyzer.deperturbed_hamiltonians), 12)
        analyzer.collect_data()

    def test_corrupt_present_data_propagates_instead_of_becoming_unavailable(self):
        _, _, log = self.native[False]
        parser = AnalyticVPTLogParser(io.StringIO(log))
        row = next(line for line in parser.table_text('Calculating frequency corrections').splitlines()
                   if re.search(r'\(\)\s*\|', line))
        token = row.split('|')[1].strip()
        corrupted = log.replace(token, 'BROKEN', 1)
        with self.assertRaises(ValueError):
            VPTAnalyzer(io.StringIO(corrupted)).collect_data()
        # A complete printed matrix must never be silently accepted after truncation.
        with self.assertRaisesRegex(ValueError, 'truncated'):
            VPTAnalyzerLogParser._matrix('[[1 ...]\n [2 3]]')
        with self.assertRaises(ValueError):
            VPTAnalyzerLogParser._matrix('[[1 2]\n [3]]')

    def test_transition_selection_and_classic_term_sums(self):
        classic = VPTAnalyzer(DATA / 'water_vpt_classic.log')
        state = classic.target_states[1]
        terms = classic.transition_moment_term_sums(state)
        full = classic.transition_data(state)
        np.testing.assert_allclose(sum(terms.values()), full['transition_moment'], atol=1e-10)
        self.assertGreater(full['frequency'], 1000)
        intensity_only = classic.transition_data(state, keys=['intensity'])
        self.assertEqual(set(intensity_only), {'index', 'intensity'})
        for resonant, (runner, result, log) in self.native.items():
            analyzer = AnalyticVPTAnalyzer(io.StringIO(log))
            spectrum = analyzer.get_spectrum(initial_state=[1])
            selected = analyzer.transition_data([2], initial_state=[1], data='anharmonic')
            self.assertAlmostEqual(selected['frequency'], spectrum.frequencies[2])
            np.testing.assert_allclose(selected['transition_moment'], result.transition_moments[0][0][1, 2:3].tolist() +
                result.transition_moments[1][0][1, 2:3].tolist() + result.transition_moments[2][0][1, 2:3].tolist(), atol=1e-8)
            with self.assertRaises(IndexError):
                analyzer.transition_data([12], initial_state=[1])
            with self.assertRaises(NotImplementedError):
                analyzer.transition_moment_term_sums([2])

    def test_printing_nested_logs_and_native_analytic_results(self):
        runner, result, log = self.native[False]
        for analyzer in [AnalyticVPTAnalyzer((runner, result)), AnalyticVPTAnalyzer(io.StringIO(log)),
                         VPTAnalyzer(DATA / 'water_vpt_classic.log')]:
            stream = io.StringIO()
            analyzer.print_output_tables(file=stream)
            self.assertTrue(stream.getvalue().strip())
            stream = io.StringIO()
            analyzer.print_output_tables(print_energies=True, print_transition_moments=True,
                                         print_intensities=False, file=stream)
            self.assertIn('State', stream.getvalue())
        self.assertIsNotNone(VPTAnalyzer(DATA / 'water_vpt_classic.log').log_parser.tree)

    def test_checkpoint_state_spectra_and_rotations(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'results.npz'
            checkpoint = Checkpointer.from_file(str(path))
            with checkpoint:
                checkpoint['corrections'] = dict(states=np.array([[0], [1]]), total_states=np.array([[0], [1]]),
                    energies=np.array([[.02, 0., -.0001], [.06, 0., -.0002]]))
                checkpoint['degenerate_data'] = dict(states=None, energies=None, hamiltonians=None, rotations=np.eye(2))
                checkpoint['spectrum'] = {'state_0': [np.array([0., .0399]), np.array([0., 12.])],
                                          'state_1': [np.array([-.0399, 0.]), np.array([-12., 0.])]}
                checkpoint['zero_order_spectrum'] = {'state_0': [np.array([0., .04]), np.array([0., 10.])],
                                                     'state_1': [np.array([-.04, 0.]), np.array([-10., 0.])]}
            analyzer = VPTAnalyzer(path)
            self.assertEqual(len(analyzer.spectrum_blocks), 2)
            np.testing.assert_allclose(analyzer.energies, [.0199, .0598])
            np.testing.assert_allclose(analyzer.spectrum.frequencies, [.0399 * H2W])
            np.testing.assert_array_equal(analyzer.degenerate_rotations, np.eye(2))
            self.assertIn('potential_terms', analyzer.collect_data()['unavailable'])

    def test_analytic_energy_only_fourth_order_and_classic_operator_tables(self):
        runner, original, _ = self.native[False]
        corrections = np.vstack([original.energy_corrections, np.array([1., 2., 3.]) * 1e-7])
        states = inspect.getmodule(AnalyticVPTRunner).MultiVPTStateSpace(original.state_lists)
        stream = io.StringIO()
        logger = Logger(log_file=stream)
        with logger.block(tag='Running VPT'):
            with logger.block(tag='Calculating frequency corrections'):
                logger.log_print(runner.format_energies_table(states.flat_space, corrections.sum(axis=0), corrections, 0),
                                 message_prepper=str.splitlines)
        analyzer = AnalyticVPTAnalyzer(stream)
        self.assertEqual(analyzer.energy_corrections.shape, (3, 5))
        np.testing.assert_allclose(analyzer.energy_corrections[:, ::2], corrections.T, atol=.002 / H2W)
        self.assertIn('spectrum_blocks', analyzer.collect_data()['unavailable'])
        table_owner = object.__new__(PerturbationTheoryWavefunctions)
        from types import SimpleNamespace
        table_owner.corrs = SimpleNamespace(total_basis=SimpleNamespace(ndim=1))
        table = table_owner._format_operator_table([[0], [1]], [1., 2.], [3., 4.])
        stream = io.StringIO()
        logger = Logger(log_file=stream)
        with logger.block(tag='Operator Data'):
            logger.log_print('===== coordinate q =====\nInitial State: ()\n' + table, message_prepper=str.splitlines)
        parsed = VPTAnalyzerLogParser(stream).operator_data
        self.assertEqual(parsed[0]['keys'], ['coordinate q'])
        np.testing.assert_allclose(parsed[0]['values'][:, 0], [1., 2.])
        np.testing.assert_allclose(parsed[0]['harmonic'][:, 0], [3., 4.])

    def test_native_readout_interface_and_default_sections(self):
        for filename in ['water_vpt_classic.log', 'water_vpt_analytic.log', 'methanol_vpt_3.out']:
            analyzer = VPTAnalyzer(DATA / filename)
            self.assertIsInstance(analyzer, ReadoutInterface)
            readout = analyzer.to_readout(strict=True)
            self.assertIsInstance(readout, Readout)
            names = [node.id for node in readout.children]
            self.assertEqual(names[:5], ['overview', 'energies', 'energy_corrections', 'spectrum', 'transition_moments'])
            self.assertEqual(len(readout['spectrum'].children), len(analyzer.spectrum_blocks))
            self.assertEqual('resonances' in names, filename == 'methanol_vpt_3.out')
            np.testing.assert_allclose(readout['energies/table'].data['energy'].values, analyzer.energies)
            self.assertEqual(len(to_readout(analyzer, include=['energies'], strict=True).children), 1)
            self.assertIsNone(readout.style.get('colors'))

    def test_native_spectrum_readout_delegation_and_state_selection(self):
        analyzer = VPTAnalyzer(DATA / 'water_vpt_analytic.log')
        readout = analyzer.to_readout(include=['spectrum'], spectrum={'initial_state': [1, 0, 0]}, strict=True)
        self.assertEqual(len(readout['spectrum'].children), 1)
        group = readout['spectrum'].children[0]
        table = group['lines/table'].data
        np.testing.assert_allclose(table['frequency'].values, analyzer.get_spectrum(initial_state=[1, 0, 0]).frequencies)
        self.assertIsInstance(group['stick/stick'], ReadoutPlot)
        self.assertEqual(table['state'].values.tolist(), ['3(2)', '2(1)3(1)', '1(1)3(1)', '2(2)', '1(1)2(1)', '1(2)'])
        filtered = analyzer.to_readout(include=['spectrum.lines'],
            spectrum={'block': 1, 'lines': {'which': [2, 0]}}, strict=True)
        selected = filtered['spectrum/block_1/lines/table'].data
        self.assertEqual(selected['state'].values.tolist(), ['1(1)3(1)', '3(2)'])
        self.assertEqual([s.id for s in filtered['spectrum/block_1'].children], ['lines'])
        with self.assertRaises(ValueError):
            analyzer.to_readout(include=['spectrum'], spectrum={'initial_state': [12, 0, 0]}, strict=True)

    def test_readout_units_and_exports_preserve_scientific_values(self):
        analyzer = VPTAnalyzer(DATA / 'water_vpt_classic.log')
        readout = analyzer.to_readout(include=['energies', 'energy_corrections', 'spectrum.lines', 'transition_moments'],
            units={'energy': 'Wavenumbers', 'frequency': 'Hartrees', 'dipole_moment': 'Debyes'}, strict=True)
        energy = readout['energies/table'].data
        self.assertEqual(energy['energy'].unit, 'Wavenumbers')
        np.testing.assert_allclose(energy['energy'].values, analyzer.energies * H2W)
        spectrum = readout['spectrum/block_0/lines/table'].data
        np.testing.assert_allclose(spectrum['frequency'].values, analyzer.spectrum.frequencies / H2W)
        dipole = readout['transition_moments/block_0/table'].data
        np.testing.assert_allclose(dipole['z'].values, analyzer.transition_moments[2, 0] *
                                   UnitsData.convert('AtomicUnitOfElectricDipoleMoment', 'Debyes'))
        values, meta = readout.to_flat_data()
        key = next(k for k in values if k.endswith('/energies/energy'))
        np.testing.assert_allclose(values[key], analyzer.energies * H2W)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'readout.npz'
            readout.to_npz(str(path))
            with np.load(path, allow_pickle=False) as archive:
                np.testing.assert_allclose(archive[key], values[key])
        self.assertIn('Wavenumbers', readout.to_json())

    def test_readout_selection_unavailable_sections_and_errors(self):
        analyzer = VPTAnalyzer(DATA / 'water_vpt_analytic.log')
        readout = analyzer.to_readout(include=['source', 'energies', 'overview'], exclude=['overview'], strict=True)
        self.assertEqual([node.id for node in readout.children], ['source', 'energies'])
        missing = analyzer.to_readout(include=['energy_contributions'])
        self.assertIn('unavailable', missing['energy_contributions'].meta)
        with self.assertRaises(ReadoutSectionUnavailable):
            analyzer.to_readout(include=['energy_contributions'], strict=True)
        with self.assertRaises(TypeError):
            analyzer.to_readout(energies={'typo': True}, strict=True)
        with self.assertRaises(ValueError):
            analyzer.to_readout(include=['typo'], strict=True)

    def test_native_analytic_readout_operators_rotations_and_optional_sections(self):
        for resonant, (runner, corrections, log) in self.native.items():
            analyzer = AnalyticVPTAnalyzer((runner, corrections))
            readout = analyzer.to_readout(include='all', exclude=['log'], strict=True)
            self.assertIsInstance(analyzer, ReadoutInterface)
            self.assertIn('operators', [node.id for node in readout.children])
            operators = readout['operators/block_0/table'].data
            np.testing.assert_allclose(operators['operator_0'].values, corrections.operator_values[0][0][0])
            if resonant:
                np.testing.assert_allclose(readout['resonances/group_0/hamiltonian'].data.array,
                                           corrections.degenerate_hamiltonians[0])
                np.testing.assert_allclose(readout['resonances/group_0/rotations'].data.array,
                                           corrections.degenerate_coefficients[0])
                self.assertEqual(len(readout['state_transformations'].children), 2)

    def test_methanol_readout_retains_full_resonance_arrays_and_sorted_percentages(self):
        analyzer = VPTAnalyzer(DATA / 'methanol_vpt_3.out')
        readout = analyzer.to_readout(include=['resonances'], units={'energy': 'Wavenumbers'}, strict=True)
        self.assertEqual(len(readout['resonances'].children), 12)
        for i, group in enumerate(analyzer.resonance_blocks):
            section = readout['resonances/group_{}'.format(i)]
            np.testing.assert_array_equal(section['hamiltonian'].data.array, group['hamiltonian'])
            np.testing.assert_array_equal(section['contributions'].data.array,
                                           group['contributions'][:, group['sorting']])
        self.assertEqual(readout['resonances/group_7/hamiltonian'].data.array.shape, (26, 26))
        selected = analyzer.to_readout(include=['resonances'], resonances={'groups': [3]}, strict=True)
        self.assertEqual([node.id for node in selected['resonances'].children], ['group_3'])

    def test_readout_corrupt_data_is_an_error_in_strict_mode(self):
        _, _, log = self.native[False]
        parser = AnalyticVPTLogParser(io.StringIO(log))
        row = next(line for line in parser.table_text('Calculating frequency corrections').splitlines()
                   if re.search(r'\(\)\s*\|', line))
        bad = VPTAnalyzer(io.StringIO(log.replace(row.split('|')[1].strip(), 'BROKEN', 1)))
        with self.assertRaises(ValueError):
            bad.to_readout(include=['energies'], strict=True)


if __name__ == '__main__':
    unittest.main()
