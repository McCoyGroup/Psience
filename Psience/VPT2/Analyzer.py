"""
Provides analyzer class to handle common VPT analyses
"""

import ast, enum, weakref, functools, numpy as np, itertools as ip, io, re
import itertools
import os.path
import tempfile

from McUtils.Data import UnitsData
import McUtils.Numputils as nput
import McUtils.Devutils as dev
from McUtils.Scaffolding import Checkpointer, Logger, LogParser
from McUtils.Parsers import StringLineByLineReader
from McUtils.Graphs import TreeWrapper
from McUtils.Readouts import (
    ReadoutInterface, readout_section, ReadoutSectionUnavailable, ReadoutSection,
    ReadoutFields, ReadoutTable, ReadoutArray, FieldSet, Column, TabularData, ArrayData
)
from ..Spectra import DiscreteSpectrum
from .Wavefunctions import PerturbationTheoryWavefunctions
from .Runner import VPTRunner, AnalyticVPTRunner
from .Corrections import AnalyticPerturbationTheoryCorrections

__all__ = [
    "VPTResultsLoader",
    "VPTResultsSource",
    "VPTAnalyzer",
    "AnalyticVPTAnalyzer",
    "VPTAnalyzerLogParser",
    "AnalyticVPTLogParser"
]

__reload_hook__ = ["..Spectra", ".Runner", ".Wavefunctions"]

class VPTResultsSource(enum.Enum):
    """
    Enum of sources to load PT results from
    """
    Wavefunctions = "wavefunctions"
    AnalyticCorrections = "analytic_corrections"
    Checkpoint = "checkpoint"
    LogFile = 'log_file'
    AnalyticLogFile = 'analytic_log_file'

def property_dispatcher(basefn):
    """
    **LLM Docstring**

    Class decorator factory that turns a method into a source-dependent "virtual property": the decorated method's body is never actually run (it typically just raises to document the property's meaning), and calling the resulting bound method instead dispatches to whichever implementation was registered (via the returned `.register` decorator) for the current `self.res_type`.

    :param basefn: the base method being decorated, used only for its name/docstring and as the fallback if no implementation is registered for the current source
    :type basefn: callable
    :return: the dispatching wrapper function, with `.register` and `.registry` attached
    :rtype: callable
    """
    registry = {}#weakref.WeakValueDictionary()
    def register(key, registry=registry):
        """
        **LLM Docstring**

        Build a decorator that registers an implementation function under a given result-source key, for later dispatch by the enclosing `property_dispatcher`.

        :param key: the result-source key to register under
        :type key: str | VPTResultsSource
        :param registry: the shared registry dict to register into, captured from the enclosing `property_dispatcher` call
        :type registry: dict
        :return: the `bind` decorator used to actually register a function
        :rtype: callable
        """
        if not isinstance(key, VPTResultsSource):
            key = VPTResultsSource(key)
        def bind(fn, key=key, registry=registry):
            """
            **LLM Docstring**

            Register `fn` in the registry under the enclosing `key`, copying the base method's name/docstring onto it so it presents consistently regardless of which implementation ends up being called.

            :param fn: the source-specific implementation function to register
            :type fn: callable
            :param key: the result-source key to register under, from the enclosing scope
            :type key: VPTResultsSource
            :param registry: the shared registry dict, from the enclosing scope
            :type registry: dict
            :return: `fn`, unchanged (returned so it remains usable/reassignable as a plain method)
            :rtype: callable
            """
            fn.__name__ = basefn.__name__
            fn.__doc__ = basefn.__doc__
            registry[key] = fn
            return fn
        return bind

    @functools.wraps(basefn)
    def dispatch(self, *args, **kwargs):
        """
        **LLM Docstring**

        The actual dispatching call: looks up and invokes whichever implementation was registered for `self.res_type`.

        :param self: the `VPTResultsLoader` instance the property is being accessed on
        :type self: VPTResultsLoader
        :param args: positional arguments forwarded to the resolved implementation
        :type args: tuple
        :param kwargs: keyword arguments forwarded to the resolved implementation
        :type kwargs: dict
        :return: the resolved implementation's return value
        :rtype: object
        :raises KeyError: if no implementation is registered for `self.res_type`
        """
        return registry[self.res_type](self, *args, **kwargs)
    dispatch.registry = registry
    dispatch.register = register

    return dispatch

class VPTAnalyzerLogParser(LogParser):
    def __init__(self, log_file, *, ndim=None, run_index=-1, **opts):
        if isinstance(log_file, os.PathLike):
            log_file = os.fspath(log_file)
        if isinstance(log_file, io.StringIO):
            with tempfile.NamedTemporaryFile(mode='w', delete=False) as stream:
                stream.write(log_file.getvalue())
                log_file = stream.name
            self._cleanup = weakref.finalize(self, os.unlink, log_file)
        if not isinstance(log_file, str):
            raise ValueError('log source must be a path or StringIO')
        super().__init__(log_file, **opts)
        self.log_file = log_file
        self.ndim = ndim
        self.run_index = run_index
        self._log_blocks = None
        self._tree = None

    @property
    def tree(self):
        if self._tree is None:
            self._tree = type(self).post_process_treelist([
                b.to_tree(depth=-1) if not isinstance(b, str) else b for b in self.log_blocks
            ])
            if len(self.log_blocks) == 1 and not isinstance(self.log_blocks[0], str):
                self._tree = self.log_blocks[0].to_tree(depth=-1)[self.log_blocks[0].tag]
            self._tree = TreeWrapper(self._tree)
        return self._tree

    @staticmethod
    def _split_occupation_row(line):
        """Recognize variable-width occupation labels before falling back to legacy vectors."""
        match = re.match(r'^\s*(\(\)|(?:\d+\(\d+\))+)\s+(.*)$', line)
        if match is not None:
            return match.group(1), match.group(2).split()

    class EnergiesBlockParser(StringLineByLineReader):
        def __init__(self, spec_str, **opts):
            """
            **LLM Docstring**

            Set up a line-by-line reader for an energies table block, tracking the label column width as lines are parsed.

            :param spec_str: the raw text of the energies block to parse
            :type spec_str: str
            :param opts: extra options forwarded to the base `StringLineByLineReader.__init__`
            :type opts: dict
            :return: None
            :rtype: None
            """
            self.label_width = None
            if isinstance(spec_str, (list, tuple)):
                spec_str = '\n'.join(spec_str)
            super().__init__(spec_str, max_nesting_depth=0, **opts)
        def check_tag(self, line:str, depth: int = 0, active_tag=None, label: str = None, history: list[str] = None):
            """
            **LLM Docstring**

            Skip blank lines, the table header row (starting with `"State"`), and deeply-indented continuation lines, treating everything else as a data row.

            :param line: the current line being classified
            :type line: str
            :param depth: the current nesting depth, unused
            :type depth: int
            :param active_tag: the currently active block tag, unused
            :type active_tag: object
            :param label: the current block label, unused
            :type label: str | None
            :param history: the tag history, unused
            :type history: list[str] | None
            :return: `LineReaderTags.SKIP` for lines that should be ignored, or `None` to treat the line as ordinary block content
            :rtype: object | None
            """
            ls = line.lstrip()
            if len(ls) == 0 or ls.startswith("State") or line.startswith(" "*5) or set(ls) == {"-"}:
                return self.LineReaderTags.SKIP
        def handle_block_line(self, label, line, depth=0, history:list[str]=None):
            """
            **LLM Docstring**

            Split a data row of the energies table into the state label and its numeric columns, inferring the label column width from the first parsed row.

            :param label: the block's label, unused directly
            :type label: str
            :param line: the raw data-row line to parse
            :type line: str
            :param depth: the current nesting depth, unused
            :type depth: int
            :param history: the tag history, unused
            :type history: list[str] | None
            :return: `(state_label, value_tokens)` -- the fixed-width state label substring and the whitespace-split remainder
            :rtype: tuple[str, list[str]]
            """
            occupation_row = VPTAnalyzerLogParser._split_occupation_row(line)
            if occupation_row is not None:
                return occupation_row
            if self.label_width is None:
                self.label_width = len(line.split("  ", 1)[0])
            n = self.label_width
            line = line.strip()
            state = line[:n]
            return state, line[n:].split()

    @classmethod
    def reformat_eng_block(cls, sb):
        """
        **LLM Docstring**

        Convert a parsed energies block (a list of `(state_label, value_tokens)` rows) into parallel arrays of state labels, harmonic energies, and anharmonic energies, handling the alternate row format that includes a placeholder `'-'` degeneracy-group marker column.

        :param sb: the parsed block data, as returned by `EnergiesBlockParser`
        :type sb: list
        :return: `(states, harm, anh)` -- the state labels and their harmonic/anharmonic energy arrays
        :rtype: tuple[list[str], np.ndarray, np.ndarray]
        """
        states = []
        sb = sb[0]
        harm = np.empty((len(sb),), dtype=float)
        anh = np.empty((len(sb),), dtype=float)
        for i,(state, sublist) in enumerate(sb):
            states.append(state)
            if sublist[0] == '-':
                harm[i] = float(sublist[2])
                anh[i] = float(sublist[3])
            else:
                harm[i] = float(sublist[0])
                anh[i] = float(sublist[1])
        return states, harm, anh

    def parse_energies_blocks(self, spec_str):
        """
        **LLM Docstring**

        Parse a raw energies-table block of log text into `(states, harmonic, anharmonic)` arrays, via `EnergiesBlockParser` and `reformat_eng_block`.

        :param spec_str: the raw text of the energies block
        :type spec_str: str
        :return: `(states, harm, anh)`
        :rtype: tuple[list[str], np.ndarray, np.ndarray]
        """
        with self.EnergiesBlockParser(spec_str) as parser:
            base_specs = list(parser)

        return self.reformat_eng_block(base_specs)
    @property
    def harmonic_energies(self):
        labels, values, absolute = self._energy_table(False)
        if values.shape[1] == 4:
            values = np.where(np.isfinite(values[:, :2]), values[:, :2], values[:, 2:])
        return labels, values[:, 0]

    @property
    def energies(self):
        labels, values, absolute = self._energy_table(False)
        if values.shape[1] == 4:
            values = np.where(np.isfinite(values[:, :2]), values[:, :2], values[:, 2:])
        return labels, values[:, 1]

    @property
    def zero_order_energies(self):
        labels, values, absolute = self._energy_table(False)
        if values.shape[1] == 4:
            values = np.where(np.isfinite(values[:, :2]), values[:, :2], values[:, 2:])
        return labels, values[:, 0]

    @property
    def deperturbed_energies(self):
        labels, values, absolute = self._energy_table(True)
        if values.shape[1] == 4:
            values = np.where(np.isfinite(values[:, :2]), values[:, :2], values[:, 2:])
        return labels, values[:, 1]

    @property
    def spectra(self):
        return self.parse_spectrum_blocks(self.table_text('IR Data'))

    @property
    def deperturbed_spectra(self):
        if not self.find_blocks('Deperturbed IR Data') and not self.find_blocks('Degenerate Energies'):
            return self.spectra
        return self.parse_spectrum_blocks(self.table_text('Deperturbed IR Data'))

    # @property
    # def harmonic_spectra(self):
    #     if self._spectra is None:
    #
    #         self._harmonic_spectra, self._spectra = self.parse_spectrum_blocks(
    #             self.tree[0, "IR Data"]
    #         )
    #     return self._spectra

    class SpectrumBlockParser(StringLineByLineReader):
        def __init__(self, spec_str, **opts):
            """
            **LLM Docstring**

            Set up a line-by-line reader for an IR-spectrum table block, whose sub-blocks are delimited by `" Initial State:"` header lines.

            :param spec_str: the raw text of the spectrum block to parse
            :type spec_str: str
            :param opts: extra options forwarded to the base `StringLineByLineReader.__init__`
            :type opts: dict
            :return: None
            :rtype: None
            """
            if isinstance(spec_str, (list, tuple)):
                spec_str = '\n'.join(spec_str)
            super().__init__(spec_str, max_nesting_depth=0, **opts)
        def check_tag(self, line:str, depth: int = 0, active_tag=None, label: str = None, history: list[str] = None):
            """
            **LLM Docstring**

            Skip blank lines, header rows, and deeply-indented continuation lines, and recognize `" Initial State:"` lines as the start of a new per-initial-state sub-block.

            :param line: the current line being classified
            :type line: str
            :param depth: the current nesting depth, unused
            :type depth: int
            :param active_tag: the currently active block tag, unused
            :type active_tag: object
            :param label: the current block label, unused
            :type label: str | None
            :param history: the tag history, unused
            :type history: list[str] | None
            :return: `LineReaderTags.SKIP`, a `(BLOCK_START, label, None)` triple for a new initial-state block, or `None` for ordinary content
            :rtype: object | tuple | None
            """
            block_tag = 'Initial State:'
            stripped = line.strip()
            if not stripped or stripped.startswith("State") or line.startswith(" "*5):
                return self.LineReaderTags.SKIP
            elif stripped.startswith(block_tag):
                # NOTE: only the *first* "Initial State:" header in a multi-initial-state log
                # block picks up a leading space from the logger's own indentation --
                # `VPTWavefunctions.format_spectrum_table`'s later per-block headers (joined in
                # with a dashed separator line) are emitted with no leading space at all, so this
                # now strips the line before matching instead of requiring a literal leading space.
                return self.LineReaderTags.BLOCK_START, stripped[len(block_tag):].strip(), None
            elif stripped and set(stripped) == {'-'}:
                # the dashed separator line `format_spectrum_table` inserts between consecutive
                # per-initial-state sub-blocks; previously fell through and got parsed as a bogus
                # data row of whichever sub-block was still active, which crashed further downstream
                # for any log with more than one initial state
                return self.LineReaderTags.SKIP
        def handle_block_line(self, label, line, depth=0, history:list[str]=None):
            """
            **LLM Docstring**

            Split a data row of a spectrum sub-block into the final-state label and its numeric columns, using the label's own width to determine the split point.

            :param label: the enclosing sub-block's initial-state label, used to determine the column width
            :type label: str
            :param line: the raw data-row line to parse
            :type line: str
            :param depth: the current nesting depth, unused
            :type depth: int
            :param history: the tag history, unused
            :type history: list[str] | None
            :return: `(state_label, value_tokens)`
            :rtype: tuple[str, list[str]]
            """
            occupation_row = VPTAnalyzerLogParser._split_occupation_row(line)
            if occupation_row is not None:
                return occupation_row
            n = len(label)
            line = line.strip()
            state = line[:n]
            return state, line[n:].split()

    @classmethod
    def reformat_spec_block(cls, sb):
        """
        **LLM Docstring**

        Convert a parsed spectrum block (per-initial-state groups of `(state_label, value_tokens)` rows) into a list of per-initial-state dicts holding the final-state labels and their harmonic/anharmonic `(frequency, intensity)` value pairs.

        :param sb: the parsed block data, as returned by `SpectrumBlockParser`
        :type sb: dict
        :return: a single dict (if there was only one initial state) or list of dicts, each with `'states'`, `'harmonic'`, and `'anharmonic'` entries
        :rtype: dict | list[dict]
        """
        res = []
        for init, sublist in sb.items():
            harm = np.empty((len(sublist), 2), dtype=float)
            anh = np.empty((len(sublist), 2), dtype=float)
            states = []
            for i,(state, vals) in enumerate(sublist):
                states.append(state)
                harm[i][0] = float(vals[0])
                harm[i][1] = float(vals[1])
                anh[i][0] = float(vals[2])
                anh[i][1] = float(vals[3])

            res.append({
                'states':states,
                'harmonic':harm,
                'anharmonic':anh
            })
        if len(res) == 1:
            res = res[0]
        return res
    def parse_spectrum_blocks(self, spec_str):
        if isinstance(spec_str, (list, tuple)):
            spec_str = '\n'.join(spec_str)
        result = []
        for initial, rows in self._grouped_rows(spec_str, 4):
            values = np.array([v for s, v in rows])
            result.append(dict(initial_state=initial, states=[s for s, v in rows],
                               harmonic=values[:, :2], anharmonic=values[:, 2:]))
        return result

    class TransitionMomentBlockParser(StringLineByLineReader):
        def __init__(self, spec_str, **opts):
            """
            **LLM Docstring**

            Set up a line-by-line reader for a transition-moment-correction table block, whose sub-blocks are delimited by `" Initial State:"` header lines.

            :param spec_str: the raw text of the transition-moment block to parse
            :type spec_str: str
            :param opts: extra options forwarded to the base `StringLineByLineReader.__init__`
            :type opts: dict
            :return: None
            :rtype: None
            """
            if isinstance(spec_str, (list, tuple)):
                spec_str = '\n'.join(spec_str)
            super().__init__(spec_str, max_nesting_depth=0, **opts)
        def check_tag(self, line:str, depth: int = 0, active_tag=None, label: str = None, history: list[str] = None):
            """
            **LLM Docstring**

            Skip blank lines, header rows, and deeply-indented continuation lines, and recognize `" Initial State:"` lines as the start of a new per-initial-state sub-block.

            :param line: the current line being classified
            :type line: str
            :param depth: the current nesting depth, unused
            :type depth: int
            :param active_tag: the currently active block tag, unused
            :type active_tag: object
            :param label: the current block label, unused
            :type label: str | None
            :param history: the tag history, unused
            :type history: list[str] | None
            :return: `LineReaderTags.SKIP`, a `(BLOCK_START, label, None)` triple for a new initial-state block, or `None` for ordinary content
            :rtype: object | tuple | None
            """
            block_tag = 'Initial State:'
            stripped = line.strip()
            if not stripped or stripped.startswith("State") or line.startswith(" "*5):
                return self.LineReaderTags.SKIP
            elif stripped.startswith(block_tag):
                # see the matching note in SpectrumBlockParser.check_tag above -- only the first
                # "Initial State:" header in the log text has a leading space
                return self.LineReaderTags.BLOCK_START, stripped[len(block_tag):].strip(), None
            elif stripped and set(stripped) == {'-'}:
                # dashed separator between per-initial-state sub-blocks; see the matching note above
                return self.LineReaderTags.SKIP
        def handle_block_line(self, label, line, depth=0, history:list[str]=None):
            """
            **LLM Docstring**

            Split a data row of a transition-moment sub-block into the final-state label and its numeric correction columns, using the label's own width to determine the split point.

            :param label: the enclosing sub-block's initial-state label, used to determine the column width
            :type label: str
            :param line: the raw data-row line to parse
            :type line: str
            :param depth: the current nesting depth, unused
            :type depth: int
            :param history: the tag history, unused
            :type history: list[str] | None
            :return: `(state_label, value_tokens)`
            :rtype: tuple[str, list[str]]
            """
            occupation_row = VPTAnalyzerLogParser._split_occupation_row(line)
            if occupation_row is not None:
                return occupation_row
            n = len(label)
            line = line.strip()
            state = line[:n]
            return state, line[n:].split()

    _indexer = None
    @classmethod
    def load_term_counts(cls, nterms):
        if nterms < 1:
            raise ValueError('transition-moment table has no terms')
        counts, total, order = [], 0, 0
        while total < nterms:
            width = (order + 1) * (order + 2) // 2
            counts.append(width)
            total += width
            order += 1
        if total != nterms:
            raise ValueError('transition-moment table contains an incomplete order')
        return counts

    @classmethod
    def reformat_tm_block(cls, sb):
        """
        **LLM Docstring**

        Convert a parsed transition-moment-correction block (per-initial-state groups of `(state_label, value_tokens)` rows) into a list of per-initial-state dicts holding the final-state labels and their per-order correction arrays (split from the flat value-token list using `load_term_counts`).

        :param sb: the parsed block data, as returned by `TransitionMomentBlockParser`
        :type sb: dict
        :return: a single dict (if there was only one initial state) or list of dicts, each with `'states'` and `'corrections'` (a list of per-order arrays) entries
        :rtype: dict | list[dict]
        """
        res = []
        for init, sublist in sb.items():
            counts = cls.load_term_counts(len(sublist[0][1]))
            blocks = [
                np.empty((len(sublist), n), dtype=float)
                for n in counts
            ]
            states = []
            for i,(state, vals) in enumerate(sublist):
                states.append(state)
                s = 0
                for n,p in enumerate(counts):
                    blocks[n][i, :] = [float(v) for v in vals[s:s+p]]
                    s += p
            res.append({
                'states':states,
                'corrections':blocks
            })
        if len(res) == 1:
            res = res[0]
        return res
    def parse_tm_blocks(self, spec_str):
        if isinstance(spec_str, (list, tuple)):
            spec_str = '\n'.join(spec_str)
        terms = re.findall(r'<(\d+)\|M\((\d+)\)\|(\d+)>', spec_str.splitlines()[0 if spec_str.lstrip().startswith('State') else 1])
        if not terms:
            raise ValueError('transition moments have no term headings')
        orders = [sum(map(int, t)) for t in terms]
        result = []
        for initial, rows in self._grouped_rows(spec_str, len(terms)):
            values = np.array([v for s, v in rows])
            result.append(dict(initial_state=initial, states=[s for s, v in rows],
                terms=[tuple(map(int, t)) for t in terms],
                corrections=[values[:, [i for i, o in enumerate(orders) if o == order]]
                             for order in range(max(orders) + 1)]))
        return result

    @property
    def transition_moment_corrections(self):
        return self._dipole_blocks(False)

    @property
    def deperturbed_transition_moment_corrections(self):
        return self._dipole_blocks(True)



    @property
    def log_blocks(self):
        """Ordered McUtils blocks for one run, including every nested scientific table.

        Appended logs select the last run by default; ``run_index`` selects another.
        Unlike the condensed tree, this preserves repeated tags and their context.
        """
        if self._log_blocks is None:
            with self:
                self.seek(0)
                blocks = list(self.get_blocks())
            runs = [b for b in blocks if not isinstance(b, str) and b.tag in
                    {'Starting Perturbation Theory Runner', 'Running VPT', 'Analytic VPT run (total)', 'Analytic VPT simple run (total)'}]
            self._log_blocks = [runs[self.run_index]] if runs else blocks
        return self._log_blocks

    def find_blocks(self, tag, blocks=None):
        """Find all exact tags recursively without discarding sibling blocks."""
        found = []
        for block in self.log_blocks if blocks is None else blocks:
            if not isinstance(block, str):
                if block.tag == tag:
                    found.append(block)
                found.extend(self.find_blocks(tag, block.lines))
        return found

    @staticmethod
    def block_text(block):
        return '\n'.join(line for line in block.lines if isinstance(line, str))

    def table_text(self, *tags):
        for tag in tags:
            blocks = self.find_blocks(tag)
            if blocks:
                return self.block_text(blocks[-1])
        raise NotImplementedError('log does not contain {}'.format(' or '.join(tags)))

    _state_label_pattern = re.compile(r'^(?:\(\)|(?:\d+\(\d+\))+)$')

    @classmethod
    def parse_state_label(cls, label, ndim=None):
        """Decode compact (highest frequency first) or legacy vector labels."""
        label = label.strip()
        if cls._state_label_pattern.fullmatch(label):
            pairs = [(int(p), int(n)) for p, n in re.findall(r'(\d+)\((\d+)\)', label)]
            required = max((p for p, n in pairs), default=0)
            if ndim is None:
                ndim = max(required, 1)
            if required > ndim or any(p < 1 for p, n in pairs) or len({p for p, n in pairs}) != len(pairs):
                raise ValueError('invalid state label {!r} for {} modes'.format(label, ndim))
            state = [0] * ndim
            for p, n in pairs:
                state[-p] = n
        else:
            vector = label.strip('[]() ')
            if re.fullmatch(r'\d+(?:[\s,]+\d+)*', vector) is None:
                raise ValueError('invalid state label {!r}'.format(label))
            state = [int(n) for n in re.split(r'[\s,]+', vector)]
            if ndim is not None and len(state) != ndim:
                raise ValueError('state dimension does not match {} modes'.format(ndim))
        return tuple(state)

    @classmethod
    def _state_row(cls, line, nvalues=None):
        """Separate state labels from numeric data independently of printed width."""
        if '|' in line:
            fields = [s.strip() for s in line.split('|')]
            try:
                cls.parse_state_label(fields[0])
            except ValueError:
                return None
            return fields[0], fields[1:]
        compact = cls._split_occupation_row(line)
        if compact is not None:
            return compact
        if nvalues is not None:
            fields = line.split()
            if len(fields) > nvalues:
                label = ' '.join(fields[:-nvalues])
                try:
                    cls.parse_state_label(label)
                except ValueError:
                    return None
                return label, fields[-nvalues:]

    @staticmethod
    def _number(value):
        if value in {'-', '--'}:
            return np.nan
        return float(value.replace('D', 'E').replace('d', 'e'))

    def _grouped_rows(self, text, nvalues):
        groups = []
        initial = '()'
        rows = []
        for line in text.splitlines():
            match = re.match(r'^\s*Initial State:\s*(.*?)\s*$', line)
            if match is not None:
                if rows:
                    groups.append((initial, rows))
                initial, rows = match.group(1), []
                continue
            row = self._state_row(line, nvalues)
            if row is not None:
                label, values = row
                if len(values) != nvalues:
                    raise ValueError('expected {} columns for {}, got {}'.format(nvalues, label, len(values)))
                rows.append((label, [self._number(v) for v in values]))
        if rows:
            groups.append((initial, rows))
        return groups

    def _energy_table(self, deperturbed=False):
        tags = ('Deperturbed Energies', 'States Energies') if deperturbed else ('Degenerate Energies', 'States Energies')
        text = self.table_text(*tags)
        rows = []
        for line in text.splitlines():
            if rows and (line.strip().startswith('State') or set(line.strip()) == {'-'}):
                break  # later initial-state tables repeat these same absolute energies
            row = self._state_row(line, 4)
            if row is not None:
                label, vals = row
                if len(vals) not in {2, 4}:
                    raise ValueError('invalid energy row for {}'.format(label))
                rows.append((label, [self._number(v) for v in vals]))
        if not rows:
            raise ValueError('empty energy table')
        values = np.array([v for s, v in rows])
        if values.shape[1] == 4:
            # First row is the absolute reference energy; remaining rows are gaps.
            reference = np.flatnonzero(np.isfinite(values[:, 0]))
            if len(reference) != 1:
                raise ValueError('energy table must contain one absolute reference row')
            ref = reference[0]
            absolute = values[:, 2:] + values[ref, :2]
            absolute[ref] = values[ref, :2]
        else:
            # Legacy two-column tables also print ZPE followed by gaps.
            absolute = values.copy()
            absolute[1:] += values[0]
        return [s for s, v in rows], values, absolute

    @property
    def absolute_energies(self):
        return self._energy_table()[2][:, 1] * UnitsData.convert('Wavenumbers', 'Hartrees')

    @property
    def absolute_zero_order_energies(self):
        return self._energy_table()[2][:, 0] * UnitsData.convert('Wavenumbers', 'Hartrees')

    @property
    def absolute_deperturbed_energies(self):
        return self._energy_table(True)[2][:, 1] * UnitsData.convert('Wavenumbers', 'Hartrees')

    @property
    def target_states(self):
        labels = self._energy_table()[0]
        widths = [len(self.parse_state_label(s)) for s in labels]
        # An occupation-only log may omit inactive modes; allow ndim explicitly.
        ndim = self.ndim if self.ndim is not None else max(widths)
        return np.array([self.parse_state_label(s, ndim) for s in labels], dtype=int)

    @property
    def energy_contributions(self):
        text = self.table_text('Energy Corrections')
        terms = re.findall(r'<0\|dH\((\d+)\)\|(\d+)>', text.splitlines()[0])
        if not terms:
            raise ValueError('energy corrections have no term headings')
        rows = self._grouped_rows(text, len(terms))[0][1]
        return dict(states=[s for s, v in rows], terms=[(int(h), int(w)) for h, w in terms],
                    values=np.array([v for s, v in rows]) * UnitsData.convert('Wavenumbers', 'Hartrees'),
                    units='Hartrees')

    @property
    def energy_corrections(self):
        contributions = self.energy_contributions
        terms, values = contributions['terms'], contributions['values']
        labels = self._energy_table()[0]
        index = {s: i for i, s in enumerate(contributions['states'])}
        values = values[[index[s] for s in labels]]
        result = np.zeros((len(labels), 1 + max(h + w for h, w in terms)))
        result[:, 0] = self.absolute_zero_order_energies
        for order in {h + w for h, w in terms}:
            # Missing printed contributions remain unknown, rather than becoming zero.
            result[:, order] = np.sum(values[:, [i for i, (h, w) in enumerate(terms) if h + w == order]], axis=1)
        return result

    @property
    def run_options(self):
        return {tag: dict(line.strip().split(':', 1) for line in self.table_text(tag).splitlines()
                          if ':' in line)
                for tag in ('Hamiltonian Options', 'Solver Options', 'Runtime Options') if self.find_blocks(tag)}

    @staticmethod
    def _matrix(text):
        rows = []
        if '...' in text:
            raise ValueError('log matrix was truncated')
        bracket_rows = re.findall(r'\[([^\[\]]+)\]', text, re.S)
        for line in bracket_rows or text.splitlines():
            tokens = line.strip().strip('[]').split()
            if tokens:
                if '...' in tokens:
                    raise ValueError('log matrix was truncated')
                rows.append([float(v.replace('D', 'E')) for v in tokens])
        result = np.array(rows)
        if result.ndim != 2 or result.shape[0] != result.shape[1]:
            raise ValueError('log matrix is not a complete square matrix')
        return result

    @property
    def resonance_blocks(self):
        result = []
        def state_labels(block):
            if not (block.tag == 'states' or re.fullmatch(r'(?:degenerate (?:block|group)|block) \d+', block.tag, re.I)):
                return None
            labels = []
            for line in self.block_text(block).splitlines():
                label = line.strip().strip('[]').strip()
                try:
                    self.parse_state_label(label)
                except ValueError:
                    continue
                labels.append(label)
            return labels or None
        def visit(blocks, preceding=None):
            for i, block in enumerate(blocks):
                if isinstance(block, str):
                    continue
                labels = state_labels(block)
                if labels:
                    preceding = labels
                if block.tag in {'Effective Hamiltonian', 'non-degenerate Hamiltonian'}:
                    if preceding is None:
                        raise ValueError('resonance Hamiltonian has no state labels')
                    ham = self._matrix(self.block_text(block))
                    if len(preceding) != len(ham):
                        raise ValueError('resonance state labels do not match Hamiltonian')
                    contributions = None
                    sorting = None
                    for sibling in blocks[i + 1:]:
                        if isinstance(sibling, str):
                            match = re.search(r'sorting: \[(.*?)\]', sibling)
                            if match:
                                sorting = [int(v) for v in match.group(1).split(',')]
                        elif sibling.tag == 'contributions':
                            contributions = self._matrix(self.block_text(sibling))
                        elif sibling.tag in {'Effective Hamiltonian', 'non-degenerate Hamiltonian'} or state_labels(sibling):
                            break
                    result.append(dict(states=list(preceding), hamiltonian=ham,
                        units='Wavenumbers', energy_reference='deperturbed ZPE',
                        contributions=contributions, contribution_units='percent',
                        sorting=sorting, rotations=None))
                visit(block.lines, preceding)
        visit(self.log_blocks)
        return result

    @property
    def state_transformations(self):
        """Signed initial/final-space matrices, when the analytic runner logs them.

        The printed state labels identify only the resonant subset. Preserve that
        distinction rather than labeling the full matrix with an incomplete axis.
        """
        result = []
        def visit(blocks):
            for block in blocks:
                if isinstance(block, str):
                    continue
                match = re.fullmatch(r'(Initial|Final) states \((.*)\)', block.tag)
                if match:
                    lines = self.block_text(block).splitlines()
                    start = next((i for i, line in enumerate(lines) if line.strip().startswith('[')), None)
                    if start is None:
                        raise ValueError('state transformation has no matrix')
                    labels = [line.strip() for line in lines[:start] if line.strip()]
                    for label in labels:
                        self.parse_state_label(label)
                    index_text = re.sub(r'np\.int(?:32|64)\((-?\d+)\)', r'\1', match.group(2))
                    try:
                        indices = ast.literal_eval(index_text)
                    except (SyntaxError, ValueError) as exc:
                        raise ValueError('invalid resonance indices in transformation report') from exc
                    if (not isinstance(indices, list) or len(indices) != len(labels)
                            or any(not isinstance(pair, tuple) or len(pair) != 2
                                   or any(type(i) is not int or i < 0 for i in pair) for pair in indices)):
                        raise ValueError('invalid resonance indices in transformation report')
                    result.append(dict(side=match.group(1).lower(), states=None,
                        resonant_states=labels, resonance_indices=indices,
                        matrix=self._matrix('\n'.join(lines[start:]))))
                visit(block.lines)
        visit(self.log_blocks)
        return result

    @property
    def operator_data(self):
        text = self.table_text('Operator Data')
        result, name, lines = [], 'Operator', []
        def append():
            for initial, rows in self._grouped_rows('\n'.join(lines), 2):
                values = np.array([v for s, v in rows])
                result.append(dict(keys=[name], initial_state=initial, states=[s for s, v in rows],
                                   harmonic=values[:, :1], values=values[:, 1:]))
        for line in text.splitlines():
            heading = re.match(r'^\s*=+\s*(.*?)\s*=+\s*$', line)
            if heading:
                append()
                name, lines = heading.group(1), []
            else:
                lines.append(line)
        append()
        return result

    def _dipole_blocks(self, deperturbed=False):
        suffix = ' Deperturbed Dipole Contributions' if deperturbed else ' Dipole Contributions'
        if deperturbed and not self.find_blocks('X' + suffix):
            if self.find_blocks('Degenerate Energies'):
                raise NotImplementedError('deperturbed dipole contributions were not logged')
            return self.transition_moment_corrections
        axes = [self.parse_tm_blocks(self.table_text(a + suffix)) for a in 'XYZ']
        if len({len(a) for a in axes}) != 1:
            raise ValueError('dipole axes have different initial-state counts')
        result = []
        for group in zip(*axes):
            x = group[0]
            if any(g['states'] != x['states'] or g['initial_state'] != x['initial_state'] for g in group[1:]):
                raise ValueError('dipole axes have different state labels')
            result.append(dict(initial_state=x['initial_state'], states=x['states'], corrections=list(group)))
        return result

class AnalyticVPTLogParser(VPTAnalyzerLogParser):
    """Read analytic runner tables, retaining state labels and all printed orders.

    Parser energy pairs retain the legacy ZPE/gap convention in wavenumbers;
    ``absolute_*_energies`` and the analyzer return absolute Hartree energies.
    """

    def _analytic_rows(self, text):
        initial, rows, result = '()', [], []
        for line in text.splitlines():
            match = re.match(r'^\s*=+\s*(.*?)\s*=+\s*$', line)
            if match and self._state_label_pattern.fullmatch(match.group(1)):
                if rows:
                    result.append((initial, rows))
                initial, rows = match.group(1), []
                continue
            row = self._state_row(line)
            if row is not None:
                label, values = row
                rows.append((label, [self._number(v) for v in values]))
        if rows:
            result.append((initial, rows))
        return result

    def _energy_table(self, deperturbed=False):
        text = self.table_text('Calculating frequency corrections')
        rows = self._analytic_rows(text)
        if not rows:
            raise ValueError('empty analytic energy table')
        rows = rows[0][1]
        labels = [s for s, v in rows]
        vals = np.array([v for s, v in rows])
        if vals.shape[1] < 2:
            raise ValueError('analytic energies have no harmonic corrections')
        harm = vals[:, 1].copy()
        anh = vals[:, 0].copy()
        ground = [i for i, s in enumerate(labels) if not any(self.parse_state_label(s))]
        if len(ground) != 1:
            raise NotImplementedError('absolute energies require a logged ground state')
        ref = ground[0]
        if not deperturbed and self.find_blocks('Handling degeneracies'):
            mixed = self._analytic_rows(self.table_text('Handling degeneracies'))
            if not mixed:
                raise NotImplementedError('mixed energies were not logged')
            lookup = {s: v[0] for s, v in mixed[0][1]}
            anh = np.array([lookup[s] for s in labels])
        absolute = np.column_stack([harm + harm[ref], anh + anh[ref]])
        absolute[ref] = [harm[ref], anh[ref]]
        return labels, np.column_stack([harm, anh]), absolute

    @property
    def harmonic_energies(self):
        labels, values, _ = self._energy_table()
        return labels, values[:, 0]

    zero_order_energies = harmonic_energies

    @property
    def energies(self):
        labels, values, _ = self._energy_table()
        return labels, values[:, 1]

    @property
    def deperturbed_energies(self):
        labels, values, _ = self._energy_table(True)
        return labels, values[:, 1]

    @property
    def energy_corrections(self):
        text = self.table_text('Calculating frequency corrections')
        rows = self._analytic_rows(text)[0][1]
        headings = next((line for line in text.splitlines() if 'ZPE/Freq.' in line), None)
        if headings is None:
            raise ValueError('analytic corrections have no order headings')
        orders = [int(s.strip()) for s in headings.split('|')[2:]]
        values = np.array([v[1:] for s, v in rows])
        if len(orders) != values.shape[1]:
            raise ValueError('analytic correction columns do not match order headings')
        result = np.zeros((len(rows), max(orders) + 1))
        ground = next(i for i, (s, v) in enumerate(rows) if not any(self.parse_state_label(s)))
        absolute = values + values[ground]
        absolute[ground] = values[ground]
        result[:, orders] = absolute * UnitsData.convert('Wavenumbers', 'Hartrees')
        return result

    @property
    def energy_contributions(self):
        raise NotImplementedError('analytic text logs contain order sums, not individual energy terms')

    def _spectrum_text(self):
        # Spectra are printed as sibling lines immediately after Transition Moments.
        for parent in self._walk_blocks(self.log_blocks):
            children = parent.lines
            for i, child in enumerate(children):
                if not isinstance(child, str) and child.tag == 'Transition Moments:':
                    lines = []
                    for item in children[i + 1:]:
                        if not isinstance(item, str):
                            break
                        lines.append(item)
                    return '\n'.join(lines)
        raise NotImplementedError('analytic spectra were not logged')

    @classmethod
    def _walk_blocks(cls, blocks):
        for block in blocks:
            if not isinstance(block, str):
                yield block
                yield from cls._walk_blocks(block.lines)

    @property
    def spectra(self):
        result = []
        for initial, rows in self._analytic_rows(self._spectrum_text()):
            values = np.array([v for s, v in rows])
            if values.shape[1] not in {4, 6}:
                raise ValueError('analytic spectrum requires four or six numeric columns')
            block = dict(initial_state=initial, states=[s for s, v in rows],
                         harmonic=values[:, :2], anharmonic=values[:, 2:4])
            if values.shape[1] == 6:
                block['deperturbed'] = values[:, 4:]
            result.append(block)
        if not result:
            raise NotImplementedError('analytic spectra were not logged')
        return result

    @property
    def deperturbed_spectra(self):
        if not self.find_blocks('Handling degeneracies'):
            return self.spectra
        if any('deperturbed' not in b for b in self.spectra):
            raise NotImplementedError('deperturbed spectra were not logged')
        return [dict(b, anharmonic=b['deperturbed']) for b in self.spectra]

    @property
    def transition_moment_corrections(self):
        result = []
        for initial, rows in self._analytic_rows(self.table_text('Transition Moments:')):
            values = np.array([v for s, v in rows])
            if values.shape[1] < 6 or values.shape[1] % 3:
                raise ValueError('analytic transition moments require XYZ totals and complete orders')
            result.append(dict(initial_state=initial, states=[s for s, v in rows],
                               transition_moment=values[:, :3],
                               corrections=values[:, 3:].reshape(len(rows), -1, 3).transpose(1, 0, 2)))
        return result

    @property
    def deperturbed_transition_moment_corrections(self):
        # Printed order columns precede the final resonance transformation.
        return self.transition_moment_corrections

    @property
    def operator_data(self):
        text = self.table_text('Operator Corrections:')
        header = next((line for line in text.splitlines() if line.strip().startswith('States')), None)
        if header is None:
            raise ValueError('operator table has no component headings')
        top = next((line for line in text.splitlines() if 'Operator' in line and '|' in line), '')
        orders = re.findall(r'Order (\d+)', top)
        fields = [s.strip() for s in header.split('|')[1:]]
        ncomponents, remainder = divmod(len(fields), len(orders) + 1)
        if remainder or ncomponents == 0:
            raise ValueError('operator table has inconsistent columns')
        result = []
        for initial, rows in self._analytic_rows(text):
            values = np.array([v for s, v in rows])
            if values.shape[1] != len(fields):
                raise ValueError('operator data does not match headings')
            result.append(dict(initial_state=initial, states=[s for s, v in rows],
                keys=fields[:ncomponents], values=values[:, :ncomponents], orders=list(map(int, orders)),
                corrections=values[:, ncomponents:].reshape(len(rows), -1, ncomponents).transpose(1, 0, 2)))
        return result

class VPTResultsLoader:
    """Adapt matrix/analytic results and logs to a shared scientific interface.

    State energies and corrections are in Hartrees; spectra use wavenumbers and
    km/mol. Transition moments retain the runner's atomic-unit convention.
    Unlogged quantities raise NotImplementedError; malformed data raises ValueError.
    """
    checkpoint_file_types = {'.npz', '.json', '.hdf5', '.h5'}
    log_file_extension = '.txt'

    def __init__(self, res, res_type=None, *, runner=None, ndim=None, run_index=-1):
        self.runner = runner
        if isinstance(res, tuple) and len(res) == 2 and isinstance(res[0], (VPTRunner, AnalyticVPTRunner)):
            self.runner, res = res
        if isinstance(res_type, str):
            res_type = VPTResultsSource(res_type)
        if isinstance(res, (str, os.PathLike, io.StringIO)):
            if res_type is None:
                res_type = self.resolve_file_res_type(res)
            if res_type == VPTResultsSource.Checkpoint:
                res = Checkpointer.from_file(os.fspath(res))
            else:
                parser = AnalyticVPTLogParser if res_type == VPTResultsSource.AnalyticLogFile else VPTAnalyzerLogParser
                res = parser(res, ndim=ndim, run_index=run_index)
        self.data = res
        self.res_type = self.get_res_type(res) if res_type is None else res_type

    @classmethod
    def resolve_file_res_type(cls, res):
        if isinstance(res, io.StringIO):
            content = res.getvalue()
        else:
            if os.path.splitext(os.fspath(res))[1].lower() in cls.checkpoint_file_types:
                return VPTResultsSource.Checkpoint
            with open(res) as stream:
                content = stream.read()
        # Recognize exact banner tags, rather than arbitrary quoted option text.
        classic = list(re.finditer(r'^>>-+ Starting Perturbation Theory Runner -+.*$', content, re.M))
        analytic = list(re.finditer(r'^\s*(?:>>-+ Running VPT -+|::> Running VPT|>>-+ Analytic VPT (?:simple )?run \(total\)).*$', content, re.M))
        if analytic and (not classic or analytic[-1].start() > classic[-1].start()):
            return VPTResultsSource.AnalyticLogFile
        if classic or re.search(r'(?:States Energies|Degenerate Energies|IR Data)', content):
            return VPTResultsSource.LogFile
        raise ValueError('file is not a recognized VPT results log')

    def get_res_type(self, res):
        for cls, source in ((PerturbationTheoryWavefunctions, VPTResultsSource.Wavefunctions),
                            (AnalyticPerturbationTheoryCorrections, VPTResultsSource.AnalyticCorrections),
                            (Checkpointer, VPTResultsSource.Checkpoint),
                            (AnalyticVPTLogParser, VPTResultsSource.AnalyticLogFile),
                            (VPTAnalyzerLogParser, VPTResultsSource.LogFile)):
            if isinstance(res, cls):
                return source
        raise ValueError('do not know how to load PT results from {}'.format(type(res).__name__))

    @property
    def is_log(self):
        return self.res_type in {VPTResultsSource.LogFile, VPTResultsSource.AnalyticLogFile}

    @property
    def is_analytic(self):
        return self.res_type in {VPTResultsSource.AnalyticCorrections, VPTResultsSource.AnalyticLogFile}

    def _unavailable(self, name):
        raise NotImplementedError('{} is not available from {}'.format(name, self.res_type.value))

    def _checkpoint_item(self, *keys):
        value = self.data
        try:
            for key in keys:
                value = value[key]
        except KeyError:
            return self._unavailable('checkpoint ' + '/'.join(keys))
        return value

    def _hamiltonian(self):
        if isinstance(self.runner, VPTRunner):
            return self.runner.hamiltonian
        if self.runner is not None:
            return self.runner.ham
        return getattr(getattr(self.data, 'corrs', None), 'hamiltonian', None)

    def potential_terms(self):
        if self.res_type == VPTResultsSource.Checkpoint:
            return self._checkpoint_item('potential_terms')
        ham = self._hamiltonian()
        if ham is not None:
            return ham.V_terms
        return self._unavailable('potential terms')

    def kinetic_terms(self):
        if self.res_type == VPTResultsSource.Checkpoint:
            return dict(G_matrix=self._checkpoint_item('gmatrix_terms'),
                        coriolis=self.data.get('coriolis_terms'), pseudopotential=self.data.get('pseudopotential_terms'))
        ham = self._hamiltonian()
        if ham is None:
            return self._unavailable('kinetic terms')
        return dict(G_matrix=ham.G_terms, coriolis=ham.coriolis_terms, pseudopotential=ham.pseudopotential_term)

    def dipole_terms(self):
        if self.res_type == VPTResultsSource.Checkpoint:
            return self._checkpoint_item('dipole_terms')
        if self.res_type == VPTResultsSource.Wavefunctions:
            return self.data.dipole_terms
        if isinstance(self.runner, AnalyticVPTRunner):
            return self.runner.dipole_expansion
        return self._unavailable('dipole terms')

    def basis(self):
        if self.res_type == VPTResultsSource.Checkpoint:
            return self.data['corrections']['total_states']
        if self.is_log:
            return self._unavailable('total coupled basis')
        return self.data.states if self.is_analytic else self.data.corrs.total_basis

    def target_states(self):
        if self.is_log:
            return self.data.target_states
        if self.res_type == VPTResultsSource.Checkpoint:
            return self.data['corrections']['states']
        return self.data.states.excitations if self.is_analytic else self.data.corrs.states.excitations

    def energy_corrections(self):
        if self.is_log:
            return self.data.energy_corrections
        if self.res_type == VPTResultsSource.Checkpoint:
            return self.data['corrections']['energies']
        if self.is_analytic:
            if self.data.energy_corrections is None:
                return self._unavailable('energy corrections')
            values = np.asarray(self.data.energy_corrections).T
            result = np.zeros((len(values), 2 * values.shape[1] - 1))
            result[:, ::2] = values
            return result
        return self.data.corrs.energy_corrs

    def energies(self):
        if self.is_log:
            return self.data.absolute_energies
        if self.res_type == VPTResultsSource.Checkpoint:
            mixed = self.degenerate_energies()
            return mixed if mixed is not None else np.sum(self.energy_corrections(), axis=1)
        if self.is_analytic and self.data.energy_corrections is None:
            return self._unavailable('energies')
        return self.data.energies

    def zero_order_energies(self):
        if self.is_log:
            return self.data.absolute_zero_order_energies
        return self.energy_corrections()[:, 0]

    def deperturbed_energies(self):
        if self.is_log:
            return self.data.absolute_deperturbed_energies
        if self.res_type == VPTResultsSource.Checkpoint:
            return np.sum(self.energy_corrections(), axis=1)
        if self.is_analytic and self.data.energy_corrections is None:
            return self._unavailable('deperturbed energies')
        return self.data.deperturbed_energies

    def wavefunction_corrections(self):
        if self.res_type == VPTResultsSource.Wavefunctions:
            return self.data.corrs.wfn_corrections
        if self.res_type == VPTResultsSource.Checkpoint:
            return self._checkpoint_item('corrections', 'wavefunctions')
        return self._unavailable('wavefunction corrections')

    def transition_moment_corrections(self):
        if self.res_type == VPTResultsSource.Checkpoint:
            return self._checkpoint_item('transition_moments')
        value = self.data.transition_moment_corrections
        if value is None:
            return self._unavailable('transition-moment corrections')
        return value

    def deperturbed_transition_moment_corrections(self):
        if self.res_type == VPTResultsSource.Checkpoint:
            return self._checkpoint_item('nondegenerate_transition_moments')
        if self.is_log:
            return self.data.deperturbed_transition_moment_corrections
        return self.transition_moment_corrections() if self.is_analytic else self.data.deperturbed_transition_moment_corrections

    def transition_moment_blocks(self, deperturbed=False):
        """Explicit initial/final state axes, with a (final state, XYZ) moment array."""
        if self.is_log:
            blocks = self.data.deperturbed_transition_moment_corrections if deperturbed else self.data.transition_moment_corrections
            if self.is_analytic:
                return [dict(b, transition_moment=np.sum(b['corrections'], axis=0)) if deperturbed else b for b in blocks]
            return [dict(initial_state=b['initial_state'], states=b['states'],
                         transition_moment=np.array([sum(np.sum(c, axis=1) for c in axis['corrections'])
                                                    for axis in b['corrections']]).T) for b in blocks]
        if self.is_analytic:
            if self.data.transition_moment_corrections is None:
                return self._unavailable('transition moments')
            moments = self.data.deperturbed_transition_moments if deperturbed else self.data.transition_moments
            return [dict(initial_state=tuple(initial), states=np.asarray(finals),
                         transition_moment=np.array([a[k][j] for a in moments]).T)
                    for k, (initials, finals) in enumerate(self.data.state_lists) for j, initial in enumerate(initials)]
        if self.res_type == VPTResultsSource.Wavefunctions:
            moments = self._moments(deperturbed)
            states = self.target_states()
            return [dict(initial_state=tuple(states[i]), states=states, transition_moment=moments[:, j].T)
                    for j, i in enumerate(self.data.initial_state_indices)]
        return self._unavailable('explicit transition-moment blocks')

    def _moments(self, deperturbed=False):
        if self.is_log or self.is_analytic:
            blocks = self.transition_moment_blocks(deperturbed)
            states = self.target_states()
            ndim = states.shape[1]
            parse = lambda s: VPTAnalyzerLogParser.parse_state_label(s, ndim) if isinstance(s, str) else tuple(s)
            initials = list(dict.fromkeys(parse(b['initial_state']) for b in blocks))
            index = {tuple(s): i for i, s in enumerate(states)}
            result = np.full((3, len(initials), len(states)), np.nan)
            for b in blocks:
                i = initials.index(parse(b['initial_state']))
                inds = [index[parse(s)] for s in b['states']]
                existing = result[:, i, inds]
                values = b['transition_moment'].T
                if np.any(np.isfinite(existing) & ~np.isclose(existing, values, atol=1e-12)):
                    raise ValueError('overlapping transition blocks disagree')
                result[:, i, inds] = values
            return result
        components = self.deperturbed_transition_moment_corrections() if deperturbed else self.transition_moment_corrections()
        return np.array([sum(sum(np.asarray(term) for term in order[a]) for order in components) for a in range(3)])

    def transition_moments(self):
        return self._moments()

    def deperturbed_transition_moments(self):
        return self._moments(True)

    def spectrum_blocks(self):
        if self.is_log:
            return self.data.spectra
        if self.is_analytic:
            if self.data.transition_moment_corrections is None:
                return self._unavailable('spectra')
            return [dict(initial_state=tuple(initial), states=np.asarray(finals),
                         harmonic=np.column_stack([harm[k][j].frequencies, harm[k][j].intensities]),
                         anharmonic=np.column_stack([mixed[k][j].frequencies, mixed[k][j].intensities]),
                         deperturbed=np.column_stack([dep[k][j].frequencies, dep[k][j].intensities]))
                    for harm, mixed, dep in [(self.data.harmonic_spectra, self.data.spectra, self.data.deperturbed_spectra)]
                    for k, (initials, finals) in enumerate(self.data.state_lists) for j, initial in enumerate(initials)]
        if self.res_type == VPTResultsSource.Wavefunctions:
            states = self.target_states()
            h2w = UnitsData.convert('Hartrees', 'Wavenumbers')
            harmonic = self.zero_order_energies() * h2w
            energies = self.energies() * h2w
            dep = self.deperturbed_energies() * h2w
            moments = self._moments()
            depmoments = self._moments(True)
            zeromoments = np.array([sum(np.asarray(term) for term in self.data.deperturbed_transition_moment_corrections[0][a]) for a in range(3)])
            unit = UnitsData.convert('OscillatorStrength', 'KilometersPerMole') / h2w
            result = []
            for j, i in enumerate(self.data.initial_state_indices):
                selection = np.arange(len(states)) != i
                arrays = []
                for eng, tm in [(harmonic, zeromoments), (energies, moments), (dep, depmoments)]:
                    freq = eng - eng[i]
                    arrays.append(np.column_stack([freq[selection], (unit * freq * np.sum(tm[:, j] ** 2, axis=0))[selection]]))
                result.append(dict(initial_state=tuple(states[i]), states=states[selection],
                                   harmonic=arrays[0], anharmonic=arrays[1], deperturbed=arrays[2]))
            return result
        if self.res_type == VPTResultsSource.Checkpoint:
            raw = self._checkpoint_item('spectrum')
            harmonic = self._checkpoint_item('zero_order_spectrum')
            if not isinstance(raw, dict):
                raw, harmonic = {'state_0': raw}, {'state_0': harmonic}
            states = self.target_states()
            result = []
            for key, (freq, ints) in raw.items():
                initial = int(key.removeprefix('state_'))
                freq, ints = np.asarray(freq), np.asarray(ints)
                hf, hi = map(np.asarray, harmonic[key])
                finals = np.arange(len(states))
                if len(freq) == len(states):
                    mask = finals != initial
                    finals, freq, ints, hf, hi = finals[mask], freq[mask], ints[mask], hf[mask], hi[mask]
                else:
                    finals = finals[finals != initial]
                if len(freq) != len(finals) or len(hf) != len(finals):
                    raise ValueError('checkpoint spectra do not match the target states')
                result.append(dict(initial_state=tuple(states[initial]), states=states[finals],
                    harmonic=np.column_stack([hf * UnitsData.convert('Hartrees', 'Wavenumbers'), hi]),
                    anharmonic=np.column_stack([freq * UnitsData.convert('Hartrees', 'Wavenumbers'), ints])))
            return result
        return self._unavailable('explicit spectrum blocks')

    def spectrum(self):
        if self.res_type == VPTResultsSource.Checkpoint and isinstance(self.data['spectrum'], dict):
            return DiscreteSpectrum(*self.spectrum_blocks()[0]['anharmonic'].T)
        if self.is_log or self.is_analytic or self.res_type == VPTResultsSource.Wavefunctions:
            freq, ints = self.spectrum_blocks()[0]['anharmonic'].T
        elif self.res_type == VPTResultsSource.Checkpoint:
            freq, ints = self.data['spectrum']
            freq = freq * UnitsData.convert('Hartrees', 'Wavenumbers')
        else:
            freq = self.data.frequencies() * UnitsData.convert('Hartrees', 'Wavenumbers')
            ints = self.data.intensities[1:]
        return DiscreteSpectrum(freq, ints)

    def zero_order_spectrum(self):
        if self.res_type == VPTResultsSource.Checkpoint and isinstance(self.data['zero_order_spectrum'], dict):
            return DiscreteSpectrum(*self.spectrum_blocks()[0]['harmonic'].T)
        if self.is_log or self.is_analytic or self.res_type == VPTResultsSource.Wavefunctions:
            freq, ints = self.spectrum_blocks()[0]['harmonic'].T
        elif self.res_type == VPTResultsSource.Checkpoint:
            freq, ints = self.data['zero_order_spectrum']
            freq = freq * UnitsData.convert('Hartrees', 'Wavenumbers')
        else:
            freq = self.data.deperturbed_frequencies(order=0) * UnitsData.convert('Hartrees', 'Wavenumbers')
            ints = self.data.deperturbed_intensities_to_order(order=0)[1:]
        return DiscreteSpectrum(freq, ints)

    def deperturbed_spectrum(self):
        if self.is_log:
            freq, ints = self.data.deperturbed_spectra[0]['anharmonic'].T
            return DiscreteSpectrum(freq, ints)
        if self.is_analytic:
            return self.data.deperturbed_spectra[0][0]
        freqs = self.deperturbed_energies()[1:] - self.deperturbed_energies()[0]
        moments = self.deperturbed_transition_moments()[:, 0, 1:]
        return DiscreteSpectrum(freqs * UnitsData.convert('Hartrees', 'Wavenumbers'),
            freqs * np.sum(moments ** 2, axis=0) * UnitsData.convert('OscillatorStrength', 'KilometersPerMole'))

    def degenerate_states(self):
        if self.is_log:
            ndim = self.target_states().shape[1]
            return [np.array([self.data.parse_state_label(s, ndim) for s in b['states']]) for b in self.data.resonance_blocks] or None
        if self.res_type == VPTResultsSource.Checkpoint:
            return self.data.get('degenerate_data', {}).get('states')
        states = self.data.degenerate_states if self.is_analytic else self.data.corrs.degenerate_states
        return [s for s in states if len(s) > 1] if states is not None else None

    def deperturbed_hamiltonians(self):
        if self.is_log:
            blocks = self.data.resonance_blocks
            if not blocks:
                return None
            ground = np.flatnonzero(np.sum(self.target_states(), axis=1) == 0)
            if len(ground) != 1:
                return self._unavailable('absolute resonance Hamiltonians without a ground state')
            zpe = self.deperturbed_energies()[ground[0]]
            return [[b['hamiltonian'] * UnitsData.convert('Wavenumbers', 'Hartrees') +
                     np.eye(len(b['hamiltonian'])) * zpe] for b in blocks]
        if self.res_type == VPTResultsSource.Checkpoint:
            return self.data.get('degenerate_data', {}).get('hamiltonians')
        if self.is_analytic:
            return [[ham] for ham in self.data.degenerate_hamiltonians] if self.data.degenerate_states is not None else None
        return self.data.corrs.degenerate_hamiltonians

    def degenerate_energies(self):
        if self.is_log:
            return self.energies() if self.data.resonance_blocks else None
        if self.res_type == VPTResultsSource.Checkpoint:
            return self.data.get('degenerate_data', {}).get('energies')
        return self.data.energies if self.is_analytic and self.data.degenerate_states is not None else (
            None if self.is_analytic else self.data.corrs.degenerate_energies)

    def degenerate_rotations(self):
        if self.is_log:
            return self._unavailable('signed group rotations; inspect state_transformations for logged initial/final-space matrices')
        if self.res_type == VPTResultsSource.Checkpoint:
            return self.data.get('degenerate_data', {}).get('rotations')
        return self.data.degenerate_coefficients if self.is_analytic else self.data.corrs.degenerate_transf

    def state_transformations(self):
        if self.is_log:
            return self.data.state_transformations
        if self.is_analytic:
            if self.data.degenerate_states is None or len(self.data.degenerate_states) == 0:
                return []
            return [dict(block_index=i, side=side, states=states, matrix=matrix)
                    for i, (pair, transforms) in enumerate(zip(self.data.state_lists, self.data.degenerate_transformation_pairs))
                    for side, states, matrix in zip(('initial', 'final'), pair, transforms)]
        return self._unavailable('separate initial/final-space transformations')

    def energy_contributions(self):
        if self.is_log:
            return self.data.energy_contributions
        if self.res_type == VPTResultsSource.Wavefunctions:
            return self.data.corrs.all_energy_corrs
        return self._unavailable('individual energy contributions')

    def operator_data(self):
        if self.is_log:
            return self.data.operator_data
        if self.is_analytic and self.data.operator_corrections is not None:
            return dict(keys=self.data.operator_keys, state_lists=self.data.state_lists,
                        corrections=self.data.operator_corrections, values=self.data.operator_values,
                        deperturbed_values=self.data.deperturbed_operator_values)
        if self.res_type == VPTResultsSource.Wavefunctions:
            parser = self.log_parser
            if parser is not None:
                return parser.operator_data
        return self._unavailable('additional operator results')

    def molecule(self):
        if self.res_type == VPTResultsSource.Wavefunctions:
            return self.data.mol
        ham = self._hamiltonian()
        if ham is not None:
            return ham.molecule
        return self._unavailable('molecular geometry and metadata')

    def normal_modes(self):
        if self.res_type == VPTResultsSource.Wavefunctions:
            return self.data.modes
        ham = self._hamiltonian()
        if ham is not None:
            return ham.modes
        return self._unavailable('normal-mode vectors')

    def hamiltonian_expansion(self):
        if isinstance(self.runner, AnalyticVPTRunner):
            return self.runner.eval.expansions
        return self._unavailable('analytic evaluator Hamiltonian expansion')

    def run_options(self):
        parser = self.log_parser
        return parser.run_options if parser is not None else self._unavailable('logged run options')

    def log_file(self):
        if self.is_log:
            return self.data.log_file
        if self.res_type == VPTResultsSource.Checkpoint:
            path = os.path.splitext(self.data.checkpoint_file)[0] + self.log_file_extension
            return path if os.path.isfile(path) else None
        logger = getattr(self.data, 'logger', None)
        return getattr(logger, 'log_file', None)

    @property
    def log_parser(self):
        if self.is_log:
            return self.data
        lf = self.log_file()
        if lf is None:
            return None
        return (AnalyticVPTLogParser if self.is_analytic else VPTAnalyzerLogParser)(lf)

def loaded_prop(fn):
    """
    **LLM Docstring**

    Decorator for `VPTAnalyzer` convenience properties that mirror a `VPTResultsLoader` method of the same name: copies that method's docstring onto the decorated function and wraps it as a `property`.

    :param fn: the function to wrap (typically calling the matching `VPTResultsLoader` method on `self.loader`)
    :type fn: callable
    :return: the wrapped property
    :rtype: property
    """
    name = fn.__name__
    fn.__doc__ = getattr(VPTResultsLoader, name).__doc__
    return property(fn)
class VPTAnalyzer(ReadoutInterface):
    """
    Provides analysis tools and native Readout sections for VPT results.

    ``to_readout()`` uses the standard McUtils section, unit and export interface.
    ``include=['spectrum.lines']`` selects nested spectrum sections; spectrum
    options such as ``spectrum={'initial_state': [0, 0, 0]}`` select transitions.
    """

    def __init__(self, res, **opts):
        self.loader = res if isinstance(res, VPTResultsLoader) else VPTResultsLoader(res, **opts)

    @classmethod
    def run_VPT(cls, *args, logger=None, **kwargs):
        """
        Runs a VPT calculation through `VPTRunner.run_simple` and
        stores the output wave functions to use

        :param args:
        :type args:
        :param kwargs:
        :type kwargs:
        :return:
        :rtype:
        """

        if logger is None:
            logger = Logger(io.StringIO())

        wfns = VPTRunner.run_simple(
            *args,
            logger=logger,
            **kwargs
        )
        return cls(wfns)

    @loaded_prop
    def potential_terms(self):
        """

        :return:
        :rtype:
        """
        return self.loader.potential_terms()
    @loaded_prop
    def kinetic_terms(self):
        """

        :return:
        :rtype:
        """
        return self.loader.kinetic_terms()
    @loaded_prop
    def dipole_terms(self):
        """

        :return:
        :rtype:
        """
        return self.loader.dipole_terms()

    @loaded_prop
    def basis(self):
        """

        :return:
        :rtype:
        """
        return self.loader.basis()
    @loaded_prop
    def target_states(self):
        """

        :return:
        :rtype:
        """
        return self.loader.target_states()

    @loaded_prop
    def spectrum(self):
        """

        :return:
        :rtype:
        """
        return self.loader.spectrum()
    @loaded_prop
    def energy_corrections(self):
        """

        :return:
        :rtype:
        """
        return self.loader.energy_corrections()
    @loaded_prop
    def energies(self):
        return self.loader.energies()
    @property
    def frequencies(self):
        states = self.target_states
        ground = np.flatnonzero(np.sum(states, axis=1) == 0)
        if len(ground) != 1:
            raise ValueError('ground-state frequencies require a unique ground state')
        return np.delete(self.energies - self.energies[ground[0]], ground[0])

    @loaded_prop
    def zero_order_spectrum(self):
        """

        :return:
        :rtype:
        """
        return self.loader.zero_order_spectrum()
    @property
    def deperturbed_spectrum(self):
        return self.loader.deperturbed_spectrum()
    @property
    def deperturbed_frequencies(self):
        states = self.target_states
        ground = np.flatnonzero(np.sum(states, axis=1) == 0)
        if len(ground) != 1:
            raise ValueError('ground-state frequencies require a unique ground state')
        return np.delete(self.deperturbed_energies - self.deperturbed_energies[ground[0]], ground[0])
    @loaded_prop
    def wavefunction_corrections(self):
        return self.loader.wavefunction_corrections()
    @loaded_prop
    def transition_moment_corrections(self):
        """

        :return:
        :rtype:
        """
        return self.loader.transition_moment_corrections()
    @loaded_prop
    def transition_moments(self):
        """

        :return:
        :rtype:
        """
        return self.loader.transition_moments()
    @loaded_prop
    def deperturbed_transition_moment_corrections(self):
        """

        :return:
        :rtype:
        """
        return self.loader.deperturbed_transition_moment_corrections()
    @loaded_prop
    def deperturbed_transition_moments(self):
        """

        :return:
        :rtype:
        """
        return self.loader.deperturbed_transition_moments()
    @loaded_prop
    def deperturbed_hamiltonians(self):
        """

        :return:
        :rtype:
        """
        return self.loader.deperturbed_hamiltonians()
    @property
    def zero_order_energies(self):
        """

        :return:
        :rtype:
        """
        return self.loader.zero_order_energies()
    @property
    def deperturbed_energies(self):
        """

        :return:
        :rtype:
        """
        return self.loader.deperturbed_energies()
    @loaded_prop
    def degenerate_states(self):
        """

        :return:
        :rtype:
        """
        return self.loader.degenerate_states()
    @loaded_prop
    def degenerate_energies(self):
        """

        :return:
        :rtype:
        """
        return self.loader.degenerate_energies()

    def shift_and_transform_hamiltonian(self, hams, shifts):
        """

        :param hams:
        :type hams:
        :param shifts:
        :type shifts:
        :return:
        :rtype:
        """

        shifts = np.asanyarray(shifts)
        if shifts.ndim == 1:
            shifts = np.diag(shifts)

        ham = sum(hams) + shifts
        deg_engs, deg_transf = np.linalg.eigh(ham)

        # ov_thresh = .5
        # for i in range(len(deg_transf)):
        #     max_ov = np.max(deg_transf[:, i] ** 2)
        #     if max_ov < ov_thresh:  # there must be a single mode that has more than 50% of the initial state character?
        #         logger.log_print(
        #             "    state {i} is more than 50% mixed",
        #             i=i
        #         )
        #     #     raise PerturbationTheoryException("mode {} is has no contribution of greater than {}".format(
        #     #         i, ov_thresh
        #     #     ))

        # print(
        #     *str(
        #         np.round(ham * UnitsData.convert("Hartrees", "Wavenumbers")).astype(int)
        #     ).splitlines(),
        #     sep="\n"
        # )

        # we pick the terms with the max contribution from each input state
        # and zero out the contributions so that two states can't map
        # to the same input state
        sort_transf = np.abs(deg_transf.copy())
        sorting = [-1] * len(deg_transf)
        for i in range(len(deg_transf)):
            o = np.argmax(sort_transf[i, :])
            sorting[i] = o
            sort_transf[:, o] = 0.  # np.zeros(len(sort_transf))
        # print(deg_transf)

        deg_engs = deg_engs[sorting,]
        deg_transf = deg_transf[:, sorting]

        return deg_engs, deg_transf

    def get_shifted_transformed_transition_moments(self, deg_states, target_states, hams, shifts, tmoms, handling_mode='transpose'):
        """

        :param deg_states:
        :type deg_states:
        :param target_states:
        :type target_states:
        :param hams:
        :type hams:
        :param shifts:
        :type shifts:
        :param tmoms:
        :type tmoms:
        :param handling_mode:
        :type handling_mode:
        :return:
        :rtype:
        """

        deg_e, deg_t = self.shift_and_transform_hamiltonian(hams, shifts)
        inds, _ = nput.find(target_states, deg_states)
        subtms = [tm[0][inds] for tm in tmoms]

        tf = deg_t
        if handling_mode == 'transpose':
            tf = deg_t.T

        return deg_e, deg_t, [np.dot(tf, tm) for tm in subtms]
        # full_tm =

    def get_shifted_transformed_spectrum(self, zpe, deg_states, target_states, hams, shifts, tmoms, handling_mode='transpose'):
        """

        :param zpe:
        :type zpe:
        :param deg_states:
        :type deg_states:
        :param target_states:
        :type target_states:
        :param hams:
        :type hams:
        :param shifts:
        :type shifts:
        :param tmoms:
        :type tmoms:
        :param handling_mode:
        :type handling_mode:
        :return:
        :rtype:
        """


        eng, deg_transf, deg_tmom = self.get_shifted_transformed_transition_moments(
            deg_states, target_states, hams, shifts, tmoms,
            handling_mode=handling_mode
            )
        osc = np.linalg.norm(deg_tmom, axis=0) ** 2
        units = UnitsData.convert("OscillatorStrength", "KilometersPerMole")
        freqs = (eng - zpe)
        ints = units * freqs * osc#[1:]

        return DiscreteSpectrum(freqs * UnitsData.convert("Hartrees", "Wavenumbers"), ints), deg_transf

    def shifted_transformed_spectrum(self, deg_states, hams, shifts, return_transformation=False, handling_mode='transpose'):
        """

        :param deg_states:
        :type deg_states:
        :param hams:
        :type hams:
        :param shifts:
        :type shifts:
        :param return_transformation:
        :type return_transformation:
        :param handling_mode:
        :type handling_mode:
        :return:
        :rtype:
        """

        spec, tf = self.get_shifted_transformed_spectrum(
            self.energies[0], deg_states, self.target_states, hams, shifts, self.deperturbed_transition_moments,
            handling_mode=handling_mode
            )
        if not return_transformation:
            return spec
        else:
            return spec, tf

    def transition_data(self, states, keys=('frequency', 'transition_moment', 'intensity'),
                        data='deperturbed', *, initial_state=None, block=None):
        """Return labeled transition data for any logged or live initial-state block.

        Frequencies are in wavenumbers and intensities in km/mol. Missing transitions
        raise IndexError; no ground-state row or final-state order is inferred.
        """
        if data not in {'deperturbed', 'anharmonic', 'harmonic'}:
            raise ValueError('unknown transition data {}'.format(data))
        if set(keys) - {'frequency', 'transition_moment', 'intensity'}:
            raise ValueError('unknown transition data keys')
        states = np.asarray(states)
        single = states.ndim == 1
        states = np.atleast_2d(states)
        spectra = self.spectrum_blocks
        if block is None:
            if initial_state is None:
                block = 0
            else:
                matches = np.flatnonzero(np.all(self.initial_states == initial_state, axis=1))
                if len(matches) != 1:
                    raise ValueError('initial state matches {} blocks; specify block'.format(len(matches)))
                block = matches[0]
        elif initial_state is not None and not np.array_equal(self.initial_states[block], initial_state):
            raise ValueError('block does not match initial_state')
        spec = spectra[block]
        values = spec.get(data)
        if values is None and data == 'deperturbed' and self.loader.is_log:
            values = self.log_parser.deperturbed_spectra[block]['anharmonic']
        if values is None:
            raise NotImplementedError('{} transition data is unavailable'.format(data))
        ndim = self.target_states.shape[1]
        decode = lambda s: VPTAnalyzerLogParser.parse_state_label(s, ndim) if isinstance(s, str) else tuple(s)
        lookup = {decode(s): i for i, s in enumerate(spec['states'])}
        for s in states:
            if tuple(s) not in lookup:
                raise IndexError('state {} is absent from the selected spectrum'.format(tuple(s)))
        target = {tuple(s): i for i, s in enumerate(self.target_states)}
        moments = None
        if 'transition_moment' in keys:
            if data == 'harmonic':
                raise NotImplementedError('use harmonic correction columns for harmonic transition moments')
            blocks = self.loader.transition_moment_blocks(data == 'deperturbed')
            init = tuple(self.initial_states[block])
            candidates = [b for b in blocks if decode(b['initial_state']) == init
                          and all(tuple(s) in {decode(t) for t in b['states']} for s in states)]
            if len(candidates) != 1:
                raise ValueError('transition moments do not identify one block for the selected transitions')
            moment = candidates[0]
            moments = {decode(s): v for s, v in zip(moment['states'], moment['transition_moment'])}
        result = []
        for s in states:
            state = tuple(s)
            if state not in lookup:
                raise IndexError('state {} is absent from the selected spectrum'.format(state))
            row = values[lookup[state]]
            item = dict(index=target[state])
            if 'frequency' in keys:
                item['frequency'] = row[0]
            if 'intensity' in keys:
                item['intensity'] = row[1]
            if moments is not None:
                item['transition_moment'] = moments[state]
            result.append(item)
        return result[0] if single else result

    @staticmethod
    def _aggregate_tmoms(tmom_corrs, inds, terms):
        """
        **LLM Docstring**

        Sum a selected subset of perturbative transition-moment-correction terms (identified by `(i, j, k)`-order-triple membership in `terms`) across all orders and all three Cartesian axes, for a given set of state indices.

        :param tmom_corrs: the per-axis, per-order transition-moment correction data
        :type tmom_corrs: list
        :param inds: the state indices to extract contributions for
        :type inds: np.ndarray
        :param terms: the set of `(i, j, k)` order-triples (mechanical/electrical/mixed-derivative order combination) to include in the sum
        :type terms: set[tuple] | list[tuple]
        :return: the summed `(len(inds), 3)` transition-moment contributions
        :rtype: np.ndarray
        """

        corrs = []
        order = len(tmom_corrs[0])
        for a in range(3):
            cur = 0
            for o in range(order):
                n = 0
                for i, j, k in ip.product(range(o + 1), range(o + 1), range(o + 1)):
                    if i + j + k == o:
                        if (i, k, j) in terms:
                            cur += tmom_corrs[o][a][n][0][inds]

                        n += 1
            corrs.append(cur)

        res = np.array(corrs).T
        return res

    def transition_moment_term_sums(self, states, terms=None, rotation=None, data='deperturbed', *, initial_state=None):
        if self.loader.is_analytic:
            raise NotImplementedError('analytic order sums do not resolve bra/ket/operator terms; use the runner term diagnostics')
        if getattr(getattr(getattr(self.loader, 'data', None), 'corrs', None), 'wigner_context', None) is not None:
            raise NotImplementedError('wigner_2n1 transition moments are not a sum of <i|M(k)|j> terms (they use the 2n+1 rule); '
                                      'rerun without wigner_2n1 for a bra/ket/operator breakdown')
        if terms is None:
            terms = dict(harmonic=[(0, 0, 0)], electrical=[(0, 1, 0), (0, 2, 0)],
                mechanical=[(1, 0, 0), (0, 0, 1), (1, 0, 1), (2, 0, 0), (0, 0, 2)],
                mixed=[(1, 1, 0), (0, 1, 1)])
        states = np.asarray(states)
        single = states.ndim == 1
        states = np.atleast_2d(states)
        corrections = self.deperturbed_transition_moment_corrections if data == 'deperturbed' else self.transition_moment_corrections
        if self.loader.is_log:
            ndim = self.target_states.shape[1]
            decode = lambda s: self.log_parser.parse_state_label(s, ndim)
            selected = [b for b in corrections if initial_state is None or decode(b['initial_state']) == tuple(initial_state)]
            if not selected or (initial_state is not None and len(selected) != 1):
                raise ValueError('initial state does not identify one correction block')
            axes = selected[0]['corrections']
            labels = {decode(s): i for i, s in enumerate(axes[0]['states'])}
            try:
                indices = [labels[tuple(s)] for s in states]
            except KeyError as exc:
                raise IndexError('state is absent from the correction table') from exc
            results = {}
            for key, term_keys in terms.items():
                components = []
                for axis in axes:
                    values = np.concatenate(axis['corrections'], axis=1)
                    columns = [i for i, term in enumerate(axis['terms']) if term in term_keys]
                    components.append(np.sum(values[indices][:, columns], axis=1))
                results[key] = np.array(components).T
        else:
            if initial_state is not None:
                raise NotImplementedError('term selection by initial state currently requires a text log')
            indices, _ = nput.find(self.target_states, states)
            results = {key: self._aggregate_tmoms(corrections, indices, term_keys) for key, term_keys in terms.items()}
        if rotation is not None:
            results = {key: value @ np.asarray(rotation).T for key, value in results.items()}
        result = [{key: value[i] for key, value in results.items()} for i in range(len(states))]
        return result[0] if single else result

    def transition_moment_term_sums_first_order(self, states, rotation=None, data='deperturbed'):
        """

        :param states:
        :type states:
        :param rotation:
        :type rotation:
        :param data:
        :type data:
        :return:
        :rtype:
        """
        return self.transition_moment_term_sums(
            states,
            terms = {
                    'harmonic': [(0, 0, 0)],
                    'electrical': [(0, 1, 0)],
                    'mechanical': [(1, 0, 0), (0, 0, 1)]
                },
            rotation=rotation,
            data=data
        )

    def intensity_breakdown(self, states, terms=None, data='deperturbed'):
        """

        :param states:
        :type states:
        :param terms:
        :type terms:
        :param data:
        :type data:
        :return:
        :rtype:
        """

        woop = self.transition_moment_term_sums(states, terms=terms, data=data)
        single = isinstance(woop, dict)
        if single:
            woop = [woop]

        breakdowns = [{k:np.linalg.norm(v)**2 for k,v in w.items()} for w in woop]

        if single:
            breakdowns = breakdowns[0]

        return breakdowns

    def degenerate_coupling_element(self, state1, state2):
        """

        :param state1:
        :type state1:
        :param state2:
        :type state2:
        :return:
        :rtype:
        """

        for g,h in zip(self.degenerate_states, self.deperturbed_hamiltonians):
            try:
                pos = nput.find(g, np.array([state1]))[0]
            except IndexError:
                continue
            else:
                pos2 = nput.find(g, np.array([state2]))[0]
                return sum(h)[pos[0], pos2[0]] * UnitsData.convert("Hartrees", "Wavenumbers")
        else:
            raise IndexError("not in any degenerate group")


    def format_deperturbed_hamiltonian(self, which):
        """

        :param which:
        :type which:
        :return:
        :rtype:
        """
        with np.printoptions(linewidth=1e9):
            return str(sum(self.deperturbed_hamiltonians[which]) * UnitsData.convert("Hartrees", "Wavenumbers"))

    @property
    def log_parser(self):
        """
        **LLM Docstring**

        The underlying `VPTAnalyzerLogParser` for this analyzer's loaded results, via `self.loader.log_parser`.

        :return: the log parser, or `None` if unavailable
        :rtype: VPTAnalyzerLogParser | None
        """
        return self.loader.log_parser

    def print_output_tables(self, print_energy_corrections=False, print_energies=False,
                            print_transition_moments=False, print_intensities=True, **kwargs):
        """Print selected scientific tables, including nested logs and analytic outputs."""
        if self.loader.res_type == VPTResultsSource.Wavefunctions:
            original = self.loader.data.logger
            try:
                self.loader.data.logger = Logger.lookup(False)
                return VPTRunner.print_output_tables(self.loader.data,
                    print_energy_corrections=print_energy_corrections, print_energies=print_energies,
                    print_transition_moments=print_transition_moments, print_intensities=print_intensities,
                    **kwargs)
            finally:
                self.loader.data.logger = original
        file = kwargs.pop('file', None)
        if kwargs:
            raise TypeError('unsupported table options: {}'.format(', '.join(kwargs)))
        if self.loader.is_log:
            if print_energy_corrections:
                print(self.log_parser.table_text('Calculating frequency corrections') if self.loader.is_analytic
                      else self.log_parser.table_text('Energy Corrections'), file=file)
            if print_energies:
                print(self.log_parser.table_text('Calculating frequency corrections') if self.loader.is_analytic
                      else self.log_parser.table_text('Degenerate Energies', 'States Energies'), file=file)
            if print_transition_moments:
                if self.loader.is_analytic:
                    print(self.log_parser.table_text('Transition Moments:'), file=file)
                else:
                    for axis in 'XYZ':
                        print(self.log_parser.table_text(axis + ' Dipole Contributions'), file=file)
            if print_intensities:
                print(self.log_parser._spectrum_text() if self.loader.is_analytic
                      else self.log_parser.table_text('IR Data'), file=file)
            return
        from McUtils.Formatters import TableFormatter
        from ..BasisReps import StateMaker
        if print_energy_corrections or print_energies:
            values = self.energy_corrections if print_energy_corrections else self.energies[:, None]
            table = TableFormatter([StateMaker.parse_state] + ['.8f'] * values.shape[1],
                                   headers=['State'] + ['E({}) / Hartrees'.format(i) for i in range(values.shape[1])])
            print(table.format([[s, *v] for s, v in zip(self.target_states, values)]), file=file)
        if print_transition_moments:
            for block in self.transition_moment_blocks:
                print('Initial State: {}'.format(block['initial_state']), file=file)
                print(TableFormatter([StateMaker.parse_state] + ['.8f'] * 3, headers=['State', 'x', 'y', 'z']).format(
                    [[s, *v] for s, v in zip(block['states'], block['transition_moment'])]), file=file)
        if print_intensities:
            for block in self.spectrum_blocks:
                print('Initial State: {}'.format(block['initial_state']), file=file)
                print(TableFormatter([StateMaker.parse_state, '.5f', '.5f'],
                    headers=['State', 'Frequency / Wavenumbers', 'Intensity / km mol-1']).format(
                    [[s, *v] for s, v in zip(block['states'], block['anharmonic'])]), file=file)

    @property
    def spectrum_blocks(self):
        """Every spectrum with its initial state, final states, and harmonic data."""
        return self.loader.spectrum_blocks()

    @property
    def spectra(self):
        return [DiscreteSpectrum(*b['anharmonic'].T) for b in self.spectrum_blocks]

    @property
    def transition_moment_blocks(self):
        return self.loader.transition_moment_blocks()

    @property
    def initial_states(self):
        ndim = self.target_states.shape[1]
        return np.array([VPTAnalyzerLogParser.parse_state_label(b['initial_state'], ndim)
                         if isinstance(b['initial_state'], str) else b['initial_state']
                         for b in self.spectrum_blocks], dtype=int)

    def get_spectrum(self, initial_state=None, *, block=None, data='anharmonic'):
        """Select a spectrum explicitly; repeated initial states require a block index."""
        if data not in {'harmonic', 'anharmonic', 'deperturbed'}:
            raise ValueError('unknown spectrum data {}'.format(data))
        blocks = self.spectrum_blocks
        if block is None:
            if initial_state is None:
                block = 0
            else:
                indices = np.flatnonzero(np.all(self.initial_states == initial_state, axis=1))
                if len(indices) != 1:
                    raise ValueError('initial state matches {} spectrum blocks; specify block'.format(len(indices)))
                block = indices[0]
        elif initial_state is not None and not np.array_equal(self.initial_states[block], initial_state):
            raise ValueError('block does not match initial_state')
        selected = blocks[block]
        if data == 'deperturbed' and data not in selected and self.loader.is_log:
            selected = self.log_parser.deperturbed_spectra[block]
            data = 'anharmonic'
        return DiscreteSpectrum(*selected[data].T)

    @property
    def degenerate_rotations(self):
        return self.loader.degenerate_rotations()

    @property
    def state_transformations(self):
        return self.loader.state_transformations()

    @property
    def energy_contributions(self):
        return self.loader.energy_contributions()

    @property
    def operator_data(self):
        return self.loader.operator_data()

    @property
    def run_options(self):
        return self.loader.run_options()

    @property
    def molecule(self):
        return self.loader.molecule()

    @property
    def normal_modes(self):
        return self.loader.normal_modes()

    @property
    def hamiltonian_expansion(self):
        return self.loader.hamiltonian_expansion()

    @property
    def resonance_blocks(self):
        parser = self.log_parser
        if parser is None:
            raise NotImplementedError('resonance reports require a log')
        return parser.resonance_blocks

    @property
    def log_blocks(self):
        """Retain all source blocks, including scientific diagnostics without adapters."""
        parser = self.log_parser
        if parser is None:
            raise NotImplementedError('no source log is available')
        return parser.log_blocks

    def collect_data(self, fields=None):
        """Collect available scientific data, explicitly reporting omitted quantities.

        Errors in present data propagate: this does not hide corrupt or truncated
        scientific tables. The source log's full block structure is retained by
        ``log_parser.log_blocks`` for tables without a numerical adapter.
        """
        if fields is None:
            fields = ('target_states', 'energies', 'zero_order_energies', 'deperturbed_energies',
                      'energy_corrections', 'energy_contributions', 'spectrum_blocks',
                      'transition_moment_blocks', 'transition_moment_corrections',
                      'deperturbed_transition_moment_corrections', 'wavefunction_corrections',
                      'degenerate_states', 'deperturbed_hamiltonians', 'degenerate_rotations',
                      'operator_data', 'potential_terms', 'kinetic_terms', 'dipole_terms', 'run_options',
                      'molecule', 'normal_modes', 'hamiltonian_expansion', 'resonance_blocks',
                      'state_transformations', 'log_blocks')
        result = dict(source=self.loader.res_type.value,
                      units=dict(energies='Hartrees', energy_corrections='Hartrees',
                                 frequencies='Hartrees', spectrum_frequencies='Wavenumbers',
                                 transition_data_frequencies='Wavenumbers', intensities='KilometersPerMole',
                                 transition_moments='atomic units'), unavailable={})
        for field in fields:
            try:
                result[field] = getattr(self, field)
            except NotImplementedError as exc:
                result['unavailable'][field] = str(exc)
        return result


    readout_id = 'vpt_analyzer'

    def get_readout_title(self):
        return 'Analytic VPT' if self.loader.is_analytic else 'VPT'

    def get_readout_subtitle(self):
        source = self.loader.log_file()
        return os.path.basename(os.fspath(source)) if isinstance(source, (str, os.PathLike)) else self.loader.res_type.value

    def get_readout_meta(self):
        return dict(result_source=self.loader.res_type.value)

    def _readout_value(self, name):
        try:
            return getattr(self, name)
        except NotImplementedError as exc:
            raise ReadoutSectionUnavailable(str(exc)) from exc

    def _readout_states(self, states):
        from ..BasisReps import StateMaker
        ndim = self.target_states.shape[1]
        if hasattr(states, 'excitations'):
            states = states.excitations
        return [StateMaker.parse_state(self.log_parser.parse_state_label(s, ndim))
                if isinstance(s, str) else StateMaker.parse_state(s) for s in states]

    def _readout_blocks(self, blocks, initial_state=None, block=None):
        selected = list(enumerate(blocks)) if block is None else [(block, blocks[block])]
        if initial_state is not None:
            ndim = self.target_states.shape[1]
            def decode(state):
                return VPTAnalyzerLogParser.parse_state_label(state, ndim) if isinstance(state, str) else tuple(state)
            wanted = decode(initial_state)
            selected = [(i, b) for i, b in selected if decode(b['initial_state']) == wanted]
            if not selected:
                raise ValueError('initial state is absent from the selected blocks')
        return selected

    @readout_section('overview', title='Overview')
    def readout_overview(self, ctx):
        """Result source, active modes and number of corrected states."""
        states = self._readout_value('target_states')
        fields = [ctx.field('source', self.loader.res_type.value, label='Source'),
                  ctx.field('modes', states.shape[1], quantity='int', label='Active modes'),
                  ctx.field('states', len(states), quantity='int', label='Corrected states')]
        try:
            blocks = self._readout_value('spectrum_blocks')
        except ReadoutSectionUnavailable:
            pass
        else:
            fields.append(ctx.field('spectra', len(blocks), quantity='int', label='Initial-state spectra'))
        return ReadoutFields(FieldSet(fields, name='overview'))

    @readout_section('energies', title='Energies')
    def readout_energies(self, ctx):
        """Absolute state energies and ground-state transition frequencies."""
        states = self._readout_value('target_states')
        energies = self._readout_value('energies')
        columns = [Column('state', self._readout_states(states), label='State'),
                   ctx.column('harmonic', self.zero_order_energies, quantity='energy', unit='Hartrees', label='Harmonic'),
                   ctx.column('deperturbed', self.deperturbed_energies, quantity='energy', unit='Hartrees', label='Deperturbed'),
                   ctx.column('energy', energies, quantity='energy', unit='Hartrees', label='Energy')]
        ground = np.flatnonzero(np.sum(states, axis=1) == 0)
        if len(ground) == 1:
            columns.append(ctx.column('frequency', energies - energies[ground[0]], quantity='frequency',
                                      unit='Hartrees', label='Frequency'))
        return ReadoutTable(TabularData(columns, name='table'))

    @readout_section('energy_corrections', title='Energy corrections')
    def readout_energy_corrections(self, ctx):
        """State-major corrections, with one column per retained perturbative order."""
        corrections = self._readout_value('energy_corrections')
        columns = [Column('state', self._readout_states(self.target_states), label='State')]
        columns.extend(ctx.column('order_{}'.format(order), corrections[:, order], quantity='energy',
                                  unit='Hartrees', label='Order {}'.format(order))
                       for order in range(corrections.shape[1]))
        return ReadoutTable(TabularData(columns, name='table'))

    @readout_section('spectrum', title='Spectrum')
    def readout_spectrum(self, ctx, initial_state=None, block=None, data='anharmonic', include=None, exclude=None, **opts):
        """Native DiscreteSpectrum readouts for every initial state, or a selected block.

        Nested options and dotted includes are delegated to the spectrum interface.
        Final-state labels are attached to its native line table by line index.
        """
        from ..Spectra import DiscreteSpectrumReadoutInterface
        blocks = self._readout_value('spectrum_blocks')
        sections = []
        for i, info in self._readout_blocks(blocks, initial_state, block):
            try:
                spectrum = self.get_spectrum(block=i, data=data)
            except NotImplementedError as exc:
                raise ReadoutSectionUnavailable(str(exc)) from exc
            sub = DiscreteSpectrumReadoutInterface(spectrum)
            children = sub.get_readout_sections(include=include, exclude=exclude,
                ctx=ctx.child('block_{}'.format(i), parent=self), **opts)
            labels = self._readout_states(info['states'])
            for child in children:
                if child.id == 'lines':
                    for node in child.children:
                        if isinstance(node, ReadoutTable):
                            index = np.asarray(node.data['line'].values, dtype=int) - 1
                            columns = list(node.data.columns)
                            columns.insert(1, Column('state', [labels[j] for j in index], label='State'))
                            node.data = TabularData(columns, name=node.data.name, title=node.data.title)
            sections.append(ReadoutSection(*children, id='block_{}'.format(i),
                title='Initial state: {}'.format(self._readout_states([info['initial_state']])[0]),
                meta=dict(block=i, initial_state=info['initial_state'], data=data)))
        return sections

    @readout_section('transition_moments', title='Transition moments')
    def readout_transition_moments(self, ctx, initial_state=None, block=None, deperturbed=False):
        """XYZ matrix elements with explicit initial and final state labels."""
        try:
            blocks = self.loader.transition_moment_blocks(deperturbed)
        except NotImplementedError as exc:
            raise ReadoutSectionUnavailable(str(exc)) from exc
        sections = []
        for i, info in self._readout_blocks(blocks, initial_state, block):
            columns = [Column('state', self._readout_states(info['states']), label='State')]
            columns.extend(ctx.column(axis, info['transition_moment'][:, a], quantity='dipole_moment',
                                      unit='AtomicUnitOfElectricDipoleMoment', label=axis)
                           for a, axis in enumerate('xyz'))
            sections.append(ReadoutSection(ReadoutTable(TabularData(columns, name='table')),
                id='block_{}'.format(i), title='Initial state: {}'.format(self._readout_states([info['initial_state']])[0]),
                meta=dict(block=i, initial_state=info['initial_state'], deperturbed=deperturbed)))
        return sections

    @readout_section('energy_contributions', title='Energy contributions', default=False)
    def readout_energy_contributions(self, ctx):
        """Individual Hamiltonian/wavefunction contributions, preserving missing values."""
        contributions = self._readout_value('energy_contributions')
        if isinstance(contributions, dict):
            states = self._readout_states(contributions['states'])
            terms = contributions['terms']
            values = contributions['values']
        else:
            states = self._readout_states(self.target_states)
            orders = [order for order in range(1, max(map(len, contributions)))
                      if any(order < len(row) and row[order] is not None for row in contributions)]
            terms = [(order - w, w) for order in orders for w in range(order)]
            values = np.full((len(states), len(terms)), np.nan)
            for i, row in enumerate(contributions):
                start = 0
                for order in orders:
                    if order < len(row) and row[order] is not None:
                        values[i, start:start + order] = np.asarray(row[order]).reshape(-1)
                    start += order
        columns = [Column('state', states, label='State')]
        columns.extend(ctx.column('term_{}'.format(j), values[:, j], quantity='energy', unit='Hartrees',
                                  label='<0|dH({})|{}>'.format(h, w)) for j, (h, w) in enumerate(terms))
        return ReadoutTable(TabularData(columns, name='table'))

    @readout_section('resonances', title='Resonances')
    def readout_resonances(self, ctx, groups=None, plots=False):
        """State-labeled Hamiltonians and logged percentages or native signed rotations.

        ``groups`` selects zero-based group indices. Matrix values and their energy
        reference are retained in data exports; plotting is optional.
        """
        reports = []
        if self.loader.is_log:
            for group in self.resonance_blocks:
                weights = group['contributions']
                sorting = group['sorting']
                if weights is not None and sorting is not None:
                    weights = weights[:, sorting]
                reports.append(dict(states=group['states'], hamiltonian=group['hamiltonian'],
                    unit=group['units'], reference=group['energy_reference'],
                    contributions=weights, rotations=None))
        else:
            states = self._readout_value('degenerate_states')
            if states is not None and len(states):
                hams = self.deperturbed_hamiltonians
                rotations = self.degenerate_rotations
                if hasattr(rotations, 'asarray'):
                    rotations = rotations.asarray()
                for i, group in enumerate(states):
                    rotation = None
                    if rotations is not None:
                        if isinstance(rotations, np.ndarray) and rotations.ndim == 2:
                            group_states = group.excitations if hasattr(group, 'excitations') else group
                            indices, _ = nput.find(self.target_states, np.asarray(group_states))
                            rotation = rotations[np.ix_(indices, indices)]
                        else:
                            rotation = rotations[i]
                    reports.append(dict(states=group, hamiltonian=np.sum(hams[i], axis=0), unit='Hartrees',
                        reference='absolute', contributions=None,
                        rotations=rotation))
        if not reports:
            raise ReadoutSectionUnavailable('no resonance groups in these results')
        indices = list(range(len(reports))) if groups is None else [int(groups)] if nput.is_int(groups) else list(groups)
        sections = []
        for i in indices:
            group = reports[i]
            labels = self._readout_states(group['states'])
            ham, unit = ctx.convert(group['hamiltonian'], 'energy', group['unit'])
            nodes = [ReadoutFields(FieldSet([ctx.field('energy_reference', group['reference'], label='Energy reference')])),
                     ReadoutTable(TabularData([Column('index', np.arange(len(labels)), label='Index', quantity='index'),
                                               Column('state', labels, label='State')], name='states')),
                     ReadoutArray(ArrayData('hamiltonian', ham, axes=('basis_row', 'basis_column'),
                                            label='Hamiltonian', unit=unit, source_unit=group['unit'],
                                            quantity='energy'), display=True)]
            if group['contributions'] is not None:
                nodes.append(ReadoutArray(ArrayData('contributions', group['contributions'],
                    axes=('basis_state', 'mixed_state'), label='Contributions', unit='%'), display=True))
            if group['rotations'] is not None:
                nodes.append(ReadoutArray(ArrayData('rotations', group['rotations'],
                    axes=('basis_state', 'mixed_state'), label='Signed rotations'), display=True))
            if plots:
                from McUtils.Readouts import matrix_chart
                nodes.append(matrix_chart(ham, unit=unit, title='Hamiltonian', id='hamiltonian_plot'))
                if group['contributions'] is not None:
                    nodes.append(matrix_chart(group['contributions'], unit='%', symmetric=False,
                                              title='Contributions', id='contributions_plot'))
            sections.append(ReadoutSection(*nodes, id='group_{}'.format(i), title='Group {}'.format(i + 1)))
        return sections

    @readout_section('operators', title='Operators', default=False)
    def readout_operators(self, ctx):
        """Additional operator values in the units retained by the runner."""
        data = self._readout_value('operator_data')
        if isinstance(data, dict):
            blocks = [dict(initial_state=initial, states=finals, keys=data['keys'],
                           values=np.array([values[k][j] for values in data['values']]).T)
                      for k, (initials, finals) in enumerate(data['state_lists']) for j, initial in enumerate(initials)]
        else:
            blocks = data
        nodes = []
        for i, info in enumerate(blocks):
            columns = [Column('state', self._readout_states(info['states']), label='State')]
            columns.extend(Column('operator_{}'.format(j), info['values'][:, j], label=str(key))
                           for j, key in enumerate(info['keys']))
            if 'harmonic' in info:
                columns.extend(Column('harmonic_{}'.format(j), info['harmonic'][:, j], label='Harmonic ' + str(key))
                               for j, key in enumerate(info['keys']))
            nodes.append(ReadoutSection(ReadoutTable(TabularData(columns, name='table')),
                title='Initial state: {}'.format(self._readout_states([info['initial_state']])[0]), id='block_{}'.format(i)))
        return nodes

    @readout_section('state_transformations', title='State transformations', default=False)
    def readout_state_transformations(self, ctx):
        """Signed initial/final-space transformations, without inventing absent axes."""
        transformations = self._readout_value('state_transformations')
        if not transformations:
            raise ReadoutSectionUnavailable('no signed state-space transformations in these results')
        sections = []
        for i, info in enumerate(transformations):
            states = info.get('states')
            labels = self._readout_states(states if states is not None else info['resonant_states'])
            columns = [Column('state', labels, label='State' if states is not None else 'Resonant state')]
            if states is None:
                columns.extend([Column('group', [p[0] for p in info['resonance_indices']], label='Group index'),
                                Column('index', [p[1] for p in info['resonance_indices']], label='Group state index')])
            nodes = [ReadoutTable(TabularData(columns, name='states')),
                     ReadoutArray(ArrayData('matrix', info['matrix'], axes=('state', 'mixed_state'),
                                            label='Transformation'), display=True)]
            sections.append(ReadoutSection(*nodes, title=info['side'].capitalize(), id='transformation_{}'.format(i),
                meta=dict(full_state_axis_available=states is not None)))
        return sections

    @readout_section('source', title='Source')
    def readout_source(self, ctx):
        """Result kind and source file when retained by the calculation."""
        source = self.loader.log_file()
        if source is None and self.loader.res_type == VPTResultsSource.Checkpoint:
            source = self.loader.data.checkpoint_file
        fields = [ctx.field('type', self.loader.res_type.value, label='Results')]
        if isinstance(source, (str, os.PathLike)):
            fields.append(ctx.field('file', os.path.abspath(source), quantity='path', label='File'))
        return ReadoutFields(FieldSet(fields, name='source'))

    @readout_section('log', title='Log', default=False)
    def readout_log(self, ctx, include=None, exclude=None, **opts):
        """Delegate the original log to its existing McUtils readout."""
        parser = self.log_parser
        if parser is None:
            raise ReadoutSectionUnavailable('no source log is available')
        return parser.to_readout(include=include, exclude=exclude, units=ctx.units, strict=ctx.strict, **opts).children


class AnalyticVPTAnalyzer(VPTAnalyzer):
    """Analyze AnalyticVPTRunner corrections, ``(runner, results)``, or text logs.

    Native corrections remain accessible through ``corrections``. Shared analyzer
    energies/corrections have state-major Hartree axes. Spectrum and moment blocks
    preserve ragged final-state spaces and every initial state. Supplying the runner
    also makes its Hamiltonian/dipole expansion available without reconstructing it.
    """

    def __init__(self, res, **opts):
        super().__init__(res, **opts)
        if not self.loader.is_analytic:
            raise ValueError('AnalyticVPTAnalyzer requires analytic runner results or logs')

    @classmethod
    def run_VPT(cls, *args, logger=None, **kwargs):
        if logger is None:
            logger = Logger(io.StringIO())
        kwargs['return_runner'] = True
        return cls(AnalyticVPTRunner.run_simple(*args, logger=logger, **kwargs))

    @property
    def corrections(self):
        if self.loader.is_log:
            raise NotImplementedError('text logs do not retain the native correction object')
        return self.loader.data

    @property
    def runner(self):
        return self.loader.runner

    def transition_moment_term_sums(self, *args, **kwargs):
        raise NotImplementedError('analytic aggregate corrections do not resolve bra/ket/operator terms; use the runner term diagnostics')
