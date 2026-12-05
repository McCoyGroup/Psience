
import numpy as np, itertools, collections, dataclasses
import scipy.sparse as sp

from McUtils.Numputils import SparseArray
import McUtils.Numputils as nput
from McUtils.Data import UnitsData
from McUtils.Scaffolding import Logger, NullLogger, Checkpointer

from ..Spectra import DiscreteSpectrum
from ..BasisReps import (
    BasisStateSpace, BasisMultiStateSpace, SelectionRuleStateSpace, HarmonicOscillatorProductBasis,
    StateMaker, BasisStateSpaceView
)
from .Common import PerturbationTheoryException, _safe_dot
# imports from merged modules
from collections.abc import Mapping
import numbers
from McUtils.Formatters import TableFormatter

__all__ = [
    "PerturbationTheoryCorrections",
    "AnalyticPerturbationTheoryCorrections",
    "BasicAPTCorrections",
    "PerturbationTermOrder",
    "AnalyticTermContributions",
    "WignerPropertySeries"
]


def _dense_block(x):
    if isinstance(x, (int, float, np.integer, np.floating)):
        return x
    if hasattr(x, 'asarray'):
        x = x.asarray()
    elif hasattr(x, 'toarray'):
        x = x.toarray()
    return np.asarray(x)


def _wigner_bilinear(left, operator, right):
    """<left|operator|right> blocks for correction rows (g_l, N) and (g_r, N)."""
    if isinstance(operator, (int, float, np.integer, np.floating)):
        return 0 if operator == 0 else operator * _dense_block(_safe_dot(left, right.T))
    if isinstance(operator, nput.EvaluatedSparseMatrix):
        return _dense_block(operator.bilinear(left, right.T))
    return _dense_block(_safe_dot(_safe_dot(left, operator), right.T))


def wigner_rayleigh_ritz_series(wavefunctions, operator_expansion, order):
    """
    Loewdin-orthonormalized, order-collected Rayleigh-Ritz series of an operator
    in the span of truncated corrections Y[0..n] (rows = states, cols = basis).

    Returns [O_eff^(0), ..., O_eff^(order)] with
    O_eff = S^(-1/2) M S^(-1/2), M^(q) = sum_{j+c+i=q} Y[j] O[c] Y[i]^T,
    S^(q) = sum_{j+i=q} Y[j] Y[i]^T, j, i <= n. Requires S^(0) = 1.
    """
    n = len(wavefunctions) - 1
    size = wavefunctions[0].shape[0]
    zero = np.zeros((size, size))
    M = [zero.copy() for _ in range(order + 1)]
    S = [zero.copy() for _ in range(order + 1)]
    for j in range(n + 1):
        for i in range(n + 1):
            if i + j <= order:
                S[i + j] += _wigner_bilinear(wavefunctions[j], 1, wavefunctions[i])
            for c, op in enumerate(operator_expansion):
                if i + j + c > order:
                    break
                if isinstance(op, (int, float, np.integer, np.floating)) and op == 0:
                    continue
                M[i + j + c] += _wigner_bilinear(wavefunctions[j], op, wavefunctions[i])
    if not np.allclose(S[0], np.eye(size)):
        raise ValueError('zero-order corrections must be orthonormal')
    root = [np.eye(size)] + [None] * order
    inverse = [np.eye(size)] + [None] * order
    for k in range(1, order + 1):
        # S^(1/2) and its inverse, order by order
        root[k] = .5 * (S[k] - sum((root[i] @ root[k - i] for i in range(1, k)), zero))
        inverse[k] = -sum((root[i] @ inverse[k - i] for i in range(1, k + 1)), zero)
    series = []
    for k in range(order + 1):
        block = sum((inverse[p] @ M[q] @ inverse[k - p - q]
                     for p in range(k + 1) for q in range(k + 1 - p)), zero)
        series.append((block + block.T) / 2)
    return series



class WignerPropertySeries:
    """
    Order-collected 2n+1 (Lagrangian) rule for transition moments in the classic
    (matrix) formalism.

    With trial blocks Psi^ = S^(-1/2) sum_{k<=n} C[k] (Loewdin-orthonormal rows,
    exact through order n), Rayleigh-Ritz blocks H~ = Psi^ H Psi^T and residuals
    r = Psi^ H - H~ Psi^ (zero through order n), the transition block between a
    lower group I and an upper group F is

        M = Psi^_I mu Psi^_F^T - X_I mu Psi^_F^T - <r_F | Z>

    where X_I = S_I^-1 r_I is the lower block's wavefunction error (through
    order `order`) and Z = S_F^-1 (Psi^_I mu) the upper block's multipliers
    (through order `order - n - 1`). S solves Q[x H - H~ x] = Q src with x
    orthogonal to the trial rows. Every coefficient M^(q), q <= 2n+1, is exact;
    within a resonance block it is exact up to the block's (gauge) rotation,
    which the Rayleigh-Ritz blocks carry consistently.

    Arrays are stacks of equally sized groups: trial blocks (G, g, N), sources
    (G, B, g, N) with a batch axis B, and `inds` (G, g) basis positions of each
    group's zero-order states.
    """

    def __init__(self, hamiltonians, order, wavefunction_order):
        self.hamiltonians = [
            None if (h is None or (isinstance(h, (int, float, np.integer, np.floating)) and h == 0)) else h
            for h in hamiltonians
        ]
        self.order = int(order)
        self.wavefunction_order = int(wavefunction_order)
        h0 = self.hamiltonians[0]
        self.e0 = np.asarray(h0.diagonal()).reshape(-1)

    def _H(self, a):
        return self.hamiltonians[a] if a < len(self.hamiltonians) else None

    @staticmethod
    def _apply(op, rows):
        """rows (..., N) times the symmetric operator `op` (N, N)."""
        shape = rows.shape
        flat = rows.reshape(-1, shape[-1])
        return np.asarray((op @ flat.T).T).reshape(shape)

    def trial(self, corrections):
        """Loewdin-orthonormal trial series [Psi^(0..order)] from C[0..n], each (G, g, N)."""
        m, n = self.order, len(corrections) - 1
        C = corrections
        G, g = C[0].shape[:2]
        eye = np.broadcast_to(np.eye(g), (G, g, g))
        S = [sum(np.einsum('Gin,Gjn->Gij', C[j], C[q - j]) for j in range(max(0, q - n), min(q, n) + 1))
             for q in range(m + 1)]
        if not np.allclose(S[0], eye):
            raise ValueError('zero-order corrections must be orthonormal')
        root = [eye] + [None] * m
        inverse = [eye] + [None] * m
        for k in range(1, m + 1):
            root[k] = .5 * (S[k] - sum((root[i] @ root[k - i] for i in range(1, k)), np.zeros_like(eye)))
            inverse[k] = -sum(root[i] @ inverse[k - i] for i in range(1, k + 1))
        W = [.5 * (w + np.swapaxes(w, -1, -2)) for w in inverse]
        return [sum(W[p] @ C[q - p] for p in range(max(0, q - n), q + 1)) for q in range(m + 1)]

    def hamiltonian_products(self, trial):
        """PH[a][b] = Psi^(a) H[b] for a + b <= order."""
        m = self.order
        products = []
        for a in range(m + 1):
            row = []
            for b in range(m + 1 - a):
                h = self._H(b)
                row.append(None if h is None else self._apply(h, trial[a]))
            products.append(row)
        return products

    def effective_hamiltonian(self, trial, products):
        """H~^(q) = sum_{a+b+c=q} Psi^(a) H[b] Psi^(c)^T, each (G, g, g)."""
        m = self.order
        out = []
        for q in range(m + 1):
            acc = np.zeros(trial[0].shape[:2] + (trial[0].shape[1],))
            for a in range(q + 1):
                for b in range(q - a + 1):
                    if products[a][b] is not None:
                        acc = acc + np.einsum('GiN,GjN->Gij', products[a][b], trial[q - a - b])
            out.append(.5 * (acc + np.swapaxes(acc, -1, -2)))
        return out

    def residual(self, trial, products, effective):
        """r^(q) = sum_{a+b=q} Psi^(a) H[b] - sum_s H~^(s) Psi^(q-s), each (G, g, N)."""
        m = self.order
        out = []
        for q in range(m + 1):
            acc = np.zeros_like(trial[0])
            for a in range(q + 1):
                if products[a][q - a] is not None:
                    acc = acc + products[a][q - a]
            for s in range(q + 1):
                acc = acc - effective[s] @ trial[q - s]
            out.append(acc)
        return out

    def solve(self, sources, trial, effective, inds, order):
        """
        x with Q[x H - H~ x] = Q src and x orthogonal to the trial rows, order by order.
        `sources`: list of (G, B, g, N) (missing orders are zero); returns orders 0..`order`.
        """
        inds = np.asarray(inds)
        G, g = inds.shape
        e0 = self.e0
        den = e0[None, None, :] - e0[inds][:, :, None]
        np.put_along_axis(den, np.broadcast_to(inds[:, None, :], (G, g, g)), 1., axis=-1)
        R = 1 / den
        np.put_along_axis(R, np.broadcast_to(inds[:, None, :], (G, g, g)), 0., axis=-1)
        zero = np.zeros_like(sources[0])
        src = [sources[k] if k < len(sources) else zero for k in range(order + 1)]
        x = []
        for k in range(order + 1):
            # project the source onto the trial complement
            rhs = src[k].copy()
            for i in range(k + 1):
                for j in range(k - i + 1):
                    overlap = np.einsum('GBcN,GaN->GBca', src[i], trial[j])
                    rhs -= np.einsum('GBca,GaN->GBcN', overlap, trial[k - i - j])
            for p in range(1, k + 1):
                h = self._H(p)
                if h is not None:
                    rhs -= self._apply(h, x[k - p])
                rhs += np.einsum('Gcd,GBdN->GBcN', effective[p], x[k - p])
            xk = rhs * R[:, None]
            fix = np.zeros(xk.shape[:3] + (g,))
            for j in range(1, k + 1):
                fix -= np.einsum('GBcN,GaN->GBca', x[k - j], trial[j])
            np.put_along_axis(xk, np.broadcast_to(inds[:, None, None, :], xk.shape[:3] + (g,)), fix, axis=-1)
            x.append(xk)
        return x

    def block(self, corrections, inds):
        """Everything one stack of groups contributes: trial, effective blocks, residuals."""
        trial = self.trial(corrections)
        products = self.hamiltonian_products(trial)
        effective = self.effective_hamiltonian(trial, products)
        residual = self.residual(trial, products, effective)
        return dict(trial=trial, effective=effective, residual=residual, inds=np.asarray(inds))

    def lower_error(self, lower):
        """X_I through `order` for a lower stack (the lower states' wavefunction error)."""
        res = lower['residual']
        x = self.solve([r[:, None] for r in res], lower['trial'], lower['effective'], lower['inds'], self.order)
        return [xk[:, 0] for xk in x]

    def moments(self, lower, lower_error, upper, operator_series):
        """
        Transition-block series between one lower group (stack of size 1) and a stack
        of upper groups, for each axis of `operator_series` ([axis][order] -> (N, N)).
        Returns three lists over q of arrays (axes, G, g_I, g_F): the trial term and
        the lower- and upper-side corrections (to be subtracted).
        """
        m, n = self.order, self.wavefunction_order
        K = max(m - n - 1, 0)
        PI, XI = lower['trial'], lower_error
        PF, rF = upper['trial'], upper['residual']
        G, gF, N = PF[0].shape
        gI = PI[0].shape[1]
        nax = len(operator_series)

        def mu_rows(rows, c, ax):
            op = operator_series[ax][c] if c < len(operator_series[ax]) else None
            if op is None or (isinstance(op, (int, float, np.integer, np.floating)) and op == 0):
                return None
            return self._apply(op, rows[0])  # (gI, N)

        # A[ax][s] = sum_{a+c=s} Psi^_I(a) mu_c ; B[ax][s] likewise with X_I
        A = [[None] * (m + 1) for _ in range(nax)]
        B = [[None] * (m + 1) for _ in range(nax)]
        for ax in range(nax):
            for s_ in range(m + 1):
                acc_a = np.zeros((gI, N))
                acc_b = np.zeros((gI, N))
                for c in range(s_ + 1):
                    t = mu_rows(PI[s_ - c], c, ax)
                    if t is not None:
                        acc_a += t
                    t = mu_rows(XI[s_ - c], c, ax)
                    if t is not None:
                        acc_b += t
                A[ax][s_], B[ax][s_] = acc_a, acc_b
        plain, low, up = [], [], []
        for q in range(m + 1):
            p_q = np.zeros((nax, G, gI, gF))
            l_q = np.zeros((nax, G, gI, gF))
            for ax in range(nax):
                for b in range(q + 1):
                    p_q[ax] += np.einsum('lN,GfN->Glf', A[ax][q - b], PF[b])
                    l_q[ax] += np.einsum('lN,GfN->Glf', B[ax][q - b], PF[b])
            plain.append(p_q)
            low.append(l_q)
        # multipliers: batch (axis, lower row l, upper row f), source Psi^_I mu on row f
        nb = nax * gI * gF
        sources = []
        for k in range(K + 1):
            src = np.zeros((G, nb, gF, N))
            for ax in range(nax):
                for l in range(gI):
                    for f in range(gF):
                        src[:, (ax * gI + l) * gF + f, f] = A[ax][k][l]
            sources.append(src)
        Z = self.solve(sources, PF, upper['effective'], upper['inds'], K)
        for q in range(m + 1):
            acc = np.zeros((G, nb))
            for a in range(q + 1):
                b = q - a
                if b <= K:
                    acc += np.einsum('GcN,GBcN->GB', rF[a], Z[b])
            up.append(acc.reshape(G, nax, gI, gF).transpose(1, 0, 2, 3))
        return plain, low, up

class PerturbationTheoryCorrections:
    """
    Represents a set of corrections from perturbation theory.
    Can be used to correct other operators in the basis of the original calculation.

    """
    state_formatting = 'quanta'

    @staticmethod
    def correction_storage_policy(mode, memory_limit, block_size, default_limit, shape):
        if mode not in {'auto', 'dense', 'sparse', 'compact'}:
            raise ValueError("correction_storage must be 'auto', 'dense', 'sparse', or 'compact'")
        if not isinstance(block_size, (int, np.integer)) or block_size < 1:
            raise ValueError('correction_block_size must be a positive integer')
        limit = default_limit if memory_limit is None else memory_limit
        if limit is not None and (not np.isfinite(limit) or limit < 0):
            raise ValueError('correction_memory_limit must be nonnegative bytes or None')
        if mode == 'auto':
            mode = 'sparse' if limit is not None and np.prod(shape, dtype=object)*8 > limit else 'dense'
        return mode, limit, int(block_size)


    class _SparseCorrectionArray:
        """Logical (state, order, basis) array, retaining only nonzero coefficients.

        Whole-state/block replacement avoids repeated copies of a growing global
        CSR. With cutoff=None, exact zeros are omitted until final conversion,
        preserving legacy raw-row overlap updates. A supplied cutoff applies the
        same final test to completed local solves, after all their arithmetic.
        No files are written. The dense state/block recurrence is unchanged.
        """
        def __init__(self, nstates, order, nbasis, block_size, *, cutoff=None):
            self.shape = (nstates, order + 1, nbasis)
            self.block_size = block_size
            # This is the existing conversion cutoff, supplied only when local
            # recurrences/normalization are complete and no raw-row overlap update
            # follows. None retains exact nonzeros for the legacy update path.
            self.cutoff = cutoff
            empty = (np.empty(0), np.empty(0, dtype=np.intp))
            self.rows = [[empty] * (order + 1) for _ in range(nstates)]
            self.retained_bytes = self.peak_retained_bytes = 0

        def __len__(self):return self.shape[0]

        def __setitem__(self, selected, corrections):
            if isinstance(selected, slice):selected = np.arange(len(self))[selected]
            selected = np.atleast_1d(selected)
            if selected.dtype.kind == 'b':selected = np.flatnonzero(selected)
            data = np.asarray(corrections, dtype=float)
            if data.ndim == 2:data = data[None]
            if data.shape != (len(selected),) + self.shape[1:]:
                raise ValueError('Incorrect completed correction row shape')
            for row, levels in zip(selected, data):
                old = self.rows[row]
                self.retained_bytes -= sum(v.nbytes + i.nbytes for v, i in old)
                replacement = []
                for vector in levels:
                    values, positions = [], []
                    for start in range(0, self.shape[2], self.block_size):
                        block = vector[start:start + self.block_size]
                        keep = np.flatnonzero(block != 0 if self.cutoff is None or self.cutoff < 0
                                                 else np.abs(block) > self.cutoff)
                        if len(keep):values.append(block[keep]);positions.append(keep + start)
                    replacement.append((np.concatenate(values) if values else np.empty(0),
                        np.concatenate(positions) if positions else np.empty(0, dtype=np.intp)))
                self.rows[row] = replacement
                self.retained_bytes += sum(v.nbytes + i.nbytes for v, i in replacement)
                self.peak_retained_bytes = max(self.peak_retained_bytes, self.retained_bytes)

        def set_rows(self, selected, corrections):
            """Pack completed block rows without gathering a second dense block.

            Negative result indices are omitted. Each packed row owns its buffers,
            so callers can release the returned dense block after this call.
            """
            selected = np.asarray(selected)
            if isinstance(corrections, tuple):
                # Mixed per-order CSR/dense blocks from the opt-in recurrence.
                expected = (len(selected), self.shape[2])
                if selected.ndim != 1 or len(corrections) != self.shape[1] or any(
                        level.shape != expected for level in corrections):
                    raise ValueError('Incorrect completed correction block shape')
                for position in np.flatnonzero(selected >= 0):
                    index = selected[position]
                    for order, level in enumerate(corrections):
                        row = level.getrow(position) if sp.issparse(level) else level[position]
                        self._set_order_row(index, order, row)
                return
            data = np.asarray(corrections)
            if selected.ndim != 1 or data.shape != (len(selected),) + self.shape[1:]:
                raise ValueError('Incorrect completed correction block shape')
            present = selected >= 0
            if np.all(present):
                self[selected] = data
            else:
                for index in np.flatnonzero(present):
                    self[selected[index]] = data[index]

        def _set_order_row(self, index, order, row):
            if sp.issparse(row):
                row = row.tocsr(copy=True)
                row.sum_duplicates(); row.sort_indices()
                keep = row.data != 0 if self.cutoff is None or self.cutoff < 0 else np.abs(row.data) > self.cutoff
                values, positions = row.data[keep], row.indices[keep].astype(np.intp)
            else:
                row = np.asarray(row)
                positions = np.flatnonzero(row != 0 if self.cutoff is None or self.cutoff < 0 else np.abs(row) > self.cutoff)
                values = row[positions]
            old_values, old_positions = self.rows[index][order]
            self.rows[index][order] = values, positions
            self.retained_bytes += values.nbytes+positions.nbytes-old_values.nbytes-old_positions.nbytes
            self.peak_retained_bytes = max(self.peak_retained_bytes, self.retained_bytes)

        def dot(self, left, lo, right, ro):
            def vector(n, order):
                values, columns = self.rows[n][order]
                return sp.csr_matrix((values, columns, np.array([0, len(values)])),
                                     shape=(1, self.shape[2]), copy=False)
            # Matches the existing real np.dot convention, without conjugation.
            return vector(left, lo).multiply(vector(right, ro)).sum()

        def set_element(self, row, order, column, value):
            if column < 0:column += self.shape[2]
            if column < 0 or column >= self.shape[2]:raise IndexError(column)
            values, columns = self.rows[row][order]
            position = np.searchsorted(columns, column)
            if position < len(columns) and columns[position] == column:
                values[position] = value
            elif value != 0:
                values = np.insert(values, position, value)
                columns = np.insert(columns, position, column)
                self.rows[row][order] = values, columns
                self.retained_bytes += values.dtype.itemsize + columns.dtype.itemsize
                self.peak_retained_bytes = max(self.peak_retained_bytes, self.retained_bytes)

        def to_coupling_matrices(self, states, total_space, cutoff, logger=None, entry_filter=None, state_formatting="quanta"):
            if cutoff is None:
                from .Common import Settings
                cutoff = Settings.non_zero_cutoff
            nstates, norders, nbasis = self.shape
            matrices, spaces = [], [[None] * norders for _ in range(nstates)]
            for order in range(norders):
                counts = np.empty(nstates, dtype=np.int64)
                for row in range(nstates):
                    values, columns = self.rows[row][order]
                    kept = [np.flatnonzero(np.abs(values[start:start + self.block_size]) > cutoff) + start
                            for start in range(0, len(values), self.block_size)]
                    kept = np.concatenate(kept) if kept else np.empty(0, dtype=np.intp)
                    columns, values = columns[kept], values[kept]
                    if not len(values) and logger is not None:
                        logger.log_print('No corrections for state {s} at order {o}',
                                         s=states.excitations[row], o=order,
                                         preformatter=None if state_formatting == "vector" else logger.preformat_keys({"s": lambda s: StateMaker.format_state(s, state_formatting)}))
                    if entry_filter is not None:columns, values = entry_filter(row, order, columns, values)
                    self.rows[row][order] = values, columns
                    counts[row] = len(values)
                indptr = np.empty(nstates + 1, dtype=np.int64)
                indptr[0] = 0;np.cumsum(counts, out=indptr[1:])
                nnz = int(indptr[-1])
                index_dtype = np.int32 if max(nstates, nbasis, nnz) < np.iinfo(np.int32).max else np.int64
                data, indices = np.empty(nnz), np.empty(nnz, dtype=index_dtype)
                for row in range(nstates):
                    values, columns = self.rows[row][order]
                    start, stop = int(indptr[row]), int(indptr[row + 1])
                    data[start:stop], indices[start:stop] = values, columns
                    if hasattr(total_space,'store'):
                        # Borrow the final CSR index slice; retain parent ranks once.
                        spaces[row][order] = BasisStateSpaceView(total_space.basis,indices[start:stop],
                            index_parent=total_space,assume_unique=True if entry_filter is None else None)
                    else:
                        ranks = np.asarray(total_space.indices[columns])
                        spaces[row][order] = BasisStateSpace(total_space.basis, ranks,
                            mode='indices', full_basis=total_space.full_basis)
                    self.rows[row][order] = None
                matrix = sp.csr_matrix((data, indices, indptr.astype(index_dtype, copy=False)),
                                        shape=(nstates, nbasis), copy=False)
                matrices.append(SparseArray.from_data(matrix, shape=matrix.shape, cache_block_data=False))
            coupled = []
            for row in spaces:
                objects = np.empty(norders, dtype=object)
                for order, space in enumerate(row):objects[order] = space
                coupled.append(BasisMultiStateSpace(objects))
            self.rows = None
            self.retained_bytes = 0
            return matrices, coupled


    class _CompactCorrectionArray(_SparseCorrectionArray):
        """Explicit compact mode; the existing dense and sparse collectors are untouched."""
        def __init__(self, nstates, order, nbasis, block_size, *, cutoff=None,
                     block_bytes=64*1024**2, spill_directory=None, resident_bytes=None,
                     spill_bytes=None, spill_segment_bytes=None):
            super().__init__(nstates, order, nbasis, block_size, cutoff=cutoff)
            from McUtils.Numputils import CompactSparseRow
            if not isinstance(block_bytes, (int, np.integer)) or block_bytes < 1:
                raise ValueError('correction_block_bytes must be a positive integer')
            self.block_bytes = int(block_bytes)
            self._spill_store = None
            if spill_bytes is not None:
                import tempfile
                from McUtils.Numputils import RowSpillStore
                self._spill_store = RowSpillStore(
                    tempfile.gettempdir() if spill_directory is None else spill_directory,
                    spill_bytes if resident_bytes is None else resident_bytes, spill_bytes,
                    segment_bytes=8*self.block_bytes if spill_segment_bytes is None else spill_segment_bytes,
                    copy_block_bytes=self.block_bytes)
            empty = CompactSparseRow(np.empty(0), np.empty(0, dtype=SparseArray._index_dtype(nbasis)), nbasis)
            self.rows = [[empty] * (order+1) for _ in range(nstates)]

        def __setitem__(self, selected, corrections):
            from McUtils.Numputils import CompactSparseRow
            if isinstance(selected, slice): selected = np.arange(len(self))[selected]
            selected = np.atleast_1d(selected)
            if selected.dtype.kind == 'b': selected = np.flatnonzero(selected)
            data = np.asarray(corrections, dtype=float)
            if data.ndim == 2: data = data[None]
            if data.shape != (len(selected),)+self.shape[1:]:
                raise ValueError('Incorrect completed correction row shape')
            for index, levels in zip(selected, data):
                old = self.rows[index]
                for order, vector in enumerate(levels):
                    row = CompactSparseRow.from_dense(vector, self.cutoff, self.block_size)
                    if self._spill_store is not None: row = self._spill_store.retain(row)
                    self.retained_bytes += row.nbytes-old[order].nbytes
                    old[order] = row
                    self.peak_retained_bytes = max(self.peak_retained_bytes, self.retained_bytes)

        def _set_order_row(self, index, order, row):
            from McUtils.Numputils import CompactSparseRow
            if sp.issparse(row):
                row = row.tocsr(copy=True)
                row.sum_duplicates(); row.sort_indices()
                if self.cutoff is not None and self.cutoff >= 0:
                    row.data[~(np.abs(row.data) > self.cutoff)] = 0
                new = CompactSparseRow.from_native(row, self.block_size)
            else:
                new = CompactSparseRow.from_dense(row, self.cutoff, self.block_size)
            if self._spill_store is not None:
                new = self._spill_store.retain(new)
            old = self.rows[index][order]
            self.rows[index][order] = new
            self.retained_bytes += new.nbytes-old.nbytes
            self.peak_retained_bytes = max(self.peak_retained_bytes, self.retained_bytes)

        def dot(self, left, lo, right, ro):
            a, b = self.rows[left][lo].native(), self.rows[right][ro].native()
            # Preserve SparseCorrectionArray's overlap accumulation convention.
            return sp.csr_matrix(a).multiply(sp.csr_matrix(b)).sum()

        def set_element(self, row, order, column, value):
            from McUtils.Numputils import CompactSparseRow
            if column < 0: column += self.shape[2]
            if not 0 <= column < self.shape[2]: raise IndexError(column)
            old = self.rows[row][order]
            if old.dense:
                values = old.values.copy(); values[column] = value
                new = CompactSparseRow.from_dense(values, None, self.block_size)
            else:
                columns, values = old.columns, old.values
                at = int(np.searchsorted(columns, column))
                if at < len(columns) and columns[at] == column:
                    values = values.copy(); values[at] = value
                elif value != 0:
                    columns = np.insert(columns, at, column); values = np.insert(values, at, value)
                new = CompactSparseRow(values, columns, self.shape[2])
            if self._spill_store is not None: new = self._spill_store.retain(new)
            self.rows[row][order] = new
            self.retained_bytes += new.nbytes-old.nbytes
            self.peak_retained_bytes = max(self.peak_retained_bytes, self.retained_bytes)

        def to_coupling_matrices(self, states, total_space, cutoff, logger=None, entry_filter=None, state_formatting="quanta"):
            from McUtils.Numputils import CompactSparseRow, RowSparseArray
            if cutoff is None:
                from .Common import Settings
                cutoff = Settings.non_zero_cutoff
            nstates, norders, nbasis = self.shape
            matrices, spaces = [], [[] for _ in range(nstates)]
            for order in range(norders):
                rows = []
                for index in range(nstates):
                    row = self.rows[index][order]
                    if entry_filter is not None or self.cutoff != cutoff:
                        # A one-row workspace; no global CSR or coordinate array.
                        values = np.zeros(nbasis)
                        for data, columns in row.entries(self.block_size):
                            keep = np.abs(data) > cutoff
                            columns, data = columns[keep], data[keep]
                            if entry_filter is not None:
                                columns, data = entry_filter(index, order, columns, data)
                            values[columns] = data
                        row = CompactSparseRow.from_dense(values, None, self.block_size)
                        if self._spill_store is not None: row = self._spill_store.retain(row)
                    if not row.nnz and logger is not None:
                        logger.log_print('No corrections for state {s} at order {o}', s=states.excitations[index], o=order,
                            preformatter=None if state_formatting == "vector" else logger.preformat_keys({"s": lambda s: StateMaker.format_state(s, state_formatting)}))
                    rows.append(row)
                    spaces[index].append(BasisStateSpaceView(total_space.basis, row.columns,
                        index_parent=total_space, assume_unique=True))
                    self.rows[index][order] = None
                matrices.append(RowSparseArray(rows, nbasis, block_bytes=self.block_bytes, block_size=self.block_size, storage=self._spill_store))
            coupled = []
            for row in spaces:
                objects = np.empty(norders, dtype=object)
                for order, space in enumerate(row): objects[order] = space
                coupled.append(BasisMultiStateSpace(objects))
            self.rows = None
            self._spill_store = None
            self.retained_bytes = 0
            return matrices, coupled



    @classmethod
    def create_correction_array(cls, mode, nstates, order, nbasis, block_size,
                                *, cutoff=None, block_bytes=64*1024**2,
                                spill_directory=None, resident_bytes=None,
                                spill_bytes=None, spill_segment_bytes=None):
        """Allocate mutable correction data without exposing storage implementations.

        The policy is resolved by correction_storage_policy before allocation.
        Dense storage uses the original NumPy array; compact storage reuses the
        generic row representations and backing store from McUtils.Sparse.
        """
        if mode == 'dense':
            return np.zeros((nstates, order+1, nbasis))
        if mode == 'compact':
            return cls._CompactCorrectionArray(nstates, order, nbasis, block_size,
                cutoff=cutoff, block_bytes=block_bytes, spill_directory=spill_directory,
                resident_bytes=resident_bytes, spill_bytes=spill_bytes,
                spill_segment_bytes=spill_segment_bytes)
        if mode == 'sparse':
            return cls._SparseCorrectionArray(nstates, order, nbasis, block_size, cutoff=cutoff)
        raise ValueError('Correction allocation requires a resolved dense/sparse/compact mode')

    @staticmethod
    def _filter_coupling_entries(states, total_space, rules, row, positions, values,
                                 initial_quanta):
        """Apply the existing quanta prefilters to either dense or packed rows."""
        if len(positions) and rules:
            target_quanta = (total_space.quanta_for_positions(positions)
                if hasattr(total_space, 'quanta_for_positions') else
                np.sum(total_space.take_subspace(positions).excitations, axis=1))
            mask = None
            for rule in rules:
                for filter_space, filter_rules in rule.prefilters:
                    if len(states.take_subspace([row]).intersection(filter_space)):
                        allowed = np.unique([sum(x) for x in filter_rules])
                        current = np.isin(target_quanta-initial_quanta, allowed)
                        mask = current if mask is None else np.logical_or(mask, current)
            if mask is not None:
                positions, values = positions[mask], values[mask]
        return positions, values

    def __init__(self,
                 states,
                 coupled_states,
                 total_basis,
                 energy_corrs,
                 wfn_corrections,
                 all_energy_corrections=None,
                 degenerate_states=None,
                 degenerate_transformation=None,
                 degenerate_energies=None,
                 degenerate_hamiltonians=None,
                 nondeg_hamiltonian_precision=3,
                 logger=None,
                 state_formatting="quanta"
                 ):
        """
        :param states:
        :type states: BasisStateSpace
        :param coupled_states:
        :type coupled_states: BasisMultiStateSpace
        :param total_basis:
        :type total_basis: BasisMultiStateSpace
        :param energy_corrs:
        :type energy_corrs: np.ndarray
        :param wfn_corrections:
        :type wfn_corrections: Iterable[SparseArray]
        :param degenerate_states:
        :type degenerate_states: None | np.ndarray
        :param degenerate_transformation:
        :type degenerate_transformation: None | np.ndarray
        :param degenerate_energies:
        :type degenerate_energies: None | np.ndarray
        """
        self.states = states
        self.coupled_states = coupled_states
        self.total_basis = total_basis
        self.energy_corrs = energy_corrs
        self.all_energy_corrs = all_energy_corrections
        self.wfn_corrections = wfn_corrections
        self.degenerate_states = degenerate_states
        self.degenerate_transf = degenerate_transformation
        self.degenerate_energies = degenerate_energies
        self.degenerate_hamiltonians = degenerate_hamiltonians
        self.logger = logger
        self.state_formatting = state_formatting
        self.nondeg_hamiltonian_precision = nondeg_hamiltonian_precision

    @classmethod
    def from_dicts(cls,
                   states,
                   corrections,
                   **opts
                   ):
        """
        :param states: a dict with the states described by the corrections, the set of states coupled, and the size of the overall basis
        :type states: dict
        :param corrections: the corrections generated, including the corrections for the energies, wavefunctions, and a transformation from degenerate PT
        :type corrections: dict
        """
        state_space = states['states']
        coupled_states = states['coupled_states']
        total_basis = states['total_states']
        energy_corrs = corrections['energies']
        all_energy_corrs = corrections['energy_corrections'] if 'energy_corrections' in corrections else None
        wfn_corrections = corrections['wavefunctions']
        if 'degenerate_states' in states:
            degenerate_states = states['degenerate_states']
        else:
            degenerate_states = None

        if 'degenerate_transformation' in corrections:
            degenerate_transf = corrections['degenerate_transformation']
        else:
            degenerate_transf = None

        if 'degenerate_energies' in corrections:
            degenerate_energies = corrections['degenerate_energies']
        else:
            degenerate_energies = None

        return cls(
            state_space,
            coupled_states,
            total_basis,
            energy_corrs,
            wfn_corrections,
            all_energy_corrections=all_energy_corrs,
            degenerate_states=degenerate_states,
            degenerate_transformation=degenerate_transf,
            degenerate_energies=degenerate_energies,
            **opts
        )

    @property
    def degenerate(self):
        """

        :return:
        :rtype:
        """
        return self.degenerate_transf is not None

    @property
    def energies(self):
        """

        :return:
        :rtype:
        """
        if self.degenerate:
            return self.degenerate_energies
        else:
            return np.sum(self.energy_corrs, axis=1)

    @property
    def order(self):
        """

        :return:
        :rtype:
        """
        return len(self.energy_corrs[0])

    def take_subspace(self, space):
        """
        Takes only those elements that are in space
        :param space:
        :type space:
        :return:
        :rtype:
        """

        new_states = self.states.find(space)
        # print("? =", new_states)
        return type(self)(
            self.states.take_subspace(new_states),
            self.coupled_states.take_states(space),
            self.total_basis,
            self.energy_corrs[new_states],
            [w[new_states, :] for w in self.wfn_corrections],
            # not sure what to do with all this...
            degenerate_states=self.degenerate_states,
            degenerate_transformation=self.degenerate_transf,
            degenerate_energies=self.degenerate_energies,
            logger=self.logger,
            state_formatting=self.state_formatting
        )

    @classmethod
    def create_coupling_matrix(cls, corrs,
                               states:BasisStateSpace, flat_total_space:BasisStateSpace,
                               nstates, order,
                               filters=None,
                               non_zero_cutoff=1.0e-14,
                               logger=None,
                               state_formatting="quanta"
                               ):
        """

        :param corrs:
        :type corrs:
        :param states:
        :type states:
        :param flat_total_space:
        :type flat_total_space:
        :param nstates:
        :type nstates:
        :param order:
        :type order:
        :param filters:
        :type filters:
        :param non_zero_cutoff:
        :type non_zero_cutoff:
        :return:
        :rtype:
        """

        if isinstance(corrs, cls._SparseCorrectionArray):
            def filter_entries(row, level, positions, values):
                rules = [v for k, v in filters.items() if sum(k) == level]
                return cls._filter_coupling_entries(states, flat_total_space, rules,
                    row, positions, values, np.sum(states.excitations[row]))
            return corrs.to_coupling_matrices(
                states, flat_total_space, non_zero_cutoff, logger,
                entry_filter=None if filters is None else filter_entries, state_formatting=state_formatting)

        # now we recompute reduced state spaces for use in results processing
        # and we also convert the correction vectors to sparse representations
        tci = flat_total_space.indices
        N = len(tci)

        is_transp = len(corrs) == order and len(corrs[0]) == nstates
        is_sparse = isinstance(corrs[0], SparseArray) if is_transp else isinstance(corrs, SparseArray)
        # nstates = len(all_corrs)

        corr_mats = [None] * (order + 1)
        corr_inds = [[] for i in range(nstates)]
        for o in range(order + 1):
            if filters is not None:
                # we use this to check that we're only
                # allowing transitions that our filters support
                nquanta_rules = [
                    v for k,v in filters.items() if sum(k) == o
                ]
            else:
                nquanta_rules = None
            non_zeros = []
            if is_sparse:
                if is_transp:
                    sp_vals, sp_inds = corrs[o].block_data
                    nonzi = np.where(np.abs(sp_vals) > non_zero_cutoff)[0]
                    sp_vals = sp_vals[nonzi,]
                    sp_inds = tuple(s[nonzi] for s in sp_inds)
                    corr_mats[o] = SparseArray.from_data(
                        (
                            sp_vals,
                            sp_inds
                        ),
                        shape=(nstates, N),
                        cache_block_data=False
                    )
                    ind_keys, ind_vals = nput.group_by(sp_inds[1], sp_inds[0])[0]
                    for i,v in zip(ind_keys, ind_vals):
                        corr_inds[i].append(v)
                else:
                    raise NotImplementedError("constructing final coupling matrix from (order, nstates, N) `SparseArray` not supported")
            else:
                initial_quanta = np.sum(states.excitations, axis=1)
                for i in range(nstates):
                    if is_transp:
                        nonzi = np.where(np.abs(corrs[o, i]) > non_zero_cutoff)[0]
                        vals = corrs[o, i][nonzi,]
                    else:
                        nonzi = np.where(np.abs(corrs[i, o]) > non_zero_cutoff)[0]
                        vals = corrs[i, o][nonzi,]

                    if len(nonzi) > 0:
                        # we attempt to filter out things that can't touch based on our filter rules
                        if nquanta_rules is not None and len(nquanta_rules) > 0:
                            nonzi, vals = cls._filter_coupling_entries(
                                states, flat_total_space, nquanta_rules, i,
                                nonzi, vals, initial_quanta[i])
                    else:
                        if logger is not None:
                            logger.log_print("No corrections for state {s} at order {o}",
                                s=states.excitations[i],
                                o=o,
                                preformatter=None if state_formatting == "vector" else logger.preformat_keys({"s": lambda s: StateMaker.format_state(s, state_formatting)})
                            )

                    # and then we add the appropriate basis indices to the list of basis data
                    non_zeros.append(
                        (
                            vals,
                            np.column_stack([
                                np.full(len(nonzi), i),
                                nonzi
                            ])
                        )
                    )

                    corr_inds[i].append(tci[nonzi,])

                # now we build the full mat rep for this level of correction
                vals = np.concatenate([x[0] for x in non_zeros])
                inds = np.concatenate([x[1] for x in non_zeros], axis=0).T
                corr_mats[o] = SparseArray.from_data(
                    (
                        vals,
                        inds
                    ),
                    shape=(nstates, N),
                    cache_block_data=False
                )

        # now we build state reps from corr_inds
        for i, dat in enumerate(corr_inds): #TODO: this might break with pruning...I can't really be sure at this point
            spaces = []
            for substates in dat:
                _, upos = np.unique(substates, return_index=True)
                usubs = substates[np.sort(upos)]
                spaces.append(flat_total_space.take_states(usubs))
            corr_inds[i] = BasisMultiStateSpace(np.array(spaces, dtype=object))

        return corr_mats, corr_inds

    def prune(self, threshold=.1, in_place=False):
        """
        Returns corrections with couplings less than the given cutoff set to zero

        :param threshold:
        :type threshold:
        :return:
        :rtype:
        """
        if not in_place:
            import copy
            new = copy.copy(self)
            new.prune(threshold=threshold, in_place=False)
            # might need to work harder here...
            return new

        for o in range(1, len(self.wfn_corrections)):
            sp_vals, sp_inds = self.wfn_corrections[o].block_data
            mask = abs(sp_vals) > threshold
            sp_vals = sp_vals[mask]
            sp_inds = tuple(s[mask] for s in sp_inds)
            self.wfn_corrections[o].block_vals = sp_vals
            self.wfn_corrections[o].block_inds = sp_inds
        return self

    def _take_subham(self, rep, inds):
        """
        Builds a subsampled version of a representation Hamiltonian
        to allow equations to be efficiently solved in subspaces.

        :param rep: representation matrix from which to pull the subspace
        :type rep: SparseArray
        :param inds: indices for the subspace
        :type inds: np.ndarray
        :return:
        :rtype:
        """
        ind_pairs = np.array(list(itertools.product(inds, inds))).T
        return np.reshape(rep[ind_pairs], (len(inds), len(inds)))
    def get_transformed_Hamiltonians(self, hams, deg_group=None):
        """

        :param corrs:
        :type corrs:
        :param deg_group:
        :type deg_group:
        :return:
        :rtype:
        """
        if deg_group is not None:
            subcorrs = self.take_subspace(deg_group)
            inds = self.total_basis.find(deg_group)
            subhams = [SparseArray.from_data(self._take_subham(H, inds)) for H in hams]
            # H_nd =[
            #     x.asarray() if isinstance(x, SparseArray) else x
            #     for x in subcorrs.operator_representation(subhams, subspace=deg_group)
            # ]
            H_nd = [
                x.asarray() if isinstance(x, SparseArray) else x
                for x in subcorrs.operator_representation(subhams, subspace=deg_group, logger_symbol="H")
            ]

        elif len(self.wfn_corrections) < self.order:
            # energies beyond the wavefunction order: the 2n+1 Rayleigh-Ritz block
            H_nd = self.wigner_operator_representation(hams, self.order - 1)
        else:
            subhams = hams
            H_nd = [
                x.asarray() if isinstance(x, SparseArray) else x
                for x in self.operator_representation(subhams, logger_symbol="H", logger_conversion=UnitsData.convert("Hartrees", "Wavenumbers"))
            ]
        return H_nd

    def wigner_operator_representation(self, operator_expansion, order, rows=None):
        """
        Order-collected Rayleigh-Ritz representation of a Hermitian operator
        expansion in the span of the stored corrections, through `order`.

        With wavefunctions through n, M^(q) = sum_{j+c+i=q; i,j<=n} <Y[j]|O[c]|Y[i]>,
        S^(q) = sum_{j+i=q} <Y[j]|Y[i]>, and the result is the Loewdin series of
        S^(-1/2) M S^(-1/2). For the Hamiltonian its eigenvalues are exact through
        order 2n+1 (2n+1 rule); individual elements carry a model-space rotation
        1 + O(lambda^(n+1)) relative to the canonical block.

        :param operator_expansion: operator representations by order (0 for zero)
        :type operator_expansion: Iterable
        :param order: highest order to return
        :type order: int
        :param rows: rows of the corrections to use (default: all states)
        :type rows: Iterable[int] | None
        :return: dense (g, g) blocks for orders 0..order
        :rtype: list[np.ndarray]
        """
        wfns = []
        for w in self.wfn_corrections:
            if rows is not None:
                w = w[np.asarray(rows, dtype=int), :]
                if len(w.shape) == 1:  # a single row comes back flattened
                    w = w.reshape((1, w.shape[0]))
            wfns.append(w)
        return wigner_rayleigh_ritz_series(wfns, operator_expansion, order)
    def get_degenerate_rotation(self, deg_group, hams, label=None, zero_point_energy=None,
                                local_coupling_hamiltonian=None,
                                local_coupling_order=None):
        """

        :param deg_group:
        :type deg_group:
        :param corrs:
        :type corrs:
        :return:
        :rtype:
        """

        logger = self.logger
        # raise Exception(corrs.states.excitations, deg_group)
        with logger.block(tag="states" if label is None else label):
            logger.log_print(
                self.states.take_states(deg_group),
                message_prepper=lambda a: StateMaker.format_states(a, self.state_formatting)
            )
        subdegs = self.take_subspace(deg_group)

        # from McUtils.Scaffolding import JSONSerializer
        # import os
        # with open(os.path.expanduser("~/Desktop/wat6.json"), "w+") as woof:
        #     JSONSerializer().serialize(woof, subdegs)

        # H_nd = self.get_transformed_Hamiltonians(corrs, deg_group)
        # for h in H_nd[1:]:
        #     np.fill_diagonal(h, 0.)
        if local_coupling_order is None:
            local_coupling_order = -1
        if local_coupling_order < 0:
            local_coupling_order = len(hams) + local_coupling_order
        if local_coupling_order < len(hams) - 1:
            #TODO: calculate only the required terms at this order
            raise NotImplementedError("local mode couplings only provided at highest order")
        if local_coupling_hamiltonian is not None:
            hc = local_coupling_hamiltonian.get_representation_matrix(deg_group, deg_group,
                                                                      zero_element_warning=False,
                                                                      diagonal=False,
                                                                      # memory_constrained=self.memory_constrained
                                                                      )
        else:
            hc = None

        H_nd_corrs = subdegs.get_transformed_Hamiltonians(hams, deg_group=None)
        group_inds = self.states.find(deg_group)
        if hc is not None:
            H_nd_corrs[local_coupling_order] += hc.asarray()
        # zero_order_engs = self.energy_corrs[group_inds, 0]
        # raise Exception(
        #     (H_nd_corrs[0]-np.diag(np.full(len(group_inds), self.energy_corrs[0, 0])))*UnitsData.convert("Hartrees", "Wavenumbers"),
        #     (zero_order_engs-self.energy_corrs[0, 0])*UnitsData.convert("Hartrees", "Wavenumbers")
        # )
        # np.fill_diagonal(H_nd_corrs[0], zero_order_engs)

        # import McUtils.Plots as plt
        # plt.TensorPlot(np.array(H_nd)).show()
        H_nd = np.sum(H_nd_corrs, axis=0)
        if np.sum(H_nd) == 0:
            raise ValueError("No corrections from ", subdegs.wfn_corrections)
        #     raise Exception(deg_group.excitations,
        #                     self.states.take_states(deg_group).excitations,
        #                     # self.coupled_states.take_states(deg_group).excitations
        #                     )
        # overlaps = np.sum(subdegs.get_overlap_matrices(), axis=0)

        with logger.block(tag="non-degenerate Hamiltonian"):
            if zero_point_energy is None:
                zero_point_energy = self.energies[0]
            with np.printoptions(precision=self.nondeg_hamiltonian_precision, suppress=True):
                logger.log_print(
                    str(
                        (H_nd - np.diag(np.full(len(group_inds), zero_point_energy))) * UnitsData.convert("Hartrees", "Wavenumbers")
                    ).splitlines()
                )

        deg_engs, deg_transf = np.linalg.eigh(H_nd)

        ov_thresh = .5
        for i in range(len(deg_transf)):
            max_ov = np.max(deg_transf[:, i] ** 2)
            if max_ov < ov_thresh:  # there must be a single mode that has more than 50% of the initial state character?
                logger.log_print(
                    "    state {i} is more than 50% mixed",
                    i=i
                )
            #     raise PerturbationTheoryException("mode {} is has no contribution of greater than {}".format(
            #         i, ov_thresh
            #     ))

        # we pick the terms with the max contribution from each input state
        # and zero out the contributions so that two states can't map
        # to the same input state
        sort_transf = np.abs(deg_transf.copy())
        sorting = [-1] * len(deg_transf)
        for i in range(len(deg_transf)):
            o = np.argmax(sort_transf[i, :])
            sorting[i] = o
            sort_transf[:, o] = 0.  # np.zeros(len(sort_transf))

        with logger.block(tag='contributions'):
            logger.log_print(
                str(np.round(100 * (deg_transf ** 2)).astype(int)).splitlines()
            )

        logger.log_print('sorting: {s}', s=sorting)

        # sorting = np.argsort(sorting)

        #
        # # if len(sorting) != len(np.unique(sorting)):
        # #     raise PerturbationTheoryException("After diagonalizing can't distinguish modes...")
        deg_engs = deg_engs[sorting,]

        self.logger.log_print("degenerate energies {e}",
                              e=np.round(deg_engs * UnitsData.convert("Hartrees", "Wavenumbers")))

        deg_transf = deg_transf[:, sorting]

        return H_nd_corrs, deg_engs, deg_transf

    def get_degenerate_transformation(self, group, hams, gaussian_resonance_handling=False, label=None,
                                      zero_point_energy=None,
                                      local_coupling_hamiltonian=None,
                                      local_coupling_order=None
                                      ):
        """
        **LLM Docstring**

        Compute the degenerate-perturbation-theory rotation for a single group of resonant/degenerate states: finds the group's positions within this object's overall state space (warning about any states in the group that aren't present), and, if the group has more than one matched state (and isn't skipped due to Gaussian-style high-order resonance handling), diagonalizes the corresponding non-degenerate Hamiltonian block via `get_degenerate_rotation`.

        :param group: the group of mutually resonant/degenerate states to build the transformation for
        :type group: BasisStateSpace
        :param hams: the Hamiltonian correction matrices to build the block from
        :type hams: list[np.ndarray]
        :param gaussian_resonance_handling: whether to skip building a rotation for groups whose states have more than 2 quanta of excitation (mimicking Gaussian's resonance-handling convention)
        :type gaussian_resonance_handling: bool
        :param label: a label used for logging
        :type label: str | None
        :param zero_point_energy: the zero-point energy, used when building/logging the non-degenerate Hamiltonian block
        :type zero_point_energy: float | None
        :param local_coupling_hamiltonian: an explicit local coupling Hamiltonian to use instead of building one from `hams`
        :type local_coupling_hamiltonian: np.ndarray | None
        :param local_coupling_order: the perturbative order to build the local coupling Hamiltonian to, if not given explicitly
        :type local_coupling_order: int | None
        :return: `(deg_inds, H_nd, deg_rot, deg_engs)` -- the group's indices within this state space, the non-degenerate Hamiltonian block, the diagonalizing rotation, and the resulting (sorted) degenerate energies; `H_nd`/`deg_rot`/`deg_engs` are all `None` if the group doesn't need (or isn't eligible for) degenerate treatment
        :rtype: tuple
        """
        # this will be built from a series of block-diagonal matrices
        # so we store the relevant values and indices to compose the SparseArray

        # we apply the degenerate PT on a group-by-group basis
        # by transforming the H reps into the non-degenerate basis
        # print(">", group.excitations)
        deg_inds = self.states.find(group, missing_val=-1)
        mask = deg_inds > -1
        deg_inds = deg_inds[mask]
        if not mask.all():
            bad = group.take_subspace(np.where(np.logical_not(mask))[0])
            self.logger.log_print(
                "WARNING: got degeneracy spec including states {} that are not in space of corrected states".format(
                    StateMaker.format_states(bad, self.state_formatting, join=True)
                ))
        group = group.take_subspace(np.where(mask)[0])
        # print(">..", deg_inds, self.states.find(group, missing_val=-1))

        if len(deg_inds) == 1 or (
                gaussian_resonance_handling and np.max(np.sum(group.excitations, axis=1)) > 2):
            H_nd = deg_engs = deg_rot = None
        elif len(deg_inds) > 1:
            H_nd, deg_engs, deg_rot = self.get_degenerate_rotation(group, hams, label=label,
                                                                   zero_point_energy=zero_point_energy,
                                                                   local_coupling_hamiltonian=local_coupling_hamiltonian,
                                                                   local_coupling_order=local_coupling_order
                                                                   )
        else:
            H_nd = deg_engs = deg_rot = None
            # raise NotImplementedError("Not sure what to do when no states in degeneracy spec are in total space")

        return deg_inds, H_nd, deg_rot, deg_engs

    @staticmethod
    def default_state_filter(state, couplings, energy_cutoff=None, energies=None, basis=None, target_modes=None):
        """
        Excludes modes that differ in only one position, prioritizing states with fewer numbers of quanta
        (potentially add restrictions to high frequency modes...?)

        :param input_state:
        :type input_state:
        :param couplings:
        :type couplings:
        :return:
        :rtype:
        """

        if target_modes is None:
            target_modes = np.arange(len(state.excitations[0]))

        if energy_cutoff is not None:
            state_ind = basis.find(state)
            coupling_inds = basis.find(couplings)
            diff_mask = np.abs(energies[coupling_inds] - energies[state_ind]) > energy_cutoff
        else:
            exc_1 = state.excitations[0, target_modes]
            exc_2 = couplings.excitations[:, target_modes]
            diffs = exc_2 - exc_1[np.newaxis, :]
            diff_sums = np.sum(diffs != 0, axis=1)
            diff_mask = np.logical_or(
                np.sum(couplings.excitations, axis=1) == 0, # drop ground state
                diff_sums == 1 # find where changes are only in one position
            )
        # now drop these modes
        # print(couplings.excitations)
        if diff_mask.any():
            if diff_mask.all():
                couplings = None
            else:
                # print(">>>", state.excitations[0])
                # print(couplings.excitations)
                couplings = couplings.take_subspace(np.where(np.logical_not(diff_mask))[0])
                # print("===")
                # print(couplings.excitations)
        # print(couplings.excitations)
        return couplings

    def find_strong_couplings(self, threshold=.1, state_filter=None, correction_filter=None, block_size=None):
        """
        Finds positions in the expansion matrices where the couplings are too large.

        correction_filter(source, endpoints, order) is an additional, optional
        order-aware criterion. It returns a state space (or None), and is
        independent of the magnitude threshold and the existing state_filter.

        :param threshold:
        :type threshold:
        :return:
        :rtype:
        """

        if state_filter is None:
            state_filter = self.default_state_filter

        order = len(self.wfn_corrections)
        strong_couplings = {}
        for o in range(1, order):
            matrix = self.wfn_corrections[o]
            if block_size is None:
                sp_vals, sp_inds = matrix.block_data
                nonzi = np.where(np.abs(sp_vals) > threshold)[0]
                sp_inds = tuple(s[nonzi] for s in sp_inds)
            else:
                selected = [indices for values,indices in matrix.iter_nonzero_blocks(
                    block_size=block_size,value_filter=lambda values: np.abs(values)>threshold)]
                sp_inds = tuple(np.concatenate([indices[d] for indices in selected])
                    if selected else np.empty(0,dtype=int) for d in range(2))
                del selected
                sorting = np.lexsort((sp_inds[1],sp_inds[0]))
                sp_inds = tuple(index[sorting] for index in sp_inds)
            ind_keys, ind_vals = nput.group_by(sp_inds[1], self.states.indices[sp_inds[0]])[0]
            # print(self.states.indices[sp_inds[0]])
            # print(tci[sp_inds[1]])
            for i, v in zip(ind_keys, ind_vals):
                _, upos = np.unique(v, return_index=True)
                usubs = v[np.sort(upos)]
                source = self.states.take_states([i])
                states = state_filter(source, self.total_basis.take_subspace(usubs))
                if correction_filter is not None and states is not None and len(states):
                    states = correction_filter(source, states, o)
                if states is not None and len(states) > 0:
                    if i not in strong_couplings:
                        strong_couplings[i] = [None for _ in range(order)]
                    strong_couplings[i][o] = states

        return strong_couplings

    def format_strong_couplings_report(self, couplings=None, threshold=.1, int_fmt="{:>3.0f}", padding="{:<8}", join=True, use_excitations=True, state_formatting=None):
        """
        **LLM Docstring**

        Format a human-readable report of the states found by `find_strong_couplings` (or an explicitly supplied `couplings` dict), listing each state alongside the other states it's strongly coupled to at each perturbative order.

        :param couplings: the strong-coupling data to format; computed via `find_strong_couplings` if not given
        :type couplings: dict | None
        :param threshold: the coupling-strength threshold forwarded to `find_strong_couplings` if `couplings` isn't given
        :type threshold: float
        :param int_fmt: the format string used for each quantum-number column
        :type int_fmt: str
        :param padding: the format string used for row labels/indentation
        :type padding: str
        :param join: whether to join the report lines into a single string, or return them as a list
        :type join: bool
        :param use_excitations: whether to display occupation labels (or legacy vectors) rather than raw basis indices
        :type use_excitations: bool
        :return: the formatted report, as a single string or a list of lines
        :rtype: str | list[str]
        """
        if couplings is None:
            couplings = self.find_strong_couplings(threshold=threshold)

        state_formatting = self.state_formatting if state_formatting is None else state_formatting
        list_fmt = " ".join(int_fmt for _ in range(self.total_basis.ndim))
        format_state = list_fmt.format if state_formatting == "vector" else lambda *s: StateMaker.parse_state(s)
        coupling_statements = []
        for i,v in sorted(couplings.items(), key=lambda k:k[0]):
            if use_excitations:
                i = self.states.take_states([i]).excitations[0]
                coupling_statements.append(padding.format("state:") + format_state(*i))
                # print(v)
                for n,l in enumerate(v):
                    if l is not None and len(l) > 0:
                        coupling_statements.extend(padding.format(" order {}".format(n) if j == 0 else "")+format_state(*e) for j,e in enumerate(l.excitations))
            else:
                coupling_statements.append(list_fmt.format(i))
                coupling_statements.append(padding + str(v.indices))

        return coupling_statements if not join else "\n".join(coupling_statements)

    def collapse_strong_couplings(self, sc:dict):
        """

        :param sc:
        :type sc:
        :return:
        :rtype:
        """
        new = {}
        for k,v in sc.items():
            s = None
            for s2 in v:
                if s2 is not None:
                    if s is None:
                        s = s2
                    else:
                        s = s.concatenate(s2)
            new[k] = s
        return new

    # def apply_martin_test(self, hams):
    #     zoos =
    #     (np.abs(H1_block) ** 4) / (diffs ** 3)

    @staticmethod
    def _fmt_operator_rep(full_ops, operator_symbol, conversion, real_fmt="{:>.8e}", padding_fmt='{:>16}'):
        """
        **LLM Docstring**

        Format a set of `<a|A(c)|b>`-labeled operator sub-representations into aligned text columns, for use in logging an operator's matrix representation.

        :param full_ops: an iterable of `((a, b, c), subrep)` pairs, each giving a bra/ket/order label and the corresponding operator sub-matrix (dense, sparse, or a scalar zero placeholder)
        :type full_ops: Iterable[tuple]
        :param operator_symbol: the symbol used to label the operator (e.g. `"A"`) in each column header
        :type operator_symbol: str
        :param conversion: a unit-conversion factor to multiply each sub-representation by before formatting
        :type conversion: float | None
        :param real_fmt: the format string used for each numeric matrix element
        :type real_fmt: str
        :param padding_fmt: the format string used to pad each formatted element to a fixed width
        :type padding_fmt: str
        :return: the formatted lines, with the header/tag line first
        :rtype: list[str]
        :raises ValueError: if a sub-representation is a nonzero scalar (not a recognized representation), or if a zero scalar appears before any array-valued sub-representation has established the operator's dimension
        """
        tag_line = None
        rep_lines = None

        op_dim = None

        for (a, b, c), subrep in full_ops:
            if isinstance(subrep, SparseArray):
                subrep = subrep.asarray()
            elif isinstance(subrep, (int, float, np.integer, np.floating)):
                if subrep == 0:
                    if op_dim is None:
                        raise ValueError("was lazy and haven't filled operator dim yet...")
                    subrep = np.zeros(op_dim)
                else:
                    raise ValueError("don't know what to do with representation '{}'".format(subrep))

            if op_dim is None:
                op_dim = subrep.shape

            if conversion is not None:
                subrep = subrep * conversion

            subrep_lines = [
                " ".join(padding_fmt.format(real_fmt.format(e)) for e in line)
                for line in subrep
            ]
            line_len = len(subrep_lines[0])

            if rep_lines is None:
                rep_lines = subrep_lines
            else:
                rep_lines = [x + " " + y for x,y in zip(rep_lines, subrep_lines)]

            tag_fmt = "{:<" + str(line_len) + "}"
            base_tag=tag_fmt.format("<{a}|{A}({c})|{b}>".format(A=operator_symbol, a=a, c=c, b=b))
            if tag_line is None:
                tag_line = base_tag
            else:
                tag_line += " " + base_tag

        # we want to return a line list so the logger can add any prefixes it needs
        rep_lines.insert(0, tag_line)
        return rep_lines

    def operator_representation(self, operator_expansion,
                                order=None, subspace=None, contract=True,
                                logger_symbol="A",
                                logger_conversion=None
                                ):
        """
        Generates the representation of the operator in the basis of stored states

        :param operator_expansion: the expansion of the operator
        :type operator_expansion: Iterable[float] | Iterable[np.ndarray]
        :param order: the order of correction to go up to
        :type order: Iterable[float] | Iterable[np.ndarray]
        :param subspace: the subspace of terms in which the operator expansion is defined
        :type subspace: None | BasisStateSpace
        :return: the set of representation matrices for this operator
        :rtype: Iterable[np.ndarray]
        """

        # wavefunctions may stop below the energy order (2n+1 energies)
        mordor = len(self.wfn_corrections) - 1
        if order is None:
            order = mordor
        if order > mordor:
            raise PerturbationTheoryException("{}: can't correct up to order {} when zero-order states were only corrected up to order {}".format(
                type(self).__name__,
                order,
                mordor
            ))
        order = order + 1 # so that we actually do get up to the request order after accounting for the zeros...
        if len(operator_expansion) < order:
            operator_expansion = list(operator_expansion) + [0]*(order - len(operator_expansion))

        # we stopped supporting indexing based on the total set of inds...
        if subspace is None:
            wfn_corrs = self.wfn_corrections[:order]
        else:
            # need to make the subspace good with the subspace in which the corrections are defined...
            subspace_sel = self.total_basis.find(subspace, check=True)
            wfn_corrs = []
            for k in range(order):
                wfn_corrs.append(self.wfn_corrections[k][:, subspace_sel])

        # generalizes the dot product so that we can use 0 as a special value...
        dot = _safe_dot
        logger = self.logger
        logger = None if logger is None or isinstance(logger, NullLogger) else logger

        # does the dirty work of acutally applying the rep...
        reps = [[] for _ in range(order)]
        full_ops = []
        for k in range(order):
            tags = []
            op = []
            # apply each thing up to requested order...
            for a in range(k+1): # if k == 2: a=0, a=1, a=2
                for b in range(k-a+1): # if k==2, a==0: b=0, b=1, b=2; a==1: b=0, b=1
                    c = k - (a + b) # a + b + c == k
                    rop = operator_expansion[c]
                    if isinstance(rop, (int, float, np.integer, np.floating)): # constant reps...
                        if rop != 0: # cheap easy check
                            subrep = rop * dot(wfn_corrs[a], wfn_corrs[b].T)
                            op.append(subrep)
                        else:
                            subrep = 0
                            op.append(0)
                    else:
                        if isinstance(rop, nput.EvaluatedSparseMatrix):
                            subrep = rop.bilinear(wfn_corrs[a], wfn_corrs[b].T)
                            # Preserve the ordinary correction backend for the
                            # small result so sums with stored terms retain
                            # their existing arithmetic dispatch.
                            if isinstance(wfn_corrs[a], nput.RowSparseArray):
                                subrep = nput.RowSparseArray.from_native(subrep,
                                    block_bytes=wfn_corrs[a].block_bytes,
                                    block_size=wfn_corrs[a].block_size)
                            elif isinstance(wfn_corrs[a], SparseArray):
                                subrep = SparseArray.from_data(subrep)
                        else:
                            subrep = dot(dot(wfn_corrs[a], rop), wfn_corrs[b].T)
                        op.append(subrep)

                    full_ops.append([
                        (a, b, c),
                        subrep
                    ])

            if contract:
                op = sum(op)
            reps[k] = op

        if logger is not None:
            logger.log_print(full_ops, logger_symbol, logger_conversion, message_prepper=self._fmt_operator_rep)

        return reps

    def get_overlap_matrices(self):
        """
        Returns the overlap matrices for the set of corrections
        at each order of correction

        :return:
        :rtype:
        """

        wat = []
        for k in range(2 + 1):
            ov = None
            for i in range(k + 1):
                c1 = self.wfn_corrections[i].asarray()
                c2 = self.wfn_corrections[k - i].asarray()
                if ov is None:
                    ov = np.dot(c1, c2.T)
                else:
                    ov += np.dot(c1, c2.T)
            wat.append(ov)

        return wat

    # def checkpoint_save(self, checkpoint:Checkpointer):
    #     """
    #     Writes correction arrays to checkpoint
    #
    #     :param checkpoint:
    #     :type checkpoint:
    #     :return:
    #     :rtype:
    #     """
    #     import gc, sys
    #
    #     # self.states = states
    #     # self.coupled_states = coupled_states
    #     # self.total_basis = total_basis
    #     # self.energy_corrs = energy_corrs
    #     # self.all_energy_corrs = all_energy_corrections
    #     # self.wfn_corrections = wfn_corrections
    #     # self.degenerate_states = degenerate_states
    #     # self.degenerate_transf = degenerate_transformation
    #     # self.degenerate_energies = degenerate_energies
    #     # self.logger = logger
    #     checkpoint["wfn_corrections"] = self.wfn_corrections
    #     print(">>>>", sys.getrefcount(self.wfn_corrections))
    #     self.wfn_corrections = None
    #     gc.collect()
    #
    # def checkpoint_reload(self, checkpoint:Checkpointer):
    #     self.wfn_corrections = checkpoint['wfn_corrections']
    #
    # def disk_backed(self):
    #     return self.chk_backer(self)
    #
    # class chk_backer:
    #     def __init__(self, parent):
    #         self.parent = parent
    #         self.chk = None
    #     def load_chk(self):
    #         import tempfile as tf
    #         target = tf.NamedTemporaryFile(suffix=".hdf5").name
    #         self.chk = Checkpointer.from_file(target)
    #     def unload_chk(self):
    #         import os
    #         os.remove(self.chk.checkpoint_file)
    #     def __enter__(self):
    #         self.load_chk()
    #         self.chk.__enter__()
    #         self.parent.checkpoint_save(self.chk)
    #     def __exit__(self, exc_type, exc_val, exc_tb):
    #         self.parent.checkpoint_reload(self.chk)
    #         self.chk.__exit__(exc_type, exc_val, exc_tb)
    #         self.unload_chk()

    def savez(self, file):
        """
        **LLM Docstring**

        Intended to serialize the corrections to an `npz` file, but currently disabled -- immediately raises, noting the implementation is outdated; use `to_state`/`from_state` instead.

        :param file: the target file path
        :type file: str
        :return: never returns
        :rtype: None
        :raises NotImplementedError: always, with a message noting this method is outdated
        """
        raise NotImplementedError("old and wrong now")
        keys = dict(
            states=self.states,
            coupled_states=self.coupled_states,
            total_states=self.total_basis,
            energies=self.energy_corrs,
            wavefunctions=self.wfn_corrections
        )
        if self.degenerate_states is not None:
            keys['degenerate_states'] = self.degenerate_states
        if self.degenerate_transf is not None:
            keys['degenerate_transformation'] = self.degenerate_transf
        if self.degenerate_energies is not None:
            keys['degenerate_energies'] = self.degenerate_energies
        np.savez(file, **keys)
    @classmethod
    def loadz(cls, file):
        """
        **LLM Docstring**

        Intended to reconstruct corrections from an `npz` file previously written by `savez`, but currently disabled -- immediately raises, noting the implementation is outdated; use `to_state`/`from_state` instead.

        :param file: the source file path
        :type file: str
        :return: never returns
        :rtype: PerturbationTheoryCorrections
        :raises NotImplementedError: always, with a message noting this method is outdated
        """
        raise NotImplementedError("old and wrong now")
        keys = np.load(file)
        return cls.from_dicts(
            {
                "states":keys['states'],
                 "coupled_states":keys['coupled_states'],
                 "total_states":keys['total_states'],
                 "degenerate_states":keys['degenerate_states'] if 'degenerate_states' in keys else None
             },
            {
                "energies":keys['energies'],
                "wavefunctions":keys['wavefunctions'],
                "degenerate_transformation": keys['degenerate_transformation'] if 'degenerate_transformation' in keys else None,
                "degenerate_energies": keys['degenerate_energies'] if 'degenerate_energies' in keys else None
            },
            keys['hamiltonians']
        )

    def to_state(self, serializer=None):
        """
        **LLM Docstring**

        Serialize this object's core data (states, coupled states, total basis, energy/wavefunction corrections, and any degenerate-perturbation-theory data) into a plain dict.

        :param serializer: accepted for interface consistency but not used in this method's body
        :type serializer: object | None
        :return: the serialized state dict
        :rtype: dict
        """
        keys = dict(
            states=self.states,
            coupled_states=self.coupled_states,
            total_states=self.total_basis,
            energies=self.energy_corrs,
            wavefunctions=self.wfn_corrections,
            degenerate_states=self.degenerate_states,
            degenerate_transformations=self.degenerate_transf,
            degenerate_energies=self.degenerate_energies
        )
        return keys
    @classmethod
    def from_state(cls, data, serializer=None):
        """
        **LLM Docstring**

        Reconstruct a `PerturbationTheoryCorrections` object from a previously serialized state dict, deserializing the state-space objects via the given `serializer` and delegating to `from_dicts`.

        :param data: the serialized state, as produced by `to_state`
        :type data: dict
        :param serializer: the serializer used to deserialize the state-space objects
        :type serializer: object
        :return: the reconstructed corrections object
        :rtype: PerturbationTheoryCorrections
        """
        return cls.from_dicts(
            {
                "states": serializer.deserialize(data['states']),
                "coupled_states": serializer.deserialize(data['coupled_states']),
                "total_states": serializer.deserialize(data['coupled_states']),
                "degenerate_states": serializer.deserialize(data['degenerate_states']),
            },
            {
                "energies": data['energies'],
                "wavefunctions": data['wavefunctions'],
                "degenerate_transformation": data['degenerate_transformations'],
                "degenerate_energies": data['degenerate_energies']
            },
            data['hamiltonians'] # we probably want to ditch this for memory reasons...
        )


BasicAPTCorrections = collections.namedtuple("PTCorrections",
                                       ['initial_states', 'final_states', 'corrections']
                                       )

@dataclasses.dataclass
class AnalyticPerturbationTheoryCorrections:
    states: BasisStateSpace
    state_lists: 'list[tuple[np.ndarray, np.ndarray]]'
    _energies: np.ndarray = None
    _transition_moments: 'Iterable[np.ndarray]' = None
    _spectra: 'Iterable[DiscreteSpectrum]' = None
    _deperturbed_energies: np.ndarray = None
    _deperturbed_transition_moments: 'Iterable[np.ndarray]' = None
    _deperturbed_spectra: DiscreteSpectrum = None
    degenerate_states: 'Iterable[BasisStateSpace]' = None
    only_degenerate_terms: 'bool' = True
    _degenerate_hamiltonians: 'Iterable[np.ndarray]' = None
    _degenerate_coefficients: 'Iterable[np.ndarray]' = None
    _degenerate_state_list_transformations: 'Iterable[list[np.ndarray, np.ndarray]]' = None
    energy_corrections: BasicAPTCorrections = None
    transition_moment_corrections: 'Iterable[BasicAPTCorrections]' = None
    degenerate_hamiltonian_corrections: 'Iterable[BasicAPTCorrections]' = None
    operator_corrections: 'Iterable[BasicAPTCorrections]' = None
    _deperturbed_operator_values: 'Iterable[np.ndarray]' = None
    _operator_values: 'Iterable[np.ndarray]' = None
    operator_keys: 'Iterable[Any]' = None
    logger: 'Logger' = None

    _zpe_pos: int = None

    def get_zpe_pos(self) -> int:
        """
        **LLM Docstring**

        Find (and cache) the index of the zero-point-energy (ground) state within `self.states`, falling back to index `0` if the all-zeros excitation vector can't be found.

        :return: the ZPE state's index
        :rtype: int
        """
        if self._zpe_pos is None:
            basis = self.states
            try:
                zpe_pos = basis.find([np.zeros(basis.ndim, dtype=int)])
            except IndexError:
                zpe_pos = 0  # do this better in the future...
            else:
                zpe_pos = zpe_pos[0]
            self._zpe_pos = zpe_pos
        return self._zpe_pos

    @property
    def energies(self) -> np.ndarray:
        """
        **LLM Docstring**

        The final state energies: the sum of the (per-order) energy corrections if there are no degenerate states, otherwise the degenerate-perturbation-theory-corrected energies (computed via `get_degenerate_transformations`, which also populates the cached degenerate Hamiltonians/coefficients).

        :return: the state energies
        :rtype: np.ndarray
        """
        if self._energies is None:
            if self.degenerate_states is None:
                self._energies = np.sum(self.energy_corrections, axis=0)
            else:
                self._deperturbed_energies = np.sum(self.energy_corrections, axis=0)
                self._energies, (self._degenerate_hamiltonians, self._degenerate_coefficients) = self.get_degenerate_transformations(
                    self.states, self._deperturbed_energies
                )
        return self._energies

    @property
    def deperturbed_energies(self) -> np.ndarray:
        """
        **LLM Docstring**

        The (cached) deperturbed state energies -- the sum of the per-order energy corrections, without any degenerate-perturbation-theory rotation applied.

        :return: the deperturbed energies
        :rtype: np.ndarray
        """
        if self._deperturbed_energies is None:
            self._deperturbed_energies = np.sum(self.energy_corrections, axis=0)
        return self._deperturbed_energies

    @classmethod
    def handle_degenerate_transformation(cls, degenerate_ham):
        """
        **LLM Docstring**

        Diagonalize a degenerate-block Hamiltonian and reorder its eigenvalues/eigenvectors so that each output state is matched (by maximum overlap) to a distinct input state, avoiding two output states mapping to the same input state.

        :param degenerate_ham: the (Hermitian) degenerate-block Hamiltonian matrix to diagonalize
        :type degenerate_ham: np.ndarray
        :return: `(deg_engs, deg_transf)` -- the reordered eigenvalues and eigenvector (transformation) matrix
        :rtype: tuple[np.ndarray, np.ndarray]
        """
        deg_engs, deg_transf = np.linalg.eigh(degenerate_ham)

        # ov_thresh = .5
        # for i in range(len(deg_transf)):
        #     max_ov = np.max(deg_transf[:, i] ** 2)
        #     if max_ov < ov_thresh:  # there must be a single mode that has more than 50% of the initial state character?
        #         if logger is not None:
        #             logger.log_print(
        #                 "! state {i} is more than 50% mixed",
        #                 i=i
        #             )

        # we pick the terms with the max contribution from each input state
        # and zero out the contributions so that two states can't map
        # to the same input state
        sort_transf = np.abs(deg_transf.copy())
        sorting = [-1] * len(deg_transf)
        for i in range(len(deg_transf)):
            o = np.argmax(sort_transf[i, :])
            sorting[i] = o
            sort_transf[:, o] = 0.  # np.zeros(len(sort_transf))
        # print(">>>>", sorting)

        # self.logger.log_print('sorting: {s}', s=sorting)

        deg_engs = deg_engs[sorting,]
        deg_transf = deg_transf[:, sorting]
        return deg_engs, deg_transf

    def get_degenerate_transformations(self, basis, energies):
        """
        **LLM Docstring**

        Apply degenerate perturbation theory block by block: for each group of degenerate states, build its Hamiltonian block (summing the per-order corrections, with the diagonal set to the current deperturbed energies), diagonalize it via `handle_degenerate_transformation`, and write the resulting energies back into the running energy array.

        :param basis: the state space the energies are indexed against
        :type basis: BasisStateSpace
        :param energies: the deperturbed energies to correct, indexed against `basis`
        :type energies: np.ndarray
        :return: `(energies, (hams, transf))` -- the corrected energies, and the list of per-block Hamiltonians and diagonalizing transformations
        :rtype: tuple[np.ndarray, tuple[list[np.ndarray], list[np.ndarray]]]
        """
        energies = energies.copy()

        hams = []
        transf = []
        for block_num, (group, hcorr) in enumerate(
                zip(self.degenerate_states, self.degenerate_hamiltonian_corrections)
        ):
            ham = np.sum(hcorr, axis=0)
            # with self.logger.block(tag="Degenerate Block {n}", n=block_num + 1):
            #     self.logger.log_print("{s}",
            #                           s=group,
            #                           preformatter=lambda **kw: dict(
            #                               kw,
            #                               s=self.format_matrix(kw['s'])
            #                           ))
            e_pos = basis.find(group)
            if not self.only_degenerate_terms:
                ham = -ham  # only deg terms
            engs = energies[e_pos,]
            ham[np.diag_indices_from(ham)] = engs
            deg_engs, deg_mixing = self.handle_degenerate_transformation(ham)

            # with self.logger.block(tag='contributions'):
            #     self.logger.log_print(
            #         "{contribs}",
            #         contribs=deg_mixing,
            #         preformatter=lambda **kw: dict(
            #             kw,
            #             contribs=self.format_matrix(np.round(100 * (deg_mixing ** 2)))
            #         )
            #     )

            energies[e_pos] = deg_engs
            transf.append(deg_mixing)
            hams.append(ham)

        return energies, (hams, transf)

    @property
    def degenerate_hamiltonians(self):
        """
        **LLM Docstring**

        The (cached) per-block degenerate Hamiltonians, computed as a side effect of evaluating `energies` if not already cached.

        :return: the list of degenerate-block Hamiltonians
        :rtype: list[np.ndarray]
        """
        if self._degenerate_hamiltonians is None:
            e_base = self.energies # TODO: this is bad practice...
        return self._degenerate_hamiltonians
    @property
    def degenerate_coefficients(self):
        """
        **LLM Docstring**

        The (cached) per-block degenerate-perturbation-theory mixing coefficients, computed as a side effect of evaluating `energies` if not already cached.

        :return: the list of degenerate-block mixing-coefficient matrices
        :rtype: list[np.ndarray]
        """
        if self._degenerate_coefficients is None:
            e_base = self.energies # TODO: this is bad practice...
        return self._degenerate_coefficients

    def get_freqs(self):
        """
        **LLM Docstring**

        Compute the vibrational transition frequencies (final energies) relative to the zero-point energy.

        :return: the frequencies
        :rtype: np.ndarray
        """
        return self.energies - self.energies[self.get_zpe_pos()]

    def get_deperturbed_freqs(self):
        """
        **LLM Docstring**

        Compute the deperturbed vibrational transition frequencies relative to the deperturbed zero-point energy, if degenerate states are present; otherwise falls back to `get_freqs`.

        :return: the deperturbed frequencies
        :rtype: np.ndarray
        """
        if self.degenerate_states is not None:
            return self.deperturbed_energies - self.deperturbed_energies[self.get_zpe_pos()]
        else:
            return self.get_freqs()

    @property
    def degenerate_transformation_pairs(self):
        """
        **LLM Docstring**

        The (cached) per-block `(row_tf, col_tf)` transformation pairs mapping each `state_lists` block's raw initial/final states onto their degenerate-perturbation-theory-mixed counterparts, computed lazily via `_get_degenerate_tfs_mats`.

        :return: the list of per-block `[row_tf, col_tf]` transformation pairs
        :rtype: list[list[np.ndarray]]
        """
        if self._degenerate_state_list_transformations is None:
            self._degenerate_state_list_transformations = self._get_degenerate_tfs_mats()
        return self._degenerate_state_list_transformations
    def _get_degenerate_tfs_mats(self, logger=None):
        """
        **LLM Docstring**

        Build, for each `(initial_states, final_states)` block in `state_lists`, the pair of transformation matrices that map the raw (unmixed) initial/final states onto their degenerate-perturbation-theory-mixed linear combinations -- identity everywhere except in rows/columns corresponding to states that participate in a degenerate block, which are replaced by the corresponding column of that block's mixing coefficients -- validating that each resulting transformation is (approximately) unitary.

        :param logger: logger to report the degenerate blocks/transformations to; defaults to `self.logger`
        :type logger: Logger | str | None
        :return: the list of per-block `[row_tf, col_tf]` transformation-matrix pairs
        :rtype: list[list[np.ndarray]]
        :raises ValueError: if a computed row or column transformation isn't (approximately) unitary
        """
        #TODO: add checks to ensure that our blocks are complete and we have proper unitary tfs at the end
        if logger is None:
            logger = self.logger
        logger = Logger.lookup(logger)
        all_degs = BasisStateSpace(
            HarmonicOscillatorProductBasis(len(self.state_lists[0][0][0])),
            np.concatenate(self.degenerate_states, axis=0)
        )
        deg_map_row = np.concatenate([
            [i] * len(g) for i, g in enumerate(self.degenerate_states)
        ])
        deg_map_col = np.concatenate([
            np.arange(len(g)) for i, g in enumerate(self.degenerate_states)
        ])
        for i, block in enumerate(self.degenerate_states):
            with logger.block(tag="Degenerate block {i}", i=i + 1):
                logger.log_print(
                    "{blocks}",
                    blocks=block,
                    preformatter=lambda **kw: dict(
                        kw,
                        blocks="\n".join(StateMaker.parse_state(e) for e in kw['blocks'])
                    )
                )

        tfs = []
        for block_idx, (init_states, final_states) in enumerate(self.state_lists):
            initial_space = BasisStateSpace(
                HarmonicOscillatorProductBasis(len(init_states[0])),
                init_states
            )
            final_space = BasisStateSpace(
                HarmonicOscillatorProductBasis(len(init_states[0])),
                final_states
            )
            init_pos = all_degs.find(initial_space, missing_val=-1)
            final_pos = all_degs.find(final_space, missing_val=-1)

            # subcorr is a n_init x n_final object, but we need to figure out the transformation to apply to each axis
            # to do so we find the appropriate transformation and insert it
            row_tf = np.eye(len(init_states))
            for n,i in enumerate(init_pos):
                if i != -1:
                    col_pos = deg_map_row[i]
                    row_pos = deg_map_col[i]
                    deg_block = self.degenerate_coefficients[col_pos]
                    block_idx = initial_space.find(self.degenerate_states[col_pos])
                    # print(row_pos, col_pos, col_tf.shape)
                    row_tf[block_idx, n] = deg_block[:, row_pos]

            nz_init_pos = [i for i in init_pos if i > -1]
            nz_init = [s for i, s in zip(init_pos, init_states) if i > -1]
            if len(nz_init_pos) > 0:
                with logger.block(tag="Initial states ({ix})",
                                  ix=[(deg_map_row[i],  deg_map_col[i]) for i in nz_init_pos]):
                    logger.log_print(
                        "{initials}",
                        initials=nz_init,
                        preformatter=lambda **kw: dict(
                            kw,
                            initials="\n".join(StateMaker.parse_state(e) for e in kw['initials'])
                        )
                    )
                    logger.log_print(
                        "{tf}",
                        tf=row_tf,
                        preformatter=lambda **kw:dict(kw, tf="\n".join(logger.prep_array(kw['tf'])))
                    )
            if np.sum(np.abs((row_tf @ row_tf.T) - np.eye(len(init_states))).flatten()) > 1e-3:
                raise ValueError("Non-unitary row tf, something wrong with initial state degs")

            col_tf = np.eye(len(final_states))
            for n,i in enumerate(final_pos):
                if i != -1:
                    col_pos = deg_map_row[i]
                    deg_block = self.degenerate_coefficients[col_pos]
                    block_idx = final_space.find(self.degenerate_states[col_pos])
                    row_pos = deg_map_col[i]
                    col_tf[block_idx, n] = deg_block[:, row_pos]
            nz_final_pos = [i for i in final_pos if i > -1]
            nz_final = [s for i, s in zip(final_pos, final_states) if i > -1]
            if len(nz_final_pos) > 0:
                with logger.block(tag="Final states ({ix})",
                                  ix=[(deg_map_row[i],  deg_map_col[i]) for i in nz_final_pos]):
                    logger.log_print(
                        "{finals}",
                        finals=nz_final,
                        preformatter=lambda **kw: dict(
                            kw,
                            finals="\n".join(StateMaker.parse_state(e) for e in kw['finals'])
                        )
                    )
                    logger.log_print(
                        "{tf}",
                        tf=col_tf,
                        preformatter=lambda **kw:dict(kw, tf="\n".join(logger.prep_array(kw['tf'])))
                    )
            if np.sum(np.abs((row_tf @ row_tf.T) - np.eye(len(init_states))).flatten()) > 1e-3:
                raise ValueError("Non-unitary col tf, something wrong with final state degs")

            tfs.append([row_tf, col_tf])
        return tfs
    def _apply_degs_to_corrs(self, corrs, logger=None):
        """
        **LLM Docstring**

        Apply the per-block degenerate-perturbation-theory transformation pairs (from `degenerate_transformation_pairs`) to a set of per-block correction matrices (or, for multi-axis quantities like transition moments, a list of such per-block matrices per axis), sandwiching each block between the row and column transformations.

        :param corrs: the per-block correction data to transform, either a flat list of per-block matrices or a list of such lists (one per axis/operator component)
        :type corrs: list
        :param logger: logger, accepted for interface consistency but not used directly in this method's body
        :type logger: Logger | str | None
        :return: the transformed correction data, in the same nested structure as `corrs`
        :rtype: list
        """
        if logger is None:
            logger = self.logger
        logger = Logger.lookup(logger)


        has_subcorrs = not (isinstance(corrs[0], np.ndarray) and corrs[0].ndim == 2)
        if has_subcorrs:
            all_tms = [[] for _ in corrs]  # num axes
        else:
            all_tms = []
        tfs = self.degenerate_transformation_pairs

        for block_idx, (row_tf, col_tf) in enumerate(tfs):

            if has_subcorrs:
                for a, (storage, axis_moms) in enumerate(zip(all_tms, corrs)):
                    tf_corr = row_tf.T @ axis_moms[block_idx] @ col_tf
                    storage.append(tf_corr)
            else:
                all_tms.append(row_tf.T @ corrs[block_idx] @ col_tf)

        return all_tms

    @property
    def transition_moments(self):
        """
        **LLM Docstring**

        The (cached) final transition-dipole moments: the deperturbed transition moments if there are no degenerate states, otherwise those moments rotated by the degenerate-perturbation-theory transformation (via `_apply_degs_to_corrs`).

        :return: the per-axis, per-block transition moments
        :rtype: list
        """
        if self._transition_moments is None:
            logger = Logger.lookup(self.logger)
            null = NullLogger()
            if self.degenerate_states is None:
                self._transition_moments = self.deperturbed_transition_moments
            else:
                tmoms = self.deperturbed_transition_moments

                self._transition_moments = self._apply_degs_to_corrs(
                    tmoms,
                    logger = self.logger
                )

        return self._transition_moments

    @property
    def harmonic_transition_moments(self):
        """
        **LLM Docstring**

        The purely harmonic (zeroth-order) transition-dipole moments, extracted from the first entry of each block's transition-moment corrections.

        :return: the per-axis, per-block harmonic transition moments
        :rtype: list
        """
        return [
            [corr_block[0] for corr_block in axis]
            for axis in self.transition_moment_corrections
            # np.sum([np.sum(corr.corrections[n], axis=0) ** 2 for corr in self.transition_moment_corrections], axis=0)
            # for n in range(len(self.transition_moment_corrections[0]))
        ]

    @property
    def deperturbed_transition_moments(self):
        """
        **LLM Docstring**

        The (cached) deperturbed transition-dipole moments, summing each block's transition-moment corrections over all perturbative orders.

        :return: the per-axis, per-block deperturbed transition moments
        :rtype: list
        """
        if self._deperturbed_transition_moments is None:
            self._deperturbed_transition_moments = [
                [np.sum(corr_block, axis=0) for corr_block in axis]
                for axis in self.transition_moment_corrections
                # np.sum([np.sum(corr.corrections[n], axis=0) ** 2 for corr in self.transition_moment_corrections], axis=0)
                # for n in range(len(self.transition_moment_corrections[0]))
            ]
        return self._deperturbed_transition_moments

    def get_spectra(self, energies, transition_moments):
        """
        **LLM Docstring**

        Build a per-block list of discrete IR spectra from a set of state energies and transition moments, one spectrum per initial state in each `state_lists` block, with transition frequencies computed relative to that initial state's energy.

        :param energies: the state energies to compute transition frequencies from
        :type energies: np.ndarray
        :param transition_moments: the per-axis, per-block transition-moment data (as returned by `transition_moments`/`deperturbed_transition_moments`/`harmonic_transition_moments`)
        :type transition_moments: list
        :return: the per-block lists of per-initial-state discrete spectra
        :rtype: list[list[DiscreteSpectrum]]
        """
        spectra = []
        for block_idx, (init_states, final_states) in enumerate(self.state_lists):
            block_specs = []
            init_engs = energies[self.states.find(init_states),]
            final_engs = energies[self.states.find(final_states),]
            for i, init in enumerate(init_states):
                submoms = np.array([
                    axis_moms[block_idx][i]
                    for axis_moms in transition_moments
                ]).T
                freqs = final_engs - init_engs[i]
                block_specs.append(DiscreteSpectrum.from_transition_moments(freqs, submoms))
            spectra.append(block_specs)
        return spectra

    @property
    def harmonic_spectra(self):
        """
        **LLM Docstring**

        The purely harmonic (zeroth-order) IR spectra, built from the zeroth-order energy corrections and harmonic transition moments via `get_spectra`.

        :return: the per-block lists of per-initial-state harmonic spectra
        :rtype: list[list[DiscreteSpectrum]]
        """
        return self.get_spectra(
            self.energy_corrections[0],
            self.harmonic_transition_moments
        )

    @property
    def deperturbed_spectra(self):
        """
        **LLM Docstring**

        The (cached) deperturbed IR spectra, built from the deperturbed energies and transition moments via `get_spectra`.

        :return: the per-block lists of per-initial-state deperturbed spectra
        :rtype: list[list[DiscreteSpectrum]]
        """
        if self._deperturbed_spectra is None:
            self._deperturbed_spectra = self.get_spectra(
                self.deperturbed_energies,
                self.deperturbed_transition_moments
            )
        return self._deperturbed_spectra

    @property
    def spectra(self):
        """
        **LLM Docstring**

        The (cached) final IR spectra: the deperturbed spectra if there are no degenerate states, otherwise the spectra built from the degenerate-perturbation-theory-corrected energies and transition moments.

        :return: the per-block lists of per-initial-state spectra
        :rtype: list[list[DiscreteSpectrum]]
        """
        if self._spectra is None:
            if self.degenerate_states is None:
                self._spectra = self.deperturbed_spectra
            else:
                self._spectra = self.get_spectra(
                    self.energies,
                    self.transition_moments
                )
        return self._spectra

    @property
    def deperturbed_operator_values(self):
        """
        **LLM Docstring**

        The (cached) deperturbed values of any extra tracked operators, summing each operator's per-block corrections over all perturbative orders.

        :return: the per-operator, per-block deperturbed operator values
        :rtype: list
        """
        if self._deperturbed_operator_values is None:
            self._deperturbed_operator_values = [
                [np.sum(corr_block, axis=0) for corr_block in op]
                for op in self.operator_corrections
            ]
        return self._deperturbed_operator_values

    @property
    def operator_values(self):
        """
        **LLM Docstring**

        The (cached) final values of any extra tracked operators: the deperturbed operator values if there are no degenerate states, otherwise those values rotated by the degenerate-perturbation-theory transformation (via `_apply_degs_to_corrs`).

        :return: the per-operator, per-block operator values
        :rtype: list
        """
        if self._operator_values is None:
            if self.degenerate_states is None:
                self._operator_values = self.deperturbed_operator_values
            else:
                tmoms = self.deperturbed_operator_values

                self._operator_values = self._apply_degs_to_corrs(
                    tmoms,
                    logger=self.logger
                )

                # ops = self.deperturbed_operator_values
                # all_tms = [[] for _ in ops]  # num operators
                # for block_idx, (init_states, final_states) in enumerate(self.state_lists):
                #     for storage, axis_moms in zip(all_tms, ops):
                #         storage.append(
                #             self.apply_degenerate_transformations(
                #                 init_states, final_states,
                #                 axis_moms[block_idx]
                #             )
                #         )
                # self._operator_values = all_tms

        return self._operator_values



# ---------------------------------------------------------------------------------------------
#  Contributions (formerly VPT2/Contributions.py)
#  Optional bra/ket/operator order diagnostics using native analytic evaluation.
# ---------------------------------------------------------------------------------------------

class PerturbationTermOrder(collections.namedtuple('_PerturbationTermOrder',
        ['bra_order','ket_order','operator_order'])):
    """Matrix-code key convention: (bra order, ket order, operator order)."""
    __slots__=()
    def __new__(cls,bra_order,ket_order,operator_order):
        values=(bra_order,ket_order,operator_order)
        if any(isinstance(v,(bool,np.bool_)) or not isinstance(v,numbers.Integral) or v<0 for v in values):
            raise ValueError('bra, ket and operator orders must be nonnegative integers')
        return super().__new__(cls,*(int(v) for v in values))
    @property
    def order(self):return sum(self)
    @property
    def analytic_filter(self):return self.ket_order,self.operator_order,self.bra_order
    def label(self,symbol='A'):
        return '<{}|{}({})|{}>'.format(self.bra_order,symbol,self.operator_order,self.ket_order)

def _copy_pack(pack):return [[np.array(matrix,copy=True) for matrix in component] for component in pack]
def _sum_packs(packs):
    iterator=iter(packs);result=_copy_pack(next(iterator))
    for pack in iterator:
        if len(pack)!=len(result):raise ValueError('inconsistent operator component count')
        for i,(left,right) in enumerate(zip(result,pack)):
            if len(left)!=len(right):raise ValueError('inconsistent state block count')
            for j,(a,b) in enumerate(zip(left,right)):
                if a.shape!=np.shape(b):raise ValueError('inconsistent state matrix shapes')
                result[i][j]=a+b
    return result

class AnalyticTermContributions(Mapping):
    """Physical matrix elements by (bra,ket,operator) order, before final resonance rotation.

    Each value is component -> state block -> array[bra state,ket state].
    Individual terms are not symmetrized; Hermitian partners remain distinct.
    """
    def __init__(self,contributions,*,symbol,units,state_blocks,component_names=None,
                 metadata=None,reference=None,atol=1e-11,rtol=1e-9):
        self.contributions=dict(contributions);self.symbol=symbol;self.units=units
        if not self.contributions:raise ValueError('at least one contribution is required')
        self.state_blocks=[dict(bra_states=np.asarray(b['bra_states'],dtype=int),
                                ket_states=np.asarray(b['ket_states'],dtype=int)) for b in state_blocks]
        first=next(iter(self.contributions.values()));count=len(first)
        self.component_names=tuple(component_names or [symbol if count==1 else '{}_{}'.format(symbol,i) for i in range(count)])
        if len(self.component_names)!=count:raise ValueError('component_names does not match operator components')
        self.metadata=dict(metadata or {},term_key_order=['bra_order','ket_order','operator_order'],
            native_filter_order=['ket_order','operator_order','bra_order'],matrix_axes=['bra_state','ket_state'],
            native_operator_correction_to_matrix_element=-1,final_resonance_rotation_applied=False)
        self.reference=reference;self.reconstruction_error=None
        for key,pack in self.contributions.items():
            if len(pack)!=count:raise ValueError('inconsistent component count')
            for component in pack:
                if len(component)!=len(self.state_blocks):raise ValueError('inconsistent block count')
                for matrix,states in zip(component,self.state_blocks):
                    if np.shape(matrix)!=(len(states['bra_states']),len(states['ket_states'])):
                        raise ValueError('contribution matrix does not match its explicit state axes')
        if reference is not None:self.validate(atol=atol,rtol=rtol)
    def __getitem__(self,key):return self.contributions[key]
    def __iter__(self):return iter(self.contributions)
    def __len__(self):return len(self.contributions)
    @property
    def orders(self):return tuple(sorted({key.order for key in self}))
    @property
    def by_order(self):return {n:{key:value for key,value in self.items() if key.order==n} for n in self.orders}
    def term(self,key,component=0,block=0):return self[key][component][block]
    def sum(self,order,component=None,block=None):
        if order not in self.orders:raise KeyError(order)
        pack=_sum_packs(value for key,value in self.items() if key.order==order)
        if component is not None:pack=pack[component]
        if block is not None:
            if component is None:raise ValueError('specify component when selecting a block')
            pack=pack[block]
        return pack
    def validate(self,*,atol=1e-11,rtol=1e-9):
        if self.reference is None:raise ValueError('no independent aggregate reference was requested')
        largest=0.
        for n in self.orders:
            actual=self.sum(n);expected=self.reference[n]
            if len(actual)!=len(expected):raise ValueError('reference component count does not match contributions')
            for a_component,e_component in zip(actual,expected):
                if len(a_component)!=len(e_component):raise ValueError('reference block count does not match contributions')
                for a,e in zip(a_component,e_component):
                    if np.shape(a)!=np.shape(e):raise ValueError('reference matrix shape does not match contributions')
                    largest=max(largest,float(np.max(np.abs(a-e),initial=0.)))
                    np.testing.assert_allclose(a,e,atol=atol,rtol=rtol,
                        err_msg='bra/ket/operator terms do not reconstruct native aggregate at order {}'.format(n))
        self.reconstruction_error=largest
        return largest
    def rows(self,order=None,include_zeros=True):
        records=[]
        for key,pack in self.items():
            if order is not None and key.order!=order:continue
            for component,blocks in enumerate(pack):
                for block,(matrix,states) in enumerate(zip(blocks,self.state_blocks)):
                    for bra,ket in np.ndindex(matrix.shape):
                        value=matrix[bra,ket].item()
                        if not include_zeros and value==0:continue
                        records.append(dict(order=key.order,term=tuple(key),label=key.label(self.symbol),
                            component=self.component_names[component],block=block,
                            bra_state=tuple(int(n) for n in states['bra_states'][bra]),
                            ket_state=tuple(int(n) for n in states['ket_states'][ket]),value=value))
        return records
    def format_table(self,order=None,*,conversion=1.,units=None,include_zeros=True,number_format='{:.12g}'):
        """Native TableFormatter output; conversion affects display only."""
        rows=self.rows(order,include_zeros)
        body=[[r['order'],r['label'],r['component'],r['block'],str(r['bra_state']),str(r['ket_state']),r['value']*conversion] for r in rows]
        formatter=TableFormatter(['{}','{}','{}','{}','{}','{}',number_format],
            headers=[['Order','Term','Component','Block','Bra state','Ket state','Value [{}]'.format(self.units if units is None else units)]],column_join=' | ')
        return formatter.format(body)
    def to_dict(self):
        def array(value):
            value=np.asarray(value)
            return dict(real=value.real.tolist(),imag=value.imag.tolist()) if np.iscomplexobj(value) else value.tolist()
        def pack(value):return [[array(matrix) for matrix in component] for component in value]
        return dict(symbol=self.symbol,units=self.units,component_names=list(self.component_names),metadata=self.metadata,
            state_blocks=[{name:value.tolist() for name,value in states.items()} for states in self.state_blocks],
            contributions=[dict(term=list(key),order=key.order,label=key.label(self.symbol),values=pack(value)) for key,value in self.items()],
            reference=None if self.reference is None else {str(n):pack(value) for n,value in self.reference.items()},
            reconstruction_max_abs_error=self.reconstruction_error)
    @classmethod
    def collect(cls,evaluate,order,*,orders=None,term_orders=None,validate=True,**options):
        if isinstance(order,(bool,np.bool_)) or not isinstance(order,numbers.Integral) or order<0:raise ValueError('order must be a nonnegative integer')
        order=int(order)
        selected_orders=list(range(order+1)) if orders is None else list(orders)
        if not selected_orders or any(not isinstance(n,numbers.Integral) or isinstance(n,(bool,np.bool_)) or n<0 or n>order for n in selected_orders):
            raise ValueError('orders must be nonempty integers between zero and order')
        if term_orders is None:
            keys=[PerturbationTermOrder(bra,ket,n-bra-ket) for n in sorted(set(selected_orders)) for bra in range(n+1) for ket in range(n-bra+1)]
        else:
            keys=list(dict.fromkeys(PerturbationTermOrder(*key) for key in term_orders))
            if not keys or any(key.order>order or key.order not in selected_orders for key in keys):raise ValueError('selected term orders lie outside the requested orders')
        contributions={key:evaluate([key.analytic_filter],key.order)[key.order] for key in keys}
        reference=None
        if validate:
            reference=evaluate(None if term_orders is None else [key.analytic_filter for key in keys],order)
            reference={n:reference[n] for n in sorted({key.order for key in keys})}
        return cls(contributions,reference=reference,**options)
