"""
Provides `ContractedBasisHarmonicRepresentation` and friends, which couple
an external, already-indexed ("contracted") basis -- e.g. the eigenstates
of a 1D DVR -- to a `HarmonicOscillatorProductBasis`, following the same
general term-construction pattern VPT2 uses to build its potential (V) and
kinetic (G-matrix) term representations (see `Psience.VPT2.Hamiltonian`):

  potential-like term of order o:  ['x'] * o                (o factors of Q)
  kinetic-like term of order o:    ['p'] + ['x']*o + ['p']   (p Q...Q p)
"""

import math
import numpy as np
import scipy.sparse as sp

from .HarmonicOscillator import HarmonicOscillatorProductBasis
from .StateSpaces import BasisStateSpace, BraKetSpace

__all__ = [
    "ContractedBasisHarmonicRepresentation",
    "DVREigenbasisCouplingExpansion",
    "ContractedDVRHarmonicRepresentation"
]


# ===========================================================================
# ContractedBasisHarmonicRepresentation
# ===========================================================================

class ContractedBasisHarmonicRepresentation:
    """
    Couples an external "contracted" basis (indices n = 0 ... n_states-1;
    e.g. the eigenstates of a 1D DVR, but the class doesn't care what they
    actually are) to a `HarmonicOscillatorProductBasis`.

    For every pair (n, m) of contracted-basis indices, `basis_potential_coupling`
    and `basis_kinetic_coupling` each supply a `coupling_expansion`: a list
    of arrays, ordered 0, 1, ..., k, playing the role of successive Taylor
    orders in the H.O. coordinates:

        potential order o -> coefficient tensor of shape (n_ho,)*o,
                              contracted against o factors of 'x'
        kinetic   order o -> coefficient tensor of shape (n_ho,)*(o+2),
                              contracted against ['p'] + ['x']*o + ['p']
                              (a VPT2-style p Q...Q p sandwich)

    `basis_potential_coupling(n, m)` generalizes a bare linear
    `coupling_vector` (that's the order-1-only special case);
    `basis_kinetic_coupling(n, m)` is the analogous kinetic-energy-like
    expansion, following the same p/x term pattern used in
    `Psience.VPT2.Hamiltonian`.
    """

    def __init__(self,
                 n_states,
                 basis=None,
                 n_ho=None,
                 max_quanta=2,
                 state_space=None,
                 basis_potential_coupling=None,
                 basis_kinetic_coupling=None,
                 basis_operator_coupling=None,
                 operator_couplings=None,
                 operator_settings=None
                 ):
        """
        :param n_states: size of the external contracted basis (e.g. number
            of DVR eigenstates retained)
        :param basis: a `HarmonicOscillatorProductBasis`; built from `n_ho`
            if not supplied
        :param n_ho: number of H.O. modes (used only if `basis` is None)
        :param max_quanta: total-quanta cutoff used to build `state_space`
            if it isn't supplied directly
        :param state_space: a `BasisStateSpace` over `basis`; built via
            `BasisStateSpace.from_quanta(basis, range(max_quanta+1))` if
            not supplied
        :param basis_potential_coupling: callable (n, m) -> coupling_expansion
            (list of arrays, order 0..k) for potential-like ('x'*o) terms
        :param basis_kinetic_coupling: callable (n, m) -> coupling_expansion
            (list of arrays, order 0..k) for kinetic-like
            ('p' + 'x'*o + 'p') terms
        :param basis_operator_coupling: optional callable (n, m) returning an
            additional H.O. Representation, for example a mixed contracted/bath
            momentum term. It follows the native real-momentum convention.
        :param operator_settings: extra kwargs forwarded to
            `basis.representation(...)`
        """
        if basis is None:
            if n_ho is None:
                raise ValueError("need either `basis` or `n_ho`")
            basis = HarmonicOscillatorProductBasis(n_ho)
        self.basis = basis

        if state_space is None:
            state_space = BasisStateSpace.from_quanta(self.basis, list(range(max_quanta + 1)))
        self.state_space = state_space
        self.max_quanta = max_quanta

        self.n_states = n_states
        self.basis_potential_coupling = basis_potential_coupling
        self.basis_kinetic_coupling = basis_kinetic_coupling
        self.basis_operator_coupling = basis_operator_coupling
        self.operator_couplings = tuple(operator_couplings or ())
        self._operator_matrices = None
        self._targeted_pair_cache = {}
        self.operator_settings = {} if operator_settings is None else operator_settings

        self._coupled_space = None
        self._block_cache = {}

    # -- building a single order's `Representation` -------------------------

    def _potential_term_representation(self, order, coeffs, name=None, **settings):
        """order o -> o factors of 'x', axes = direct correspondence"""
        terms = ["x"] * order
        axes = [list(range(order)), list(range(order))]
        norm = 1.0 / math.factorial(order)
        return norm * self.basis.representation(
            *terms, coeffs=coeffs, axes=axes, name=name, **(self.operator_settings | settings)
        )

    def _kinetic_term_representation(self, order, coeffs, name=None, **settings):
        """order o -> ['p'] + ['x']*o + ['p'], VPT2-style p Q...Q p sandwich"""
        terms = ["p"] + ["x"] * order + ["p"]
        naxes = order + 2
        axes = [list(range(naxes)), list(range(naxes))]
        norm = 1.0 / (2 * math.factorial(order)) if order > 0 else 0.5
        return norm * self.basis.representation(
            *terms, coeffs=coeffs, axes=axes, name=name, **(self.operator_settings | settings)
        )

    # -- combining a whole coupling_expansion into one Representation ------

    def _expansion_representation(self, coupling_expansion, kind, n, m):
        """
        Sums the `Representation`s for every nonzero order in
        `coupling_expansion`. Potential order 0 (a bare constant -- no
        operators at all) can't be built as a `Representation` (there's no
        0-operator term to hand `basis.representation`), so it's split off
        and returned separately as a scalar to be added as
        `scalar * identity` when the final block matrix is realized.

        :return: (rep_or_None, scalar_shift)
        """
        rep = None
        scalar_shift = 0.0
        for order, coeffs in enumerate(coupling_expansion):
            if coeffs is None:
                continue
            coeffs = np.asanyarray(coeffs, dtype=float)
            if not np.any(coeffs):
                continue

            if kind == "potential" and order == 0:
                scalar_shift += float(coeffs)
                continue

            name = "{}[{},{}]({})".format("V" if kind == "potential" else "T", n, m, order)
            if kind == "potential":
                term_rep = self._potential_term_representation(order, coeffs, name=name)
            else:
                term_rep = self._kinetic_term_representation(order, coeffs, name=name)
            rep = term_rep if rep is None else rep + term_rep

        return rep, scalar_shift

    def block_representation(self, n, m):
        """
        Combined potential + kinetic `Representation` for contracted-basis
        indices (n, m) (`None` if there's no operator-bearing piece), plus
        any scalar (order-0 potential) shift.

        :return: (rep_or_None, scalar_shift)
        """
        pieces = []
        scalar_shift = 0.0

        if self.basis_potential_coupling is not None:
            v_expansion = self.basis_potential_coupling(n, m)
            if v_expansion is not None:
                v_rep, v_shift = self._expansion_representation(v_expansion, "potential", n, m)
                if v_rep is not None:
                    pieces.append(v_rep)
                scalar_shift += v_shift

        if self.basis_kinetic_coupling is not None:
            t_expansion = self.basis_kinetic_coupling(n, m)
            if t_expansion is not None:
                t_rep, t_shift = self._expansion_representation(t_expansion, "kinetic", n, m)
                if t_rep is not None:
                    pieces.append(t_rep)
                scalar_shift += t_shift  # kinetic order 0 is ['p','p'], always a real rep, so this stays 0

        if self.basis_operator_coupling is not None:
            extra = self.basis_operator_coupling(n, m)
            if extra is not None:
                pieces.append(extra)

        rep = None
        if len(pieces) > 0:
            rep = pieces[0]
            for p in pieces[1:]:
                rep = rep + p

        return rep, scalar_shift

    # -- realizing blocks and the total matrix ------------------------------

    def _targeted_brakets(self, dimensions, assume_symmetric):
        """All retained pairs agreeing outside an operator's active modes.

        Native representations evaluate the matrix elements, including zeros
        inside this conservative support. Mode-pair tables are reusable across
        coordinate and momentum monomials with the same spectator modes.
        """
        dimensions = tuple(sorted(set(int(i) for i in dimensions)))
        if dimensions not in self._targeted_pair_cache:
            spectators = np.delete(np.arange(self.state_space.ndim), dimensions)
            excitations = self.state_space.excitations
            if len(spectators):
                _, groups = np.unique(excitations[:, spectators], axis=0, return_inverse=True)
            else:
                groups = np.zeros(len(excitations), dtype=int)
            order = np.argsort(groups, kind='stable')
            splits = np.r_[0, np.flatnonzero(np.diff(groups[order]))+1, len(order)]
            rows = [np.arange(len(excitations))]
            columns = [rows[0]]
            for start, stop in zip(splits[:-1], splits[1:]):
                if stop-start > 1:
                    members = order[start:stop]
                    i, j = np.triu_indices(len(members), 1)
                    rows.append(members[i]); columns.append(members[j])
            self._targeted_pair_cache[dimensions] = (np.concatenate(rows), np.concatenate(columns))
        rows, columns = self._targeted_pair_cache[dimensions]
        if not assume_symmetric:
            off = rows != columns
            rows, columns = (np.r_[rows, columns[off]], np.r_[columns, rows[off]])
        # Cache canonical state indices once before repeated indexed takes.
        _ = self.state_space.indices
        return BraKetSpace(self.state_space.take_subspace(rows), self.state_space.take_subspace(columns))

    def _matrix_from_representation(self, rep, assume_symmetric=None, target_dimensions=None, sparse=False):
        if assume_symmetric is None:
            assume_symmetric = self.basis_operator_coupling is None
        if target_dimensions is None:
            # General operators can change different modes at different orders.
            coupled_space = rep.get_transformed_space(
                self.state_space, filter_space=self.state_space)[0]
        else:
            coupled_space = self._targeted_brakets(target_dimensions, assume_symmetric)
        mat = rep.get_representation_matrix(
            coupled_space, self.state_space, zero_element_warning=False,
            assume_symmetric=assume_symmetric, remove_duplicates=target_dimensions is None,
            clear_operator_caches=target_dimensions is None,
            clear_sparse_caches=target_dimensions is None
        )
        if sparse:
            matrix = mat.ascsr()
            matrix.eliminate_zeros()
            return matrix
        return mat.asarray()

    def _get_operator_matrices(self):
        """Realize separable external-matrix/H.O.-Representation couplings once."""
        if self._operator_matrices is None:
            matrices = []
            for external, operator in self.operator_couplings:
                external = sp.csr_matrix(external)
                if external.shape != (self.n_states, self.n_states):
                    raise ValueError("operator coupling matrix must use the contracted-state dimension")
                target_dimensions = None
                coefficients = getattr(getattr(operator, 'operator', None), 'coeffs', None)
                if (isinstance(coefficients, np.ndarray) and coefficients.ndim == 1
                        and coefficients.shape == (self.state_space.ndim,)):
                    target_dimensions = np.flatnonzero(coefficients)
                    if not len(target_dimensions):
                        target_dimensions = None
                matrices.append((external, sp.csr_matrix(
                    self._matrix_from_representation(operator, assume_symmetric=False,
                        target_dimensions=target_dimensions, sparse=True))))
            self._operator_matrices = matrices
        return self._operator_matrices

    def get_block(self, n, m):
        """
        The sparse (n_ho_states x n_ho_states) matrix block coupling
        contracted-basis states n and m (cached).
        """
        key = (n, m)
        if key not in self._block_cache:
            n_ho_states = len(self.state_space.indices)
            rep, scalar_shift = self.block_representation(n, m)
            if rep is None:
                mat = np.zeros((n_ho_states, n_ho_states))
            else:
                mat = self._matrix_from_representation(rep)
            if scalar_shift != 0.0:
                mat = mat + scalar_shift * np.eye(n_ho_states)
            mat = sp.csr_matrix(mat)
            for external, operator in self._get_operator_matrices():
                mat = mat + external[n, m] * operator
            self._block_cache[key] = mat
        return self._block_cache[key]

    def build_total_matrix(self):
        """
        Assembles the full block-sparse matrix over the joint
        (contracted-basis) (x) (harmonic-oscillator) space. Only blocks
        n >= m are ever built directly; n < m blocks are filled in by
        transposition.
        """
        n_states = self.n_states
        blocks = [[None] * n_states for _ in range(n_states)]
        for n in range(n_states):
            for m in range(n + 1):
                block = self.get_block(n, m)
                blocks[n][m] = block
                if n != m:
                    blocks[m][n] = block.T
        return sp.bmat(blocks, format='csr')


    def build_hamiltonian(self, contracted_energies, harmonic_frequencies):
        """Add the uncoupled DVR/external and oscillator energies to the coupling.

        Both inputs use the same energy units as the coupling coefficients.
        The state ordering is contracted-state major, then ``state_space``.
        This leaves ``build_total_matrix`` as the interaction-only operator.
        """
        energies = np.asarray(contracted_energies, dtype=float)
        frequencies = np.asarray(harmonic_frequencies, dtype=float)
        occupations = np.asarray(self.state_space.excitations)
        if energies.shape != (self.n_states,):
            raise ValueError("contracted_energies must contain one energy per contracted state")
        if frequencies.shape != (occupations.shape[-1],):
            raise ValueError("harmonic_frequencies must contain one frequency per oscillator")
        if not np.all(np.isfinite(energies)) or not np.all(np.isfinite(frequencies)):
            raise ValueError("reference energies and frequencies must be finite")
        if np.any(frequencies <= 0):
            raise ValueError("harmonic frequencies must be positive")
        bath = (occupations + .5) @ frequencies
        reference = (energies[:, np.newaxis] + bath[np.newaxis, :]).ravel()
        return self.build_total_matrix() + sp.diags(reference, format='csr')


# ===========================================================================
# DVREigenbasisCouplingExpansion
# ===========================================================================

class DVREigenbasisCouplingExpansion:
    """
    Builds `basis_potential_coupling`/`basis_kinetic_coupling` callables
    (suitable for `ContractedBasisHarmonicRepresentation`) from a proper
    `DVRWavefunctions` object and a set of explicitly-ordered terms, each a
    scalar function of the DVR coordinate together with a fixed H.O.-side
    coupling tensor:

        order o contributes   c_o(r) * K_o
    to the coupling_expansion, where `c_o` is a function of the DVR
    coordinate alone and `K_o` is a constant tensor of the appropriate
    shape (a scalar for order 0, a length-n_ho vector for order 1, a
    matrix for order 2, etc). The (n, m) matrix element of c_o(r) is
    obtained through the wavefunctions' own matrix-element machinery,
    `DVRWavefunctions.expectation`, rather than by manually contracting a
    bare eigenvector array:

        <n| c_o(r) |m> = wavefunctions.expectation(c_o)

    (`expectation` accepts `c_o` as a callable -- evaluating it on
    `wavefunctions.grid` internally -- and returns the full (n_states,
    n_states) matrix of <n|c_o(r)|m> values at once). Each order's matrix
    elements are computed once and cached, so repeated (n, m) queries are
    cheap. Terms are supplied as explicit `(order, coord_function, tensor)`
    triples (rather than assuming list-position == order) so that, e.g., a
    purely order-1 (linear) coupling can be specified without also having to
    supply a dummy order-0 term.
    """

    def __init__(self,
                 wavefunctions,
                 potential_terms=None,
                 kinetic_terms=None
                 ):
        """
        :param wavefunctions: a `DVRWavefunctions` object; matrix elements
            are obtained via `wavefunctions.expectation(coord_function)`
        :type wavefunctions: DVRWavefunctions
        :param potential_terms: list of (order, coord_function, tensor) triples
            for potential-like ('x'*order) terms; `coord_function` maps the
            grid -> array(n_grid,) (or any grid-resolved tensor `expectation`
            accepts), `tensor` has shape (n_ho,)*order (a plain scalar for
            order 0)
        :param kinetic_terms: same idea, for kinetic-like ('p'+'x'*order+'p')
            terms; `tensor` has shape (n_ho,)*(order + 2)
        """
        self.wavefunctions = wavefunctions

        self.potential_terms = list(potential_terms or [])
        self.kinetic_terms = list(kinetic_terms or [])

        self._potential_matrix_elements = {}
        self._kinetic_matrix_elements = {}

    def _matrix_elements(self, coord_function):
        """
        <n| c(r) |m> for every (n, m) at once, via the wavefunctions' own
        expectation-value machinery.
        """
        return self.wavefunctions.expectation(coord_function)

    def _get_expansion(self, terms, cache, n, m):
        if len(terms) == 0:
            return None
        max_order = max(order for order, _, _ in terms)
        expansion = [None] * (max_order + 1)
        for order, coord_function, tensor in terms:
            if order not in cache:
                cache[order] = self._matrix_elements(coord_function)
            contribution = cache[order][n, m] * np.asanyarray(tensor, dtype=float)
            expansion[order] = (
                contribution if expansion[order] is None else expansion[order] + contribution
            )
        return expansion

    def basis_potential_coupling(self, n, m):
        return self._get_expansion(self.potential_terms, self._potential_matrix_elements, n, m)

    def basis_kinetic_coupling(self, n, m):
        return self._get_expansion(self.kinetic_terms, self._kinetic_matrix_elements, n, m)


# ===========================================================================
# ContractedDVRHarmonicRepresentation
# ===========================================================================

class ContractedDVRHarmonicRepresentation(ContractedBasisHarmonicRepresentation):
    """
    A `ContractedBasisHarmonicRepresentation` whose "contracted basis" is
    literally the eigenstates of a 1D DVR: it stores the `DVRWavefunctions`
    object directly (rather than a bare grid + eigenvector array) and a
    harmonic state space, and builds `basis_potential_coupling` /
    `basis_kinetic_coupling` automatically from a `coupling_potential`
    (and, optionally, `coupling_kinetic`) function.

    `coupling_potential(grid)` is called once, on the whole DVR grid, and
    must return a list of arrays -- one per expansion order
    o = 0, 1, ..., k -- of shape (n_grid,) + (n_ho,)*o. This is more
    general than `DVREigenbasisCouplingExpansion`: there's no assumption
    that the order-o term factors into a scalar coordinate function times
    a fixed H.O.-side tensor; it can be an arbitrary grid-point-resolved
    tensor. `coupling_kinetic(grid)` works the same way, but returns
    tensors of shape (n_grid,) + (n_ho,)*(o+2), for the p Q...Q p sandwich
    terms.

    Every element of the resulting coupling_expansion is obtained by
    literally averaging the grid-resolved tensor over the DVR
    wavefunctions:

        M_o[n, m] = sum_k  psi_n(r_k) * T_o(r_k) * psi_m(r_k)

    (`np.einsum('kn,k...,km->nm...', wfn_data, T_o, wfn_data)`), computed
    once per order and cached; `basis_potential_coupling(n, m)`/
    `basis_kinetic_coupling(n, m)` then just index into that cache.
    """

    def __init__(self,
                 wavefunctions,
                 state_space=None,
                 basis=None,
                 n_ho=None,
                 max_quanta=2,
                 coupling_potential=None,
                 coupling_kinetic=None,
                 basis_operator_coupling=None,
                 operator_couplings=None,
                 operator_settings=None
                 ):
        """
        :param wavefunctions: a `DVRWavefunctions` object (has `.grid` and
            `.wavefunctions`, the (n_grid, n_states) eigenvector matrix)
        :param state_space: harmonic `BasisStateSpace`; built from
            `max_quanta` if not supplied
        :param basis: a `HarmonicOscillatorProductBasis`; built from
            `n_ho` (or inferred from the coupling functions) if not supplied
        :param n_ho: number of H.O. modes, if not inferable/supplied via `basis`
        :param max_quanta: total-quanta cutoff for the default `state_space`
        :param coupling_potential: callable grid -> list of arrays, order
            0..k, shapes (n_grid,) + (n_ho,)*o
        :param coupling_kinetic: callable grid -> list of arrays, order
            0..k, shapes (n_grid,) + (n_ho,)*(o+2)
        :param operator_settings: extra kwargs forwarded to
            `basis.representation(...)`
        """
        self.wavefunctions = wavefunctions
        self.grid = wavefunctions.grid
        n_states = wavefunctions.wavefunctions.shape[1]

        self.coupling_potential = coupling_potential
        self.coupling_kinetic = coupling_kinetic
        self._potential_matrix_elements = None
        self._kinetic_matrix_elements = None

        if basis is None and n_ho is None:
            n_ho = self._infer_n_ho()

        super().__init__(
            n_states=n_states,
            basis=basis,
            n_ho=n_ho,
            max_quanta=max_quanta,
            state_space=state_space,
            basis_potential_coupling=(
                self._basis_potential_coupling if coupling_potential is not None else None
            ),
            basis_kinetic_coupling=(
                self._basis_kinetic_coupling if coupling_kinetic is not None else None
            ),
            basis_operator_coupling=basis_operator_coupling,
            operator_couplings=operator_couplings,
            operator_settings=operator_settings
        )

    def build_total_matrix(self):
        """Assemble averaged tensors as sparse Kronecker products.

        Each H.O. monomial is realized once, rather than once per external
        state pair. This is the same contraction as ``get_block``. An arbitrary
        ``basis_operator_coupling`` callback retains the general block path;
        separable terms should use ``operator_couplings=[(matrix, rep), ...]``.
        """
        if self.basis_operator_coupling is not None:
            return super().build_total_matrix()
        n_ho_states = len(self.state_space.indices)
        dimension = self.n_states * n_ho_states
        # Accumulate sparse terms in a balanced tree. Repeatedly adding each
        # small term to the full matrix would revisit its growing support for
        # every monomial, which is costly for a many-mode harmonic bath.
        partial_matrices = []
        def add_term(term):
            level = 0
            while level < len(partial_matrices) and partial_matrices[level] is not None:
                term = partial_matrices[level] + term
                partial_matrices[level] = None
                level += 1
            if level == len(partial_matrices):
                partial_matrices.append(term)
            else:
                partial_matrices[level] = term
        # Exchanging modes whose occupation columns are identical leaves every
        # retained state unchanged. Their projected monomials are therefore
        # identical (while repeated and distinct mode indices remain separate).
        # This is useful for energy-selected spaces containing many high-frequency
        # vacuum modes; no term or virtual transition is dropped by this cache.
        occupation_classes = None
        if isinstance(self.basis, HarmonicOscillatorProductBasis):
            _, occupation_classes = np.unique(self.state_space.excitations.T,
                                               axis=0, return_inverse=True)
        operator_cache = {}
        sources = []
        if self.coupling_potential is not None:
            sources.append(('potential', self._get_potential_matrix_elements()))
        if self.coupling_kinetic is not None:
            sources.append(('kinetic', self._get_kinetic_matrix_elements()))
        for kind, expansion in sources:
            for order, tensor in enumerate(expansion):
                if tensor is None:
                    continue
                tensor = np.asarray(tensor)
                component_shape = tensor.shape[2:]
                for indices in np.ndindex(component_shape):
                    external = tensor[(slice(None), slice(None)) + indices]
                    if not np.any(external):
                        continue
                    if kind == 'potential' and order == 0:
                        operator = sp.eye(n_ho_states, format='csr')
                    else:
                        if occupation_classes is None:
                            key = (kind, order, indices)
                        else:
                            aliases = {}
                            monomial_indices = indices
                            if kind == 'potential' or (kind == 'kinetic' and order == 0):
                                monomial_indices = sorted(indices, key=lambda i:(occupation_classes[i], i))
                            pattern = tuple((int(occupation_classes[i]),
                                             aliases.setdefault(i, len(aliases))) for i in monomial_indices)
                            key = (kind, order, pattern)
                        operator = operator_cache.get(key)
                        if operator is None:
                            coefficient = np.zeros(component_shape)
                            coefficient[indices] = 1.
                            rep = (self._potential_term_representation(order, coefficient, contraction_method='direct')
                                   if kind == 'potential' else
                                   self._kinetic_term_representation(order, coefficient, contraction_method='direct'))
                            operator = sp.csr_matrix(self._matrix_from_representation(
                                rep, target_dimensions=np.unique(indices), sparse=True))
                            operator_cache[key] = operator
                    if operator.nnz:
                        add_term(sp.kron(sp.csr_matrix(external), operator, format='csr'))
        for external, operator in self._get_operator_matrices():
            add_term(sp.kron(external, operator, format='csr'))
        matrix = sp.csr_matrix((dimension, dimension))
        for partial in partial_matrices:
            if partial is not None:
                matrix = matrix + partial
        return matrix

    def _infer_n_ho(self):
        for coupling, extra in ((self.coupling_potential, 0), (self.coupling_kinetic, 2)):
            if coupling is None:
                continue
            for T in coupling(self.grid):
                if T is not None and np.ndim(T) > 1:
                    return np.asanyarray(T).shape[1]
        raise ValueError(
            "couldn't infer `n_ho` from the coupling functions; please supply `basis` or `n_ho` explicitly"
        )

    def _average_over_wavefunctions(self, tensor_stack):
        """
        (n_grid,) + extra_dims  ->  (n_states, n_states) + extra_dims,
        via the wavefunctions' own `expectation` matrix-element machinery
        (it accepts a precomputed grid-resolved array directly, so there's
        no need to re-derive the contraction by hand).
        """
        return self.wavefunctions.expectation(np.asanyarray(tensor_stack, dtype=float))

    def _get_potential_matrix_elements(self):
        if self._potential_matrix_elements is None:
            terms = self.coupling_potential(self.grid)
            self._potential_matrix_elements = [
                self._average_over_wavefunctions(T) if T is not None else None
                for T in terms
            ]
        return self._potential_matrix_elements

    def _get_kinetic_matrix_elements(self):
        if self._kinetic_matrix_elements is None:
            terms = self.coupling_kinetic(self.grid)
            self._kinetic_matrix_elements = [
                self._average_over_wavefunctions(T) if T is not None else None
                for T in terms
            ]
        return self._kinetic_matrix_elements

    def _basis_potential_coupling(self, n, m):
        return [mat[n, m] if mat is not None else None for mat in self._get_potential_matrix_elements()]

    def _basis_kinetic_coupling(self, n, m):
        return [mat[n, m] if mat is not None else None for mat in self._get_kinetic_matrix_elements()]
