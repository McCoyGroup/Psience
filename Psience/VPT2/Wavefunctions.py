"""
Provides classes to support wave functions coming from VPT calculations
"""

import numpy as np, itertools as ip, time, enum, math

from McUtils.Numputils import SparseArray
from McUtils.Devutils import CascadingPropertyManager, cascading_property, str_is
import McUtils.Numputils as nput
from McUtils.Scaffolding import ParameterManager, Checkpointer, NullCheckpointer
from McUtils.Data import UnitsData
from McUtils.Formatters import TableFormatter

from ..Wavefun import Wavefunctions
from ..BasisReps import SimpleProductBasis, BraKetSpace, StateMaker

from .Terms import DipoleTerms, OperatorTerms
from .Solver import PerturbationTheoryCorrections

__all__ = [
    # 'PerturbationTheoryWavefunction',
    'PerturbationTheoryWavefunctions'
]

__reload_hook__ = ["..Wavefun"]


# class PerturbationTheoryWavefunction(ExpansionWavefunction):
#     """
#     These things are fed the first and second order corrections
#     """
#
#     def __init__(self, mol, basis, corrections):
#         """
#         :param mol: the molecule the wavefunction is for
#         :type mol: Molecule
#         :param basis: the basis the expansion is being done in
#         :type basis: RepresentationBasis
#         :param corrections: the corrections to the terms
#         :type corrections: PerturbationTheoryCorrections
#         """
#         self.mol = mol
#         self.corrs = corrections
#         self.rep_basis = basis
#         super().__init__(self.corrs.energies, self.corrs.wavefunctions, None)
#
#     @property
#     def order(self):
#         return self.corrs.order
#
#     def expectation(self, operator, other):
#         return NotImplemented
#
#     @property
#     def zero_order_energy(self):
#         return self.corrs.energies[0]

class PerturbationTheoryWavefunctions(Wavefunctions):
    """
    These things are fed the first and second order corrections
    """

    def __init__(self,
                 mol, basis, corrections,
                 initial_states=None,
                 modes=None,
                 mode_selection=None,
                 mode_transformation=None,
                 full_surface_mode_selection=None,
                 logger=None,
                 checkpoint=None,
                 results=None,
                 operator_settings=None,
                 expansion_options=None,
                 degenerate_transformation_layout=None # need to see if this is really necessary...
                 ):
        """
        :param mol: the molecule the wavefunction is for
        :type mol: Molecule
        :param basis: the basis the expansion is being done in
        :type basis: SimpleProductBasis
        :param corrections: the corrections to the terms
        :type corrections: PerturbationTheoryCorrections
        """
        self._cascade_manager = CascadingPropertyManager(self)
        super().__init__(None, corrections) # just to

        self.mol = mol
        self.corrs = corrections
        self.modes = modes
        self.mode_selection = mode_selection
        self.mode_transformation = mode_transformation
        self.full_surface_mode_selection = full_surface_mode_selection
        self.rep_basis = basis  # temporary hack until I decided how to merge the idea of
        # AnalyticWavefunctions with a RepresentationBasis
        self.initial_states = initial_states # For tracking where to start when calculating properties
        self._init_inds = None
        self._tm_dat = None
        self._dipole_terms = None
        self._dipole_partitioning = self.DipolePartitioningMethod.Standard
        self.logger = logger

        self.checkpointer = Checkpointer.build_canonical(checkpoint)
        if results is None:
            self.results = self.checkpointer
        else:
            self.results = Checkpointer.build_canonical(results)
            
        if expansion_options is None:
            expansion_options = {}
        self.expansion_options = expansion_options
        self.operator_settings = operator_settings if operator_settings is not None else {}
        if 'skipped_coefficient_threshold' in self.operator_settings:
            self.operator_settings = self.operator_settings.copy()
            del self.operator_settings['skipped_coefficient_threshold']
        self._order = None
        self.degenerate_transformation_layout="column" if degenerate_transformation_layout is None else degenerate_transformation_layout

        # super().__init__(
        #     self.corrs.energies,
        #     self.corrs.wfn_corrections,
        #     None
        # )

    def get_dimension(self):
        return len(self.modes)

    @property
    def energies(self):
        return self.corrs.energies
    @energies.setter
    def energies(self, engs):
        if engs is not None:
            raise ValueError("can't set energies")

    def to_state(self, serializer=None):
        keys = dict(
            corrections=self.corrs,
            molecule=self.mol,
            modes=self.modes,
            mode_selection=self.mode_selection,
            basis=self.rep_basis,
            expansion_options=self.expansion_options,
            operator_settings=self.operator_settings,
            logger=self.logger
        )
        return keys

    @classmethod
    def from_state(cls, data, serializer=None):
        return cls(
            serializer.deserialize(data['molecule']),
            serializer.deserialize(data['basis']), serializer.deserialize(data['corrections']),
            modes=serializer.deserialize(data['modes']),
            mode_selection=serializer.deserialize(data['mode_selection']),
            logger=serializer.deserialize(data['logger']),
            operator_settings=serializer.deserialize(data['operator_settings']),
            expansion_options=serializer.deserialize(data['expansion_options'])
        )

    @property
    def degenerate_transformation(self):
        return self.corrs.degenerate_transf

    @property
    def initial_state_indices(self):
        if self._init_inds is None:
            if self.initial_states is not None:
                self._init_inds = self.corrs.states.find(self.initial_states)
            else:
                self._init_inds = (0,)
        return self._init_inds

    def energies_to_order(self, order=None):
        if order is None:
            order = self.corrs.order
        return np.sum(self.corrs.energy_corrs[:, :order+1], axis=1)
    @property
    def deperturbed_energies(self):
        return self.energies_to_order()
    def deperturbed_frequencies(self, order=None):
        if self.initial_states is not None:
            raise NotImplementedError("haven't initial_spaces to this yet")
        eng = self.energies_to_order(order=order)
        return eng[1:] - eng[0]

    @property
    def order(self):
        if self._order is None:
            return self.corrs.order
        else:
            return self._order

    def expectation(self, operator, other=None):
        raise NotImplementedError("general expectation values not implemented yet...")

    @property
    def zero_order_energies(self):
        return self.corrs.energy_corrs[:, 0]

    def get_M0(self, mu_0):
        return self.rep_basis.representation(name='M(0)', coeffs=mu_0,
                                             axes=[[], []],
                                             **self.operator_settings
                                             )
    def get_M1(self, mu_1):
        return self.rep_basis.representation("x", name='M(1)', coeffs=mu_1,
                                             axes=[[0], [1]],
                                             **self.operator_settings
                                             )
    def get_M2(self, mu_2):
        return 1 / 2 * self.rep_basis.representation("x", "x", name="M(2)",
                                                     coeffs=mu_2,
                                                     axes=[[0, 1], [1, 2]],
                                                     **self.operator_settings
                                                     )
    def get_M3(self, mu_3):
        return 1 / 6 * self.rep_basis.representation("x", "x", "x", name="M(3)", coeffs=mu_3,
                                                     axes=[[0, 1, 2], [1, 2, 3]],
                                                     **self.operator_settings
                                                     )
    def get_Mi(self, i, mu, base_sym="M"):
        extra = mu.ndim - i
        return 1 / math.factorial(i) * self.rep_basis.representation(
            *(("x",) * i), name="{}({})".format(base_sym, i), coeffs=mu,
            axes=[list(range(0, i)), list(range(extra, i + extra))],
            **self.operator_settings
        )

    # @profile
    def _get_rep_states(self, m, k, order, ket_spaces, bra_spaces):
            with self.logger.block(tag="getting coupled states for {}".format(m)):
                start = time.time()
                inds = None
                rules = m.selection_rules
                store = getattr(getattr(getattr(self, 'corrs', None), 'total_basis', None), 'store', None)
                # bra_space = bra_spaces.to_single().take_unique()
                # ket_space = ket_spaces.to_single().take_unique()
                # inds, filter = bra_space.get_representation_brakets(
                #     other=ket_space, return_filter=True,
                #     selection_rules=m.selection_rules
                # )

                def union_spaces(spaces):
                    if store is not None:
                        return store.union_spaces(spaces)
                    result = None
                    for space in spaces:
                        result = space if result is None else result.union(space)
                    return result

                for i in range(order):
                    ket_space = union_spaces(
                        kets[j]
                        for j in range(order) if i + j + k <= (order-1)
                        for kets in ket_spaces.spaces
                    )
                    bra_space = union_spaces(bras[i] for bras in bra_spaces.spaces)

                    # self.logger.log_print("<{bras}|{k}|{kets}>", bras=bra_space, kets=ket_space, k=k)

                    if ket_space is not None:
                        filt=None
                        new_inds, filt = bra_space.get_representation_brakets(
                            other=ket_space, filter=filt, return_filter=True,
                            selection_rules=rules
                        )  # no selection rules here
                        # filters[nk][j] = filter
                        if inds is None:
                            inds = new_inds #type: BraKetSpace
                        else:
                            inds = inds.concatenate(new_inds)
                end = time.time()

                self.logger.log_print([
                    'got {sp}',
                    'took {t:.3f}s...'
                    ],
                    sp=inds,
                    t=end - start
                )

            if inds is None:
                raise ValueError("Dipole operator {} (order {}) has empty representation at order {}".format(
                    m,
                    k,
                    order-1
                ))

            inds = inds.remove_duplicates(assume_symmetric=True)

            return inds

    @staticmethod
    def _is_zero(x):
        return isinstance(x, (int, float, np.integer, np.floating)) and x == 0
    # from memory_profiler import profile
    # @profile
    def _mu_representations(self,
                            mu,
                            M,
                            space,
                            bra_spaces,
                            ket_spaces,
                            order,
                            partitioning,
                            rep_inds,
                            allow_higher_dipole_terms=False
                            ):

        # define out reps based on partitioning style
        if partitioning is None:
            partitioning = self.dipole_partitioning
        elif not isinstance(partitioning, self.DipolePartitioningMethod):
            partitioning = self.DipolePartitioningMethod(partitioning)

        # filters = [[None] * (order+1) for _ in range(ket_spaces.nstates)]
        def get_states(m, k):
            return self._get_rep_states(m, k, order, ket_spaces, bra_spaces)

        if all(
                    isinstance(m, (np.ndarray, SparseArray)) and m.shape == (M, M)
                    or self._is_zero(m)
                    for m in mu
        ): # we were passed representations to reuse
            mu_terms = mu
            if (
                    partitioning == self.DipolePartitioningMethod.Standard and
                    order > 1
                    and len(mu_terms) < 4
            ):
                mu_3 = [d[3] for d in self.dipole_terms]
                m3 = self.get_M3(mu_3)
                if rep_inds[3] is None:
                    m3_inds = get_states(m3, 2)
                    with self.logger.block(tag="building {h}".format(h=m3)):
                        rep_inds[3] = m3_inds
                        rep_3 = m3.get_representation_matrix(rep_inds[3], self.corrs.total_basis, remove_duplicates=False)
                mu_terms.append(rep_3)
                # mu_terms = mu_terms + [rep_3]
        else:
            int_part = partitioning == self.DipolePartitioningMethod.Intuitive


            mu_coeffs = []
            # mu_0 = np.array([m[0] for m in mu])
            # mu_coeffs.append(mu_0)
            # if (not int_part and order > 0) or (int_part and order > 1):
            #     mu_1 = np.array([m[1] for m in mu])
            # else:
            #     mu_1 = None
            # mu_coeffs.append(mu_1)
            # if (not int_part and order > 1) or (int_part and order > 2):
            #     mu_2 = np.array([m[2] for m in mu])
            # else:
            #     mu_2 = None
            # mu_coeffs.append(mu_2)
            # if (not int_part and order > 2) or (int_part and order > 3):
            #     mu_3 = np.array([m[3] for m in mu])
            # else:
            #     mu_3 = None
            # mu_coeffs.append(mu_3)

            n = self.corrs.states.ndim
            for i in range(order + (1 if not int_part else 0)):
                mu_sel = []
                if self._is_zero(mu):
                    mu_sel = [np.zeros((n,)*i), np.zeros((n,)*i), np.zeros((n,)*i)]
                else:
                    for m in mu:
                        if self._is_zero(m):
                            mu_sel.append(np.zeros((n,)*i))
                        else:
                            try:
                                mu_sel.append(m[i])
                            except IndexError:
                                if allow_higher_dipole_terms:
                                    mu_sel.append(np.zeros((n,)*i))
                                else:
                                    raise ValueError("dipole expansion not provided to order {}".format(i))

                mu_coeffs.append(np.array(mu_sel))

            # if (not int_part and order > 3) or (int_part and order > 4):
            #     raise NotImplementedError("dipole representations up to order {} with {} partitioning not supported yet".format(
            #         order,
            #         self.DipolePartitioningMethod
            #     ))

            reps = []
            for i, mu in enumerate(mu_coeffs):
                m = self.get_Mi(i, mu)
                if partitioning == self.DipolePartitioningMethod.Intuitive:
                    inds = get_states(m, i)
                elif partitioning == self.DipolePartitioningMethod.Standard:
                    inds = get_states(m, max(0, i-1))
                else:
                    raise ValueError("don't know how to interpret dipole partitioning {}".format(partitioning))

                if i >= len(rep_inds):
                    for d in range(i-len(rep_inds) + 1):
                        rep_inds.append(None)
                rep_inds[i] = inds
                reps.append(m)

            # reps = [m1, m2, m3]
            mu_terms = [None] * len(reps)
            tb = self.corrs.total_basis
            # with self.corrs.disk_backed():

            for i, h in enumerate(reps):
                m_pairs = rep_inds[i]
                if m_pairs is None:
                    raise ValueError("representation indices haven't filled enough to calculate {}".format(h))

                with self.logger.block(tag="building {}".format(h)):
                    start = time.time()
                    sub = h.get_representation_matrix(m_pairs, tb
                                                      # TODO: clearly there's some kind of issue in M(3)?
                                                      , zero_element_warning=False # expect zeros in M(3)...?
                                                      # , remove_duplicates=False
                                                      )
                    end = time.time()
                    self.logger.log_print('took {t:.3f}s...', t=end - start)
                # sub = generate_rep(h, m_pairs)
                mu_terms[i] = sub

        return mu_terms

    # @profile
    def _transition_moments(self,
                            mu_x, mu_y, mu_z,
                            correction_terms=None,
                            lower_states=None,
                            excited_states=None,
                            degenerate_transformation=None,
                            partitioning=None,
                            order=None
                            ):
        """
        Calculates the x, y, and z components of the transition moment between
        the wavefunctions stored.
        By default, only calculates moments involving the ground states.

        :param mu_x: dipole x components (1st, 2nd, 3rd derivatives in normal modes)
        :type mu_x: Iterable[np.ndarray]
        :param mu_y: dipole y components (1st, 2nd, 3rd derivatives in normal modes)
        :type mu_y: Iterable[np.ndarray]
        :param mu_z: dipole z components (1st, 2nd, 3rd derivatives in normal modes)
        :type mu_z: Iterable[np.ndarray]
        :param partitioning: whether to put linear and constant in mu_0 (standard) or linear in mu_1 (intuitive)
        :type partitioning: None | str
        :return:
        :rtype:
        """

        if order is None:
            exp_order = None if 'expansion_order' not in self.expansion_options else self.expansion_options['expansion_order']
            if exp_order is None:
                exp_order = self.order
            elif isinstance(exp_order, int):
                exp_order = exp_order + 1
            else:
                if 'dipole' in exp_order:
                    exp_order = exp_order['dipole'] + 1
                elif 'default' in exp_order:
                    exp_order = exp_order['default'] + 1
                else:
                    exp_order = self.order
            if self.wigner_context is not None:
                # 2n+1 runs keep wavefunctions only through n; the Lagrangian rule
                # still gives every transition-moment order the run was asked for
                order = min([exp_order, self.order])
            else:
                order = min([exp_order, self.order, len(self.corrs.wfn_corrections)])
        if self.wigner_context is not None:
            return self._wigner_transition_moments(
                [mu_x, mu_y, mu_z],
                lower_states=lower_states,
                excited_states=excited_states,
                degenerate_transformation=degenerate_transformation,
                partitioning=partitioning,
                order=order
            )

        logger = self.logger
        with logger.block(tag="Calculating intensities:", printoptions={'linewidth':int(1e8)}):

            space = self.corrs.coupled_states
            # store this for handling the degenerate_transformation
            lower_states_input = self.initial_state_indices if lower_states is None else lower_states
            upper_states_input = tuple(range(space.nstates)) if excited_states is None else excited_states

            if lower_states is None:
                low_spec = self.initial_state_indices
            else:
                if isinstance(lower_states, (int, np.integer)):
                    lower_states = (lower_states,)
                low_spec = lower_states
            lower_states = space[(low_spec,)]

            if excited_states is None:
                up_spec = tuple(range(space.nstates))
                excited_states = space
            else:
                if isinstance(excited_states, (int, np.integer)):
                    excited_states = (excited_states,)
                up_spec = excited_states
                excited_states = space[(up_spec,)]

            bra_spaces = lower_states  # if isinstance(lower_states, BasisStateSpace) else lower_states.to_single().take_unique()
            ket_spaces = excited_states  # if isinstance(excited_states, BasisStateSpace) else excited_states.to_single().take_unique()

            # M = len(space.indices)
            logger.log_print(
                [
                    "lower/upper states: {l}/{u}"
                ],
                l=len(low_spec),
                u=len(up_spec)
            )

            if correction_terms is None:
                with logger.block(tag='taking correction subspaces:'):
                    start = time.time()
                    logger.log_print('getting ground space...')
                    corr_terms_lower = [self.corrs.wfn_corrections[i][low_spec, :] for i in range(order)]
                    logger.log_print(
                        [
                            "highest-order space: {s}",
                        ],
                        s=corr_terms_lower[-1]
                    )

                    logger.log_print('getting excited space...')
                    corr_terms_upper = [self.corrs.wfn_corrections[i][up_spec, :].T for i in range(order)]
                    logger.log_print(
                        [
                            "highest-order space: {s}",
                        ],
                        s=corr_terms_upper[-1]
                    )

                    end = time.time()
                    logger.log_print(
                        [
                            "took {t:.3f}s..."
                        ],

                        t=end - start
                    )
            else:
                corr_terms_lower, corr_terms_upper = correction_terms

            rep_inds = [None] * 4
            M = self.corrs.wfn_corrections[0].shape[1]
            total_space = self.corrs.total_basis
            transition_moment_components = np.zeros((order, 3)).tolist()  # x, y, and z components of the 0th, 1st, and 2nd order stuff

            mu = [mu_x, mu_y, mu_z]

            # define out reps based on partitioning style
            if partitioning is None:
                partitioning = self.dipole_partitioning
            elif not isinstance(partitioning, self.DipolePartitioningMethod):
                partitioning = self.DipolePartitioningMethod(partitioning)

            logger.log_print(
                [
                    "dipole partitioning: {m}"
                ],
                m=partitioning.value
            )

            # raise Exception(corr_terms[1], corr_terms_lower[1], corr_terms_upper[1], low_spec, len(low_spec), len(up_spec))

            mu_reps = self._mu_representations(
                mu,
                M,
                total_space,
                bra_spaces,
                ket_spaces,
                order,
                partitioning,
                rep_inds,
                allow_higher_dipole_terms=self.expansion_options.get('allow_higher_dipole_terms', True)
            )

            # raise Exception("...")
                # logger.log_print(
                #     [
                #         "took {t:.3f}s..."
                #     ],
                #     t=end-start
                # )

            # raise Exception(mu_terms)
            if degenerate_transformation is None:
                degenerate_transformation = self.corrs.degenerate_transf
            if degenerate_transformation is not None:
                    # raise  Exception("ugh")
                    # degenerate_transformation = degenerate_transformation.T

                if len(lower_states_input) > 1:
                    deg_transf_lower = degenerate_transformation[np.ix_(lower_states_input, lower_states_input)]
                    if self.degenerate_transformation_layout == "column":
                        deg_transf_lower = deg_transf_lower.T
                else:
                    deg_transf_lower = None
                if len(upper_states_input) > 1:
                    if self.degenerate_transformation_layout == "column":
                        deg_transf_upper = degenerate_transformation[:, upper_states_input]
                    else:
                        deg_transf_upper = degenerate_transformation[upper_states_input, :].T
                else:
                    deg_transf_upper = None
            else:
                deg_transf_lower = deg_transf_upper = None

            if degenerate_transformation is not None:
                transition_moment_components_deg = np.zeros((order, 3)).tolist()  # x, y, and z components of the 0th, 1st, and 2nd order stuff
            else:
                transition_moment_components_deg = None

            corr_terms = self.corrs.wfn_corrections
            for a in range(3):
                mu_basic_terms = [r[:, :, a] for r in mu_reps]
                if partitioning == self.DipolePartitioningMethod.Intuitive:
                    mu_terms = mu_basic_terms[:order]
                elif partitioning == self.DipolePartitioningMethod.Standard:
                    mu_terms = ([mu_basic_terms[0] + mu_basic_terms[1]]
                                + mu_basic_terms[2:order + 1])
                else:
                    raise ValueError("don't know how to interpret dipole partitioning {}".format(partitioning))

                # define out reps based on partitioning style
                with logger.block(tag="axis: {}".format(a)):
                    logger.log_print(
                        [
                            "non-zero dipole terms: {nt}"
                        ],
                        nt=len(mu_terms) - mu_terms.count(0)
                    )

                    with logger.block(tag="calculating corrections..."):
                        start = time.time()
                        for q in range(order):  # total quanta
                            # logger.log_print("calculating corrections at order {q}...", q=q)
                            terms_depert = []
                            terms_deg = []
                            # should do this smarter
                            for i, j, k in ip.product(range(q + 1), range(q + 1), range(q + 1)):
                                if i + j + k == q:
                                    if len(mu_terms) <= k or len(corr_terms) <= i or len(corr_terms) <= j:
                                        new = np.zeros((len(low_spec), len(up_spec)))
                                        new_deg = new
                                    else:
                                        m = mu_terms[k]
                                        if self._is_zero(m):
                                            # to make it easy to zero stuff out
                                            new = np.zeros((len(lower_states_input), len(upper_states_input)))
                                            new_deg = new
                                        else:
                                            c_lower = corr_terms_lower[i]
                                            c_upper = corr_terms_upper[j]
                                            num = c_lower.dot(m)
                                            new = num.dot(c_upper)
                                            if degenerate_transformation is not None:
                                                new_deg = new
                                                if deg_transf_lower is not None:
                                                    new_deg = deg_transf_lower.dot(new_deg)
                                                if deg_transf_upper is not None:
                                                    new_deg = new_deg.dot(deg_transf_upper)
                                            else:
                                                new_deg = None
                                        if isinstance(new, SparseArray):
                                            new = new.asarray()
                                        new = new.reshape((len(lower_states_input), len(upper_states_input)))
                                    terms_depert.append(new)

                                    if degenerate_transformation is not None:
                                        if isinstance(new_deg, SparseArray):
                                            new_deg = new_deg.asarray()
                                        new_deg = new_deg.reshape((len(lower_states_input), len(upper_states_input)))
                                        terms_deg.append(new_deg)
                                    # raise Exception(new.toarray())
                            # print(q, a)
                            transition_moment_components[q][a] = terms_depert
                            if degenerate_transformation is not None:
                                transition_moment_components_deg[q][a] = terms_deg
                            end = time.time()
                            logger.log_print(
                                "took {t:.3f}s",
                                t=end - start
                            )

            # we calculate it explicitly like this up front in case we want to use it later since the shape
            # can be a bit confusing ([0-order, 1-ord, 2-ord], [x, y, z])
            tmom = self._compute_tmom_to_order(transition_moment_components, order-1)

            if degenerate_transformation is not None:
                tmom_deg = self._compute_tmom_to_order(transition_moment_components_deg, order-1)
            else:
                tmom_deg = None

            # mu_reps already organized like x/y/z
            # mu_reps = [
            #     [m[a] for m in mu_reps]
            #     for a in range(3)
            # ]

        # print(
        #     (tmom, transition_moment_components),
        #     (tmom_deg, transition_moment_components_deg)
        #
        # )
        with self.results:
            if degenerate_transformation is not None:
                self.results["transition_moments"] = transition_moment_components_deg
                self.results["nondegenerate_transition_moments"] = transition_moment_components
            else:
                self.results["transition_moments"] = transition_moment_components

        return [(tmom, transition_moment_components), (tmom_deg, transition_moment_components_deg), mu_reps, (corr_terms_lower, corr_terms_upper)]

    @classmethod
    def _compute_tmom_to_order(cls, transition_moment_components, order):
        # we calculate it explicitly like this up front in case we want to use it later since the shape
        # can be a bit confusing ([0-order, 1-ord, 2-ord], [x, y, z])
        return [
            sum(
                sum(ip.chain(transition_moment_components[i][j]))
                if not isinstance(transition_moment_components[i][j], (float, int, np.floating, np.integer))
                else transition_moment_components[i][j]
                for i in range(order + 1)  # correction order
            ) for j in range(3)  # xyz
        ]

    # region 2n+1 (Lagrangian) transition moments
    wigner_term_labels = ("<T|M|T>", "-<dT|M|T>", "-<r|z>")
    wigner_stack_size = 32

    @property
    def wigner_context(self):
        """The solver data a `wigner_2n1` run leaves for the 2n+1 property rule (else `None`)."""
        return getattr(self.corrs, 'wigner_context', None)

    def _wigner_operator_orders(self, mu, order, partitioning):
        """
        Operator objects per perturbative order, matching the native partitioning:
        Standard puts the constant and linear terms at order 0 and degree k+1 at order k,
        Intuitive puts degree k at order k. Returns [order][operators].
        """
        int_part = partitioning == self.DipolePartitioningMethod.Intuitive
        allow_higher = self.expansion_options.get('allow_higher_dipole_terms', True)
        n = self.corrs.states.ndim
        degrees = []
        for i in range(order + (0 if int_part else 1)):
            coeffs = []
            for m in mu:
                if self._is_zero(m):
                    coeffs.append(np.zeros((n,) * i))
                    continue
                try:
                    coeffs.append(m[i])
                except IndexError:
                    if allow_higher:
                        coeffs.append(np.zeros((n,) * i))
                    else:
                        raise ValueError("dipole expansion not provided to order {}".format(i))
            coeffs = np.array(coeffs)
            degrees.append(None if not np.any(coeffs) else self.get_Mi(i, coeffs))
        if int_part:
            by_order = [[d] for d in degrees]
        else:
            by_order = [[degrees[0], degrees[1] if len(degrees) > 1 else None]] + [[d] for d in degrees[2:]]
        return [[op for op in ops if op is not None] for ops in by_order][:order]

    @staticmethod
    def _wigner_csr(rep):
        import scipy.sparse as sp
        if rep is None or (isinstance(rep, (int, float, np.integer, np.floating)) and rep == 0):
            return None
        if sp.issparse(rep):
            return rep.tocsr()
        if hasattr(rep, 'ascsr'):
            return rep.ascsr()
        return sp.csr_matrix(np.asarray(rep))

    def _wigner_property_basis(self, lower_rows, operator_orders, order):
        """
        Sources and selection-rule spaces for the 2n+1 contractions.

        An element of H[p] enters only with one state in the lower region of weight
        <= order - p (lower-state wavefunction error, weight = summed perturbative
        order of the Hamiltonian steps from the lower states) or in the operator
        region (one operator step plus Hamiltonian weight <= order - n - 1: the upper
        multipliers' sources); an order-c operator element only with a lower state of
        weight <= order - c. Each operator's rule space is built once from its sources
        and serves both to extend the basis and as its representation's brakets.
        Returns (P, h_spaces, op_spaces) with the total basis first in P.
        """
        from ..BasisReps import BasisStateSpace
        ctx = self.wigner_context
        perts = ctx['perturbations']
        n = ctx['wavefunction_order']
        m = order - 1
        K = max(m - n - 1, 0)
        T = self.corrs.total_basis

        def rules_of(op):
            return None if op is None or self._is_zero(op) or not hasattr(op, 'selection_rules') else op.selection_rules

        def expand(space, rules):
            return space.apply_selection_rules(rules).to_single().take_unique()

        def union(a, b):
            return b if a is None else (a if b is None else a.union(b))

        h_rules = {p: rules_of(perts[p]) for p in range(1, min(len(perts), m + 1))}
        h_rules = {p: r for p, r in h_rules.items() if r is not None}
        lower = BasisStateSpace(T.basis, self.corrs.states.excitations[np.asarray(lower_rows)])
        # lower layers of weight w <= m: H[p] sources need w <= m - p, an order-c
        # operator w <= m - c, so order-0 terms (a permanent dipole) need w = m
        layers = [lower]
        for w in range(1, m + 1):
            layer = None
            for p, rules in h_rules.items():
                if p <= w and layers[w - p] is not None:
                    layer = union(layer, expand(layers[w - p], rules))
            layers.append(layer)
        inner, acc = [], None
        for layer in layers:
            acc = union(acc, layer)
            inner.append(acc)
        op_layers = []
        for w in range(K + 1):
            layer = None
            for c in range(min(w, len(operator_orders) - 1) + 1):
                for op in operator_orders[c]:
                    if layers[w - c] is not None:
                        layer = union(layer, expand(layers[w - c], rules_of(op)))
            for p, rules in h_rules.items():
                if p <= w and op_layers[w - p] is not None:
                    layer = union(layer, expand(op_layers[w - p], rules))
            op_layers.append(layer)
        op_region = None
        for layer in op_layers:
            op_region = union(op_region, layer)

        def lower_sources(limit):
            return inner[min(limit, len(inner) - 1)] if limit >= 0 else None

        P = T
        h_spaces = {}
        for p, rules in h_rules.items():
            src = union(lower_sources(m - p), op_region)
            if src is None or len(src) == 0:
                continue
            space = src.apply_selection_rules(rules)
            h_spaces[p] = (src, space)
            P = P.union(src).union(space.to_single().take_unique())
        op_spaces = {}
        for c, ops in enumerate(operator_orders):
            src = lower_sources(m - c)
            if src is None or len(src) == 0:
                continue
            for i, op in enumerate(ops):
                space = src.apply_selection_rules(rules_of(op))
                op_spaces[(c, i)] = (src, space)
                P = P.union(src).union(space.to_single().take_unique())
        if not np.array_equal(P.find(T.excitations), np.arange(len(T))):
            raise ValueError("property basis must keep the total basis first")
        return P, h_spaces, op_spaces

    def _wigner_representations(self, P, h_spaces, op_spaces, operator_orders, order, axes=3):
        """
        Hamiltonian and operator matrices on P: fresh elements for every pair with a
        source state (see `_wigner_property_basis`), the solver's elements for all
        other pairs of the total basis.
        """
        import scipy.sparse as sp
        ctx = self.wigner_context
        perts, old = ctx['perturbations'], ctx['representations']
        m = order - 1
        nT, nP = len(self.corrs.total_basis), len(P)
        H = [None] * (m + 1)
        h0 = perts[0].get_representation_matrix(P, P, diagonal=True, zero_element_warning=False)
        H[0] = sp.diags(np.asarray(self._wigner_csr(h0).diagonal()).reshape(-1)).tocsr()
        for p in range(1, m + 1):
            new = None
            touched = np.zeros(nP, dtype=bool)
            if p in h_spaces:
                src, space = h_spaces[p]
                touched[P.find(src.excitations)] = True
                new = self._wigner_csr(perts[p].get_representation_matrix(space, P, zero_element_warning=False))
            prev = self._wigner_csr(old[p] if p < len(old) else None)
            if prev is not None:
                keep = sp.diags((~touched[:nT]).astype(float))
                prev = keep @ prev[:nT, :nT] @ keep
                prev = sp.block_diag([prev, sp.csr_matrix((nP - nT, nP - nT))]).tocsr() if nP > nT else prev
                new = prev if new is None else new + prev
            H[p] = None if new is None else new.tocsr()
        naxes = 1 if axes is None else axes
        ops = [[None] * len(operator_orders) for _ in range(naxes)]
        for (c, i), (src, space) in op_spaces.items():
            rep = operator_orders[c][i].get_representation_matrix(space, P, zero_element_warning=False)
            for a in range(naxes):
                mat = self._wigner_csr(rep if axes is None else rep[:, :, a])
                ops[a][c] = mat if ops[a][c] is None else ops[a][c] + mat
        return H, ops

    def _wigner_groups(self):
        """Row groups (resonance blocks and singletons) covering every state."""
        groups = [np.asarray(g) for g in self.wigner_context.get('groups', [])]
        covered = np.zeros(len(self.corrs.states), dtype=bool)
        for g in groups:
            covered[g] = True
        groups += [np.array([i]) for i in np.where(~covered)[0]]
        return groups

    def _wigner_stack(self, groups, nP):
        corrs = self.corrs.wfn_corrections
        stack = []
        for c in corrs:
            block = np.zeros((len(groups), len(groups[0]), nP))
            for i, g in enumerate(groups):
                rows = c[g, :]
                rows = rows.asarray() if hasattr(rows, 'asarray') else (rows.toarray() if hasattr(rows, 'toarray') else np.asarray(rows))
                rows = np.asarray(rows).reshape(len(g), -1)  # single-row slices come back 1D
                block[i, :, :rows.shape[1]] = rows
            stack.append(block)
        positions = np.array([self.corrs.total_basis.find(self.corrs.states.excitations[g]) for g in groups])
        return stack, positions

    @staticmethod
    def _wigner_specs(lower_input, upper_input):
        if isinstance(lower_input, (int, np.integer)):
            lower_input = (lower_input,)
        if isinstance(upper_input, (int, np.integer)):
            upper_input = (upper_input,)
        return np.asarray(lower_input), np.asarray(upper_input)

    def _wigner_contract(self, operator_orders, low_spec, up_spec, order, axes=3):
        """
        2n+1 operator blocks between the requested lower and upper states:
        returns [q][term][axis] arrays (len(low_spec), len(up_spec)) with the terms
        (trial, -lower correction, -upper correction) of `WignerPropertySeries`,
        plus the operator representations on the property basis.
        """
        from .Corrections import WignerPropertySeries
        logger = self.logger
        n = self.wigner_context['wavefunction_order']
        naxes = 1 if axes is None else axes
        groups = self._wigner_groups()
        group_of = {int(r): gi for gi, g in enumerate(groups) for r in g}
        lower_groups = sorted({group_of[int(r)] for r in low_spec})
        upper_groups = sorted({group_of[int(r)] for r in up_spec})
        lower_rows = np.concatenate([groups[g] for g in lower_groups])
        with logger.block(tag="building property basis"):
            start = time.time()
            P, h_spaces, op_spaces = self._wigner_property_basis(lower_rows, operator_orders, order)
            H, ops = self._wigner_representations(P, h_spaces, op_spaces, operator_orders, order, axes=axes)
            logger.log_print(["total basis: {t}", "property basis: {p}", "took {s:.3f}s"],
                             t=len(self.corrs.total_basis), p=len(P), s=time.time() - start)
        series = WignerPropertySeries(H, order - 1, n)
        low_pos = {int(r): i for i, r in enumerate(low_spec)}
        up_pos = {int(r): i for i, r in enumerate(up_spec)}
        terms = [np.zeros((3, naxes, len(low_spec), len(up_spec))) for _ in range(order)]
        by_size = {}
        for g in upper_groups:
            by_size.setdefault(len(groups[g]), []).append(g)
        with logger.block(tag="contracting"):
            start = time.time()
            for lg in lower_groups:
                lrows = groups[lg]
                stack, pos = self._wigner_stack([lrows], len(P))
                lower = series.block(stack, pos)
                lerr = series.lower_error(lower)
                for size, gs in by_size.items():
                    for i in range(0, len(gs), self.wigner_stack_size):
                        chunk = [groups[g] for g in gs[i:i + self.wigner_stack_size]]
                        stack, pos = self._wigner_stack(chunk, len(P))
                        upper = series.block(stack, pos)
                        plain, low, up = series.moments(lower, lerr, upper, ops)
                        for G, urows in enumerate(chunk):
                            for l, lr in enumerate(lrows):
                                if int(lr) not in low_pos:
                                    continue
                                for f, ur in enumerate(urows):
                                    if int(ur) not in up_pos:
                                        continue
                                    a, b = low_pos[int(lr)], up_pos[int(ur)]
                                    for q in range(order):
                                        terms[q][0, :, a, b] = plain[q][:, G, l, f]
                                        terms[q][1, :, a, b] = -low[q][:, G, l, f]
                                        terms[q][2, :, a, b] = -up[q][:, G, l, f]
            logger.log_print("took {s:.3f}s", s=time.time() - start)
        return terms, ops

    def _wigner_rotation(self, degenerate_transformation, low_spec, up_spec):
        """The native degenerate-transformation application, as a function on (low, up) blocks."""
        if degenerate_transformation is None:
            degenerate_transformation = self.corrs.degenerate_transf
        if degenerate_transformation is None:
            return None
        if len(low_spec) > 1:
            tl = degenerate_transformation[np.ix_(low_spec, low_spec)]
            if self.degenerate_transformation_layout == "column":
                tl = tl.T
        else:
            tl = None
        if len(up_spec) > 1:
            if self.degenerate_transformation_layout == "column":
                tu = degenerate_transformation[:, up_spec]
            else:
                tu = degenerate_transformation[up_spec, :].T
        else:
            tu = None

        def dense(x):
            if isinstance(x, SparseArray) or hasattr(x, 'asarray'):
                x = x.asarray()
            elif hasattr(x, 'toarray'):
                x = x.toarray()
            return np.asarray(x)

        tl = None if tl is None else dense(tl)
        tu = None if tu is None else dense(tu)

        def rotate(x):
            x = dense(x)
            if tl is not None:
                x = tl.dot(x)
            if tu is not None:
                x = x.dot(tu)
            return x.reshape((len(low_spec), len(up_spec)))
        return rotate

    def _wigner_transition_moments(self, mu, lower_states=None, excited_states=None,
                                   degenerate_transformation=None, partitioning=None, order=None):
        """
        2n+1 transition moments for a `wigner_2n1` run, in the layout of `_transition_moments`:
        each order holds the trial term and the two Lagrangian corrections
        (see `WignerPropertySeries`), deperturbed and, with resonances, rotated.
        """
        logger = self.logger
        if partitioning is None:
            partitioning = self.dipole_partitioning
        elif not isinstance(partitioning, self.DipolePartitioningMethod):
            partitioning = self.DipolePartitioningMethod(partitioning)
        space = self.corrs.coupled_states
        low_spec, up_spec = self._wigner_specs(
            self.initial_state_indices if lower_states is None else lower_states,
            tuple(range(space.nstates)) if excited_states is None else excited_states
        )
        with logger.block(tag="Calculating intensities (2n+1 rule):", printoptions={'linewidth': int(1e8)}):
            logger.log_print(["lower/upper states: {l}/{u}", "orders: {o} (wavefunctions through {n})",
                              "dipole partitioning: {p}"],
                             l=len(low_spec), u=len(up_spec), o=order - 1,
                             n=self.wigner_context['wavefunction_order'], p=partitioning.value)
            operator_orders = self._wigner_operator_orders(mu, order, partitioning)
            terms, ops = self._wigner_contract(operator_orders, low_spec, up_spec, order, axes=3)
            components = [[[terms[q][t, a] for t in range(3)] for a in range(3)] for q in range(order)]
            rotate = self._wigner_rotation(degenerate_transformation, low_spec, up_spec)
            components_deg = None if rotate is None else [[[rotate(t) for t in axis] for axis in comp] for comp in components]
            tmom = self._compute_tmom_to_order(components, order - 1)
            tmom_deg = None if components_deg is None else self._compute_tmom_to_order(components_deg, order - 1)
        with self.results:
            if components_deg is not None:
                self.results["transition_moments"] = components_deg
                self.results["nondegenerate_transition_moments"] = components
            else:
                self.results["transition_moments"] = components
        return [(tmom, components), (tmom_deg, components_deg), ops, (None, None)]

    def _wigner_operator_corrections(self, operator, lower_states=None, excited_states=None,
                                     degenerate_transformation=None, order=None):
        """2n+1 corrections of a general operator expansion (degree k at order k), in the layout of `_operator_corrections`."""
        logger = self.logger
        space = self.corrs.coupled_states
        low_spec, up_spec = self._wigner_specs(
            self.initial_state_indices if lower_states is None else lower_states,
            tuple(range(space.nstates)) if excited_states is None else excited_states
        )
        orders = []
        for i in range(order):
            coeffs = 0 if (self._is_zero(operator) or len(operator) <= i or self._is_zero(operator[i])) else operator[i]
            orders.append([] if self._is_zero(coeffs) else [self.get_Mi(i, coeffs, base_sym="O")])
        with logger.block(tag="Calculating operator corrections (2n+1 rule):", printoptions={'linewidth': int(1e8)}):
            terms, ops = self._wigner_contract(orders, low_spec, up_spec, order, axes=None)
            components = [[terms[q][t, 0] for t in range(3)] for q in range(order)]
            rotate = self._wigner_rotation(degenerate_transformation, low_spec, up_spec)
            components_deg = None if rotate is None else [[rotate(t) for t in comp] for comp in components]
            val = self._compute_corr_to_order(components, order - 1)
            val_deg = None if components_deg is None else self._compute_corr_to_order(components_deg, order - 1)
        return [(val, components), (val_deg, components_deg), ops[0], (None, None)]
    # endregion

    def _operator_representation(self,
                                 ders,
                                 M,
                                 space,
                                 bra_spaces,
                                 ket_spaces,
                                 order,
                                 rep_inds,
                                 base_sym="O"
                                 ):

        def get_states(m, k):
            return self._get_rep_states(m, k, order, ket_spaces, bra_spaces)

        if (
            isinstance(ders, (np.ndarray, SparseArray)) and ders.shape == (M, M)
            or self._is_zero(ders)
        ): # we were passed representations to reuse
            terms = ders
        else:

            coeffs = []
            n = self.corrs.states.ndim
            for i in range(order):
                if self._is_zero(ders):
                    coeffs.append(0)#np.zeros((n,) * i))
                else:
                    if len(ders) <= i or self._is_zero(ders[i]):
                        coeffs.append(0)#np.zeros((n,) * i))
                    else:
                        coeffs.append(ders[i])

            reps = []
            for i, mu in enumerate(coeffs):
                if self._is_zero(mu):
                    reps.append(mu)
                else:
                    m = self.get_Mi(i, mu, base_sym=base_sym)
                    inds = get_states(m, i)

                    if i >= len(rep_inds):
                        for d in range(i-len(rep_inds) + 1):
                            rep_inds.append(None)
                    rep_inds[i] = inds
                    reps.append(m)

            terms = [None] * len(reps)
            tb = self.corrs.total_basis
            for i, h in enumerate(reps):
                if self._is_zero(h):
                    terms[i] = 0
                    continue

                m_pairs = rep_inds[i]
                if m_pairs is None:
                    raise ValueError("representation indices haven't filled enough to calculate {}".format(h))

                with self.logger.block(tag="building {}".format(h)):
                    start = time.time()
                    sub = h.get_representation_matrix(m_pairs, tb
                                                      , zero_element_warning=False # expect zeros in M(3)?
                                                      # , remove_duplicates=False
                                                      )
                    end = time.time()
                    self.logger.log_print('took {t:.3f}s...', t=end - start)
                # sub = generate_rep(h, m_pairs)
                terms[i] = sub

        return terms

    # @profile
    def _operator_corrections(self,
        operator,
        correction_terms=None,
        lower_states=None,
        excited_states=None,
        degenerate_transformation=None,
        order=None
        ):
        """
        Calculates operator corrections between the wavefunctions stored.

        :param operator: operator components (1st, 2nd, 3rd derivatives in normal modes)
        :type operator: Iterable[np.ndarray]
        :return:
        :rtype:
        """

        if order is None:
            exp_order = None if 'expansion_order' not in self.expansion_options else self.expansion_options['expansion_order']
            if exp_order is None:
                exp_order = self.order
            elif isinstance(exp_order, int):
                exp_order = exp_order + 1
            else:
                if 'default' in exp_order:
                    exp_order = exp_order['default'] + 1
                else:
                    exp_order = self.order
            if self.wigner_context is not None:
                order = min([exp_order, self.order])
            else:
                order = min([exp_order, self.order, len(self.corrs.wfn_corrections)])
        if self.wigner_context is not None:
            return self._wigner_operator_corrections(
                operator,
                lower_states=lower_states,
                excited_states=excited_states,
                degenerate_transformation=degenerate_transformation,
                order=order
            )

        logger = self.logger
        with logger.block(tag="Calculating operator corrections:", printoptions={'linewidth': int(1e8)}):

            space = self.corrs.coupled_states
            # store this for handling the degenerate_transformation
            lower_states_input = self.initial_state_indices if lower_states is None else lower_states
            upper_states_input = tuple(range(space.nstates)) if excited_states is None else excited_states

            if lower_states is None:
                low_spec = self.initial_state_indices
            else:
                if isinstance(lower_states, (int, np.integer)):
                    lower_states = (lower_states,)
                low_spec = lower_states
            lower_states = space[(low_spec,)]

            if excited_states is None:
                up_spec = tuple(range(space.nstates))
                excited_states = space
            else:
                if isinstance(excited_states, (int, np.integer)):
                    excited_states = (excited_states,)
                up_spec = excited_states
                excited_states = space[(up_spec,)]

            bra_spaces = lower_states  # if isinstance(lower_states, BasisStateSpace) else lower_states.to_single().take_unique()
            ket_spaces = excited_states  # if isinstance(excited_states, BasisStateSpace) else excited_states.to_single().take_unique()

            # M = len(space.indices)
            logger.log_print(
                [
                    "lower/upper states: {l}/{u}"
                ],
                l=len(low_spec),
                u=len(up_spec)
            )

            if correction_terms is None:

                with logger.block(tag='taking correction subspaces:'):
                    start = time.time()
                    logger.log_print('getting ground space...')
                    corr_terms_lower = [self.corrs.wfn_corrections[i][low_spec, :] for i in range(order)]
                    logger.log_print(
                        [
                            "highest-order space: {s}",
                        ],
                        s=corr_terms_lower[-1]
                    )

                    logger.log_print('getting excited space...')
                    corr_terms_upper = [self.corrs.wfn_corrections[i][up_spec, :].T for i in range(order)]
                    logger.log_print(
                        [
                            "highest-order space: {s}",
                        ],
                        s=corr_terms_upper[-1]
                    )

                    end = time.time()
                    logger.log_print(
                        [
                            "took {t:.3f}s..."
                        ],

                        t=end - start
                    )
            else:
                corr_terms_lower, corr_terms_upper = correction_terms

            rep_inds = [None] * 4
            M = self.corrs.wfn_corrections[0].shape[1]
            total_space = self.corrs.total_basis
            components = np.zeros((order,)).tolist()  # x, y, and z components of the 0th, 1st, and 2nd order stuff

            # raise Exception(corr_terms[1], corr_terms_lower[1], corr_terms_upper[1], low_spec, len(low_spec), len(up_spec))

            terms = self._operator_representation(
                operator,
                M,
                total_space,
                bra_spaces,
                ket_spaces,
                order,
                rep_inds,
                base_sym="O"
            )

            # raise Exception("...")
            # logger.log_print(
            #     [
            #         "took {t:.3f}s..."
            #     ],
            #     t=end-start
            # )

            # raise Exception(mu_terms)
            if degenerate_transformation is None:
                degenerate_transformation = self.corrs.degenerate_transf
            if degenerate_transformation is not None:
                # raise  Exception("ugh")
                # degenerate_transformation = degenerate_transformation.T

                if len(lower_states_input) > 1:
                    deg_transf_lower = degenerate_transformation[np.ix_(lower_states_input, lower_states_input)]
                    if self.degenerate_transformation_layout == "column":
                        deg_transf_lower = deg_transf_lower.T
                else:
                    deg_transf_lower = None
                if len(upper_states_input) > 1:
                    if self.degenerate_transformation_layout == "column":
                        deg_transf_upper = degenerate_transformation[:, upper_states_input]
                    else:
                        deg_transf_upper = degenerate_transformation[upper_states_input, :].T
                else:
                    deg_transf_upper = None
            else:
                deg_transf_lower = deg_transf_upper = None

            if degenerate_transformation is not None:
                components_deg = np.zeros((order,)).tolist()  # x, y, and z components of the 0th, 1st, and 2nd order stuff
            else:
                components_deg = None

            corr_terms = self.corrs.wfn_corrections
            # define out reps based on partitioning style
            logger.log_print(
                [
                    "non-zero terms: {nt}"
                ],
                nt=len(terms) - terms.count(0)
            )

            with logger.block(tag="calculating corrections..."):
                start = time.time()
                for q in range(order):  # total quanta
                    # logger.log_print("calculating corrections at order {q}...", q=q)
                    terms_depert = []
                    terms_deg = []
                    # should do this smarter
                    for i, j, k in ip.product(range(q + 1), range(q + 1), range(q + 1)):
                        if i + j + k == q:
                            if len(terms) <= k or len(corr_terms) <= i or len(corr_terms) <= j:
                                new = np.zeros((len(low_spec), len(up_spec)))
                                new_deg = new
                            else:
                                m = terms[k]
                                if isinstance(m, (int, float, np.integer, np.floating)) and m == 0:
                                    # to make it easy to zero stuff out
                                    new = np.zeros((len(lower_states_input), len(upper_states_input)))
                                    new_deg = new
                                else:
                                    c_lower = corr_terms_lower[i]
                                    c_upper = corr_terms_upper[j]
                                    num = c_lower.dot(m)
                                    new = num.dot(c_upper)
                                    if degenerate_transformation is not None:
                                        new_deg = new
                                        if deg_transf_lower is not None:
                                            new_deg = deg_transf_lower.dot(new_deg)
                                        if deg_transf_upper is not None:
                                            new_deg = new_deg.dot(deg_transf_upper)
                                    else:
                                        new_deg = None
                                if isinstance(new, SparseArray):
                                    new = new.asarray()
                                new = new.reshape((len(lower_states_input), len(upper_states_input)))
                            terms_depert.append(new)

                            if degenerate_transformation is not None:
                                if isinstance(new_deg, SparseArray):
                                    new_deg = new_deg.asarray()
                                new_deg = new_deg.reshape(
                                    (len(lower_states_input), len(upper_states_input)))
                                terms_deg.append(new_deg)
                            # raise Exception(new.toarray())
                    # print(q, a)
                    components[q] = terms_depert
                    if degenerate_transformation is not None:
                        components[q] = terms_deg
                    end = time.time()
                    logger.log_print(
                        "took {t:.3f}s",
                        t=end - start
                    )

            # we calculate it explicitly like this up front in case we want to use it later since the shape
            # can be a bit confusing ([0-order, 1-ord, 2-ord], [x, y, z])
            val = self._compute_corr_to_order(components, order - 1)

            if degenerate_transformation is not None:
                val_deg = self._compute_corr_to_order(components_deg, order - 1)
            else:
                val_deg = None

        return [
            (val, components),
            (val_deg, components_deg),
            terms,
            (corr_terms_lower, corr_terms_upper)
        ]

    @classmethod
    def _compute_corr_to_order(cls, components, order):
        # we calculate it explicitly like this up front in case we want to use it later since the shape
        # can be a bit confusing ([0-order, 1-ord, 2-ord], [x, y, z])
        return sum(
                sum(ip.chain(components[i]))
                    if not isinstance(components[i], (float, int, np.floating, np.integer)) else
                components[i]
                for i in range(order+1)  # correction order
            )



    class TermHolder(tuple):
        """symbolic wrapper on Tuple so we can know that we've canonicalized some term"""
    @cascading_property
    def dipole_terms(self):
        if self._dipole_terms is None:
            if 'dipole_terms' in self.expansion_options:
                self._dipole_terms = self.TermHolder(self.expansion_options['dipole_terms'])
            else:
                self._dipole_terms = self.TermHolder(
                    DipoleTerms(self.mol, modes=self.modes,
                                mode_selection=self.mode_selection,
                                mode_transformation=self.mode_transformation,
                                full_surface_mode_selection=self.full_surface_mode_selection,
                                **ParameterManager(self.expansion_options).filter(DipoleTerms)
                                ).get_terms()
                )
        elif not isinstance(self._dipole_terms, self.TermHolder):
            self._dipole_terms = self.TermHolder(
                DipoleTerms(self.mol, modes=self.modes,
                            mode_selection=self.mode_selection,
                            mode_transformation=self.mode_transformation,
                            full_surface_mode_selection=self.full_surface_mode_selection,
                            dipole_derivatives=self._dipole_terms,
                            **ParameterManager(self.expansion_options).filter(DipoleTerms)
                            ).get_terms()
            )
        # print([x for x in self._dipole_terms])
        return self._dipole_terms

    @dipole_terms.setter
    def dipole_terms(self, v):
        self._dipole_terms = v

    class DipolePartitioningMethod(enum.Enum):
        Standard="standard"
        Intuitive="intuitive"

    def _clear_transition_moment_values(self):
        # the loaded correction terms are reused; only the moments themselves depend on the partitioning
        if self._tm_dat is not None:
            self._tm_dat[0] = None

    # transition moments are cached in `_tm_dat`: new dipole terms reset all of it, a new partitioning method just the moments
    cascade_dependencies = {
        'transition_moment_data': dict(depends_on=['dipole_terms'], reset='_tm_dat'),
        'transition_moment_values': dict(depends_on=['dipole_partitioning'], reset=_clear_transition_moment_values)
    }

    @cascading_property(always=False)
    def dipole_partitioning(self):
        return self._dipole_partitioning

    @dipole_partitioning.setter
    def dipole_partitioning(self, p):
        self._dipole_partitioning = self.DipolePartitioningMethod(p)

    def _load_tm_dat(self):
        if self._tm_dat is None:
            self._tm_dat = self._transition_moments(*self.dipole_terms)
        elif self._tm_dat[0] is None:
            self._tm_dat = self._transition_moments(*self.dipole_terms, correction_terms=self._tm_dat[3])

    @property
    def transition_moments(self):
        """
        Computes the transition moments between wavefunctions stored in the object

        :return:
        :rtype:
        """

        self._load_tm_dat()
        if self._tm_dat[1][0] is not None:
            return self._tm_dat[1][0]
        else:
            return self._tm_dat[0][0]

    @property
    def deperturbed_transition_moments(self):
        """
        Computes the transition moments between wavefunctions stored in the object

        :return:
        :rtype:
        """

        self._load_tm_dat()
        return self._tm_dat[0][0]

    @property
    def transition_moment_corrections(self):
        """
        Computes the transition moment corrections between wavefunctions stored in the object

        :return:
        :rtype:
        """

        self._load_tm_dat()
        if self._tm_dat[1][0] is not None:
            return self._tm_dat[1][1]
        else:
            return self._tm_dat[0][1]

    @property
    def deperturbed_transition_moment_corrections(self):
        """
        Computes the transition moment corrections between wavefunctions stored in the object

        :return:
        :rtype:
        """

        self._load_tm_dat()
        return self._tm_dat[0][1]

    @property
    def oscillator_strengths(self):
        """
        Computes the oscillator strengths for transitions from the ground state to the other states

        :return:
        :rtype:
        """

        tms = self.transition_moments
        return self._oscillator_strengths(tms)

    @property
    def deperturbed_oscillator_strengths(self):
        """
        Computes the oscillator strengths for transitions from the ground state to the other states

        :return:
        :rtype:
        """

        tms = self.deperturbed_transition_moments
        return self._oscillator_strengths(tms)

    def oscillator_strengths_to_order(self, order):
        """

        :param tms:
        :type tms:
        :return:
        :rtype:
        """

        return self._oscillator_strengths(self._compute_tmom_to_order(
            self.transition_moment_corrections,
            order
        ))

    def deperturbed_oscillator_strengths_to_order(self, order):
        """

        :param tms:
        :type tms:
        :return:
        :rtype:
        """

        return self._oscillator_strengths(self._compute_tmom_to_order(
            self.deperturbed_transition_moment_corrections,
            order
        ))

    def _oscillator_strengths(self, tms):

        res = {}
        for n,idx in enumerate(self.initial_state_indices):
            gs_tms = np.array([tms[i][n] for i in range(3)]).T
            osc = np.linalg.norm(gs_tms, axis=1) ** 2
            res[idx] = osc
        if self.initial_states is None:
            res = res[0]
        return res

    @property
    def intensities(self):
        """
        Computes the intensities for transitions from the ground state to the other states

        :return:
        :rtype:
        """

        freqs, ints = self._intensities(self.oscillator_strengths)
        with self.results: # TODO: this really isn't the right place for this...
            self.results['spectrum'] = {"state_{}".format(i):(f,ints[i]) for i,f in freqs.items()}

        return ints

    @property
    def deperturbed_intensities(self):
        """
        Computes the intensities for transitions from the ground state to the other states

        :return:
        :rtype:
        """
        return self._dep_intensities(self.deperturbed_oscillator_strengths)[1]

    def intensities_to_order(self, order, return_freqs=False):
        """
        Computes the intensities for transitions from the ground state to the other states

        :return:
        :rtype:
        """
        res = self._intensities(self.oscillator_strengths_to_order(order), energy_order=order)
        if not return_freqs:
            res = res[1]
        return res

    def deperturbed_intensities_to_order(self, order, return_freqs=False):
        """
        Computes the intensities for transitions from the ground state to the other states

        :return:
        :rtype:
        """
        res = self._dep_intensities(self.deperturbed_oscillator_strengths_to_order(order), energy_order=order)
        if not return_freqs:
            res = res[1]
        return res

    def _get_int(self, eng, oscs):
        units = UnitsData.convert("OscillatorStrength", "KilometersPerMole")
        if isinstance(oscs, dict):
            freqs = {}
            ints = {}
            for idx, o in oscs.items():
                freqs[idx] = eng - eng[idx]
                ints[idx] = units * freqs[idx] * o
        else:
            freqs = eng - eng[0]
            ints = units * freqs * oscs
        return freqs, ints
    def _dep_intensities(self, oscs, energy_order=None):
        if energy_order is None:
            eng = self.deperturbed_energies
        else:
            eng = self.energies_to_order(energy_order)

        freqs, ints = self._get_int(eng, oscs)
        if self.initial_states is None:
            freqs = freqs[0]
            ints = ints[0]
        return freqs, ints

    def _intensities(self, oscs, energy_order=None):
        if energy_order is None:
            eng = self.energies
        elif self.degenerate_transformation is not None:
            raise NotImplementedError("degenerate transformation not yet included for energies_to_order...")
        else:
            eng = self.energies_to_order(energy_order)

        freqs, ints = self._get_int(eng, oscs)
        if self.initial_states is None:
            freqs = freqs[0]
            ints = ints[0]
        return freqs, ints

    @property
    def zero_order_intensities(self):
        """
        Computes the harmonic intensities for transitions from the ground state to the other states

        :return:
        :rtype:
        """
        freqs, ints = self.deperturbed_intensities_to_order(0, return_freqs=True)

        with self.results: #TODO: this is the wrong place for this
            self.results['zero_order_spectrum'] = {"state_{}".format(i):(f,ints[i]) for i,f in freqs.items()}

        return ints

    def prep_operator_terms(self, coeffs):
        needs_transform = None
        if isinstance(coeffs, dict):
            needs_transform = coeffs.get('transformed', None)
            coeffs = coeffs['expansion']
        coeffs = [
            x
                if isinstance(x, (int, np.integer, float, np.floating)) else
            float(x)
                if (isinstance(x, np.ndarray) and x.shape == ()) else
            np.asanyarray(x)
            for x in coeffs
        ]
        if needs_transform is None:
            needs_transform = any(
                isinstance(x, np.ndarray) and x.shape[-1] > self.corrs.states.ndim
                for x in coeffs
            )
        if needs_transform:
            const = coeffs[0]
            coeffs = OperatorTerms(self.mol, modes=self.modes, mode_selection=self.mode_selection,
                                   operator_derivatives=coeffs[1:],
                                   **ParameterManager(self.expansion_options).filter(OperatorTerms)
                                   ).get_terms()
            coeffs = [const] + coeffs
        return coeffs

    def operator_correction_data(self, operator_coeffs, order=None):
        if isinstance(operator_coeffs, dict):
            res = {}
            corr_terms = None
            for key, coeffs in operator_coeffs.items():
                coeffs = self.prep_operator_terms(coeffs)
                operator_dat = self._operator_corrections(
                    coeffs,
                    correction_terms=corr_terms,
                    order=order
                )
                corr_terms = operator_dat[3]
                res[key] = operator_dat
            return res
        else:
            return self._operator_corrections(
                operator_coeffs,
                order=order
            )

    def generate_intensity_breakdown(self, include_wavefunctions=True):
        """
        Generates a breakdown of the terms that contribute to the intensity
        Returns in a format that can be directly exported to JSON if desired.

        :return:
        :rtype:
        """
        if self.wigner_context is not None:
            raise NotImplementedError(
                "intensity breakdowns decompose <i|M(k)|j> terms with wavefunctions through every order; "
                "a wigner_2n1 run keeps them only through n (its moments use the 2n+1 rule), so rerun without wigner_2n1"
            )
        raise NotImplementedError("unmaintained")

        from collections import OrderedDict

        engs = self.energies
        freqs = engs - engs[0]
        terms = OrderedDict((
            ("frequencies", freqs.tolist()),
            ('axes', self.mol.inertial_axes.tolist()),
            ("states", self.corrs.states.excitations),
            ('breakdowns', OrderedDict())
        ))

        if include_wavefunctions:
            terms["wavefunctions"] = {
                "corrections": [x.toarray().tolist() for x in self.corrs.wfn_corrections],
                "coupled_states": self.corrs.total_basis.excitations
            }
        bds = terms['breakdowns']

        # dts = self.dipole_terms

        dipole_breakdowns = OrderedDict((
            ("Full",      (True, True, True, True)),
            ("Constant",  (True, False, False, False)),
            ("Linear",    (False, True, False, False)),
            ("Quadratic", (False, False, True, False)),
            ("Cubic",     (False, False, False, True)),
            ("Order0",    (True, True, False, False)),
            ("Order1",    (True, True, True, False))
            # ("Order2",  (True, True, True, True)),
        ))

        # wfn_terms.append(freqs.tolist())
        for key in dipole_breakdowns:
            if self.logger is not None:
                self.logger.log_print(
                    "-" * 50 + "{k} {m}" + "-" * 50,
                    k=key,
                    m=self.dipole_partitioning.value,
                    padding="",
                    newline=" "
                )
            if key == "Full":
                # gotta come first
                ints = self.intensities
            else:
                mu_reps = self._tm_dat[2]
                dts = dipole_breakdowns[key]
                new_mu = [
                    [ m[i] if d and len(m) > i else 0 for i, d in enumerate(dts)]
                    for m in mu_reps # x/y/z
                ]
                tms = self._transition_moments(*new_mu)
                oscs = self._oscillator_strengths(tms[0])
                freqs, ints = self._intensities(oscs)

            full_corrs = self.transition_moment_corrections
            corrs_keys = [y for x in ip.chain(
                [(i, j, k) for i, j, k in ip.product(range(q + 1), range(q + 1), range(q + 1)) if i + j + k == q]
                for q in range(len(full_corrs))
            ) for y in x]

            full_corrs = np.concatenate([np.array(x) for x in full_corrs], axis=1)
            # transpose so we have x-y-z as outermost dimension and correction as innermost
            full_corrs = full_corrs.transpose((0, 2, 3, 1)).tolist()

            bds[key] = OrderedDict((
                ("intensities", ints),
                ("corrections", {
                    "keys": corrs_keys,
                    "values": OrderedDict(zip(['X', 'Y', 'Z'], full_corrs))
                })
            ))

        return terms

    @classmethod
    def write_CSV_breakdown(cls, file, intensity_breakdown, padding=None):
        """
        Writes an intensity breakdown to a CSV by annoyingly flattening all the arrays

        :param file:
        :type file:
        :param intensity_breakdown:
        :type intensity_breakdown:
        :return:
        :rtype:
        """
        raise NotImplementedError("unmaintained")

        import csv

        h2w = UnitsData.convert("Hartrees", "Wavenumbers")

        if padding is None:
            padding = []
        else:
            padding = list(padding)

        if isinstance(file, str):
            with open(file, "w+") as fp:
                cls.write_CSV_breakdown(fp, intensity_breakdown)
        else:
            writer = csv.writer(file)
            # write header
            ib = intensity_breakdown
            bds = ib['breakdowns']
            keys = ['State', 'Freq.'] + list(bds.keys())
            writer.writerows([padding + keys])

            # write main intensity table
            states = ib['states']
            freqs = h2w * np.array(ib['frequencies'])
            intensity_table = []
            for i, s in enumerate(states):
                f = freqs[i]
                ints = [b['intensities'][i] for b in bds.values()]
                intensity_table.append([s, f] + ints)
            writer.writerows([padding + x for x in intensity_table])

            for k, b in bds.items():
                corr_block = [[k]]
                corrs = b['corrections']
                corr_keys = ["<gs^({0})|mu^({2})|es^({1})>".format(*lab) for lab in corrs['keys']]
                for ax, vals in corrs['values'].items():
                    corr_block.append([ax])
                    corr_block.append([" "] + corr_keys)
                    for s, v in zip(states, vals[0]):
                        corr_block.append([s] + list(v))
                writer.writerows([padding + x for x in corr_block])

            if 'wavefunctions' in ib:

                coupled_state_blocks = [["Wavefunction Corrections"]]
                wfn_corrs = np.array(ib['wavefunctions']["corrections"])
                coupled_states = ib['wavefunctions']["coupled_states"]

                cs_keys = list(coupled_states)
                for corr_block, state in zip(wfn_corrs.transpose((1, 0, 2)), states):
                    coupled_state_blocks.append([state] + cs_keys)
                    for i, b in enumerate(corr_block):
                        coupled_state_blocks.append(["|n^({})>".format(i)] + list(b))

                writer.writerows([padding + x for x in coupled_state_blocks])

    @staticmethod
    def _format_state_labels(states, state_formatting='quanta'):
        """Return padded state labels and their column width, including a trailing gap.

        Compact columns fit both the State header and the longest analytic label.
        Vector mode retains the original per-mode spacing.
        """
        if str_is(state_formatting, 'vector'):
            labels = [('{:<1.0f} ' * len(s)).format(*s) for s in states]
            n_modes = len(states[0]) if len(states) else (states.shape[-1] if np.ndim(states) > 1 else 0)
            width = 2 * n_modes
        else:
            labels = [StateMaker.parse_state(s) for s in states]
            width = max([len('State')] + [len(s) for s in labels]) + 1
            labels = [s.ljust(width) for s in labels]
        return labels, width

    @classmethod
    def _format_energies_table(cls, gs, zpe, states, freqs, real_fmt='{:>12.5f}', state_formatting='quanta'):

        zpe = np.asanyarray(zpe)
        freqs = np.asanyarray(freqs)

        ncols = freqs.shape[1] if len(freqs.shape) > 0 else 1
        labels, padding = cls._format_state_labels([gs] + list(states), state_formatting)
        gs_label, state_labels = labels[0], labels[1:]
        num_digits = len(real_fmt.format(0))
        dash_fmt = '{:>' + str(num_digits) + "}"
        htag = "Harmonic"; hpad = (num_digits - len(htag))
        atag = "Anharmonic"; apad = (num_digits - len(atag))
        bar = (
                (" " * hpad if hpad > 0 else "") + htag
                + " "
                + (" " * apad if apad > 0 else "") + atag
                )
        if zpe is not None:
            header = ["State" + " " * (padding - len("State")) + bar + " " + bar]
            header += [
                " " * padding
                + " " * (num_digits - 3) + "ZPE"
                + " " + " " * (num_digits - 3) + "ZPE"
                + " "
                + " " * (num_digits - 9) + "Frequency"
                + " " + " " * (num_digits - 9) + "Frequency"
            ]
            zpe_fmt = (real_fmt + " ") * ncols + (dash_fmt + " ") * ncols
            freq_fmt = (dash_fmt + " ") * ncols + (real_fmt + " ") * ncols
            lines = [
                        gs_label + zpe_fmt.format(*zpe, *["-"] * ncols)] + [
                        label + freq_fmt.format(*["-"] * ncols, *e)
                            for label, e in
                        zip(state_labels, freqs)
                    ]
        else:
            header = ["State" + " " * (padding - len("State")) + bar]
            header += [
                " " * padding
                + " " * (num_digits - 9) + "Frequency"
                + " " + " " * (num_digits - 9) + "Frequency"
            ]
            freq_fmt = ncols + (real_fmt + " ") * ncols
            lines = [
                label + freq_fmt.format(*e)
                    for label, e in
                zip(state_labels, freqs)
            ]

        return "\n".join([
            *header,
            *lines,
        ])

    def _format_group_energies_table(self, engs, states=None, zpe=None, freqs=None, real_fmt='{:>12.5f}', state_formatting='quanta'):

        if states is None:
            states = self.corrs.states.excitations

        h2w = UnitsData.convert("Hartrees", "Wavenumbers")

        res = {}

        harm_engs = self.zero_order_energies * h2w
        engs = engs * h2w

        if zpe is not None:
            if self.initial_states is not None:
                raise NotImplementedError("don't know with multiple initial states and a passed ZPE")
            return self._format_energies_table(
                [0]*states.shape[-1],
                zpe,
                states[1:],
                freqs,
                real_fmt=real_fmt,
                state_formatting=state_formatting
            )

        for init in self.initial_state_indices:
            subsel = np.concatenate([np.arange(init), np.arange(init+1, len(states))])

            # if zpe is None:# and np.all(states[0] == 0):
            zpe = [harm_engs[init], engs[init]]

            # if freqs is None:
            harm_freq = harm_engs[subsel] - harm_engs[init]
            anh_freqs = engs[subsel] - engs[init]
            freqs = np.column_stack([harm_freq, anh_freqs])

            res[init] = self._format_energies_table(
                states[init],
                zpe,
                states[subsel],
                freqs,
                real_fmt=real_fmt,
                state_formatting=state_formatting
            )

        if self.initial_states is None:
            res = res[0]
        else:
            max_line_len = max(len(l) for l in next(iter(res.values())).splitlines())
            sep = "\n"+("-"*max_line_len)+"\n"
            res = sep.join(res.values())

        return res

    def format_energies_table(self, states=None, zpe=None, freqs=None, real_fmt='{:>12.5f}', state_formatting='quanta'):
        return self._format_group_energies_table(
            self.energies,
            states=states,
            zpe=zpe,
            freqs=freqs,
            real_fmt=real_fmt,
            state_formatting=state_formatting
        )

    def format_deperturbed_energies_table(self, states=None, zpe=None, freqs=None, real_fmt='{:>12.5f}', state_formatting='quanta'):
        return self._format_group_energies_table(
            self.deperturbed_energies,
            states=states,
            zpe=zpe,
            freqs=freqs,
            real_fmt=real_fmt,
            state_formatting=state_formatting
        )

    def _property_term_keys(self, q):
        if self.wigner_context is not None:
            return ["{}({})".format(label, q) for label in self.wigner_term_labels]
        return ["<{i}|M({k})|{j}>".format(i=i, j=j, k=k)
                for i, j, k in ip.product(range(q + 1), range(q + 1), range(q + 1)) if i + j + k == q]

    def format_property_matrices(self, states, prop_corrs, real_fmt="{:>.8e}", padding_fmt='{:>16}', state_formatting='quanta'):

        labels, state_width = self._format_state_labels(states, state_formatting)
        vector_states = str_is(state_formatting, 'vector')
        # reshape data so it's one big matrix...
        order = len(prop_corrs)
        res = {}
        for n,idx in enumerate(self.initial_state_indices):

            term_keys = []
            terms = []

            for q in range(order):  # total quanta
                for pq in prop_corrs[q]:
                    # if len(pq) > 1:
                    #     raise NotImplementedError(
                    #         "don't know what to do when more than one starting state (got {})".format(
                    #             len(pq)
                    #         )
                    #     )
                    terms.append(pq[n])
                term_keys.extend(self._property_term_keys(q))

            # print(len(terms), [len(x) for x in terms])
            terms = np.array(terms).T

            nels = len(padding_fmt.format(real_fmt.format(0)))
            header_fmt = "{:<" + str(nels) + "}"
            header = " ".join(header_fmt.format(k) for k in term_keys)

            padding = state_width + 3 if vector_states else state_width
            header = "State" + " " * (padding - len("State")) + header

            n_terms = len(term_keys)
            prop_mat = header + "\n" + "\n".join(
                ("  " if vector_states else "") + label +
                " ".join(padding_fmt.format(real_fmt.format(ll)) for ll in l)
                for label, l in zip(labels, terms)
            )

            res[idx] = prop_mat

        if self.initial_states is None:
            res = res[0]
        else:
            _ = []
            for idx, mats in res.items():
                head = "Initial State: {}\n".format(labels[idx] if vector_states else labels[idx].rstrip())
                _.append(head + mats)
            max_line_len = max(len(l) for l in _[0].splitlines())
            sep = "\n"+("-"*max_line_len)+"\n"
            res = sep.join(_)

        return res

    def format_dipole_contribs_tables(self, state_formatting='quanta'):

        states = self.corrs.states.excitations
        corrs = self.transition_moment_corrections
        mats = []
        for a in range(3):
            prop = [x[a] for x in corrs]
            mats.append(self.format_property_matrices(states, prop, state_formatting=state_formatting))

        return mats

    def format_deperturbed_dipole_contribs_tables(self, state_formatting='quanta'):

        states = self.corrs.states.excitations
        corrs = self.deperturbed_transition_moment_corrections
        mats = []
        for a in range(3):
            prop = [x[a] for x in corrs]
            mats.append(self.format_property_matrices(states, prop, state_formatting=state_formatting))

        return mats

    def format_energy_corrections_table(self, real_fmt="{:>12.5f}", state_formatting='quanta'):

        h2w = UnitsData.convert("Hartrees", "Wavenumbers")
        states = self.corrs.states.excitations
        e_corrs = self.corrs.all_energy_corrs  # (state, order, term)
        if len(states) == 0:
            return "State"
        labels, _ = self._format_state_labels(states, state_formatting)
        # Different solver routes (and older checkpoints) can retain different
        # orders. Fix one column schema before formatting any state rows.
        orders = [k for k in range(1, max(map(len, e_corrs)))
                  if any(k < len(row) and row[k] is not None for row in e_corrs)]
        term_keys = ["<0|dH({j})|{i}>".format(j=k-i, i=i)
                     for k in orders for i in range(k)]
        # wigner_2n1 solves report orders n+1..2n+1 only as totals
        totals, extra = None, []
        if hasattr(self.corrs, 'wigner_blocks'):
            totals = np.asarray(self.corrs.energy_corrs)
            extra = [k for k in range(1, totals.shape[1])
                     if k not in orders and np.any(totals[:, k] != 0)]
            term_keys = term_keys + ["E({k}) total".format(k=k) for k in extra]
        rows = []
        for s, (label, corrections) in enumerate(zip(labels, e_corrs)):
            row = [label.rstrip()]
            for k in orders:
                values = corrections[k] if k < len(corrections) else None
                if values is None:
                    row.extend(["--"] * k)
                else:
                    values = np.asarray(values).reshape(-1)
                    if len(values) != k:
                        raise ValueError("expected {} energy terms at order {}, got {}".format(k, k, len(values)))
                    row.extend(real_fmt.format(h2w * value) for value in values)
            row.extend(real_fmt.format(h2w * totals[s, k]) for k in extra)
            rows.append(row)
        return TableFormatter(
            ["{}"] * (1 + len(term_keys)), headers=["State"] + term_keys,
            column_join=" ", separator_lines=0,
            column_alignments=["<"] + [">"] * len(term_keys),
            header_alignments=["<"] + ["^"] * len(term_keys)
        ).format(rows)

    def _format_intensities_table(self, states, freqs, ints, harm_freqs, harm_ints, real_fmt="{:>12.5f}", state_formatting='quanta'):
        # simple utility function pulled from the unit tests

        labels, state_width = self._format_state_labels(states, state_formatting)
        if str_is(state_formatting, 'vector'):
            labels = ['  ' + label + ' ' for label in labels]
            state_width += 3

        num_digits = len(real_fmt.format(0))
        ftag = "Frequency"; fpad = (num_digits - len(ftag))
        itag = "Intensity"; ipad = (num_digits - len(itag))
        bar = (
            (" " * fpad if fpad > 0 else "") + ftag
            + " "
            + (" " * ipad if ipad > 0 else "") + itag
        )

        spacer = "    "
        report = (
                    " " * state_width + " " * (num_digits - 2) + "Harmonic" +
                    " " * (num_digits - len("Harmonic")) + spacer
                    + " " * (num_digits - 2) + "Anharmonic\n"
                    + "State" + " " * (state_width - len("State")) + bar + spacer + bar + "\n"
                 ) + "\n".join(
            (
                (
                        "{}" + real_fmt + " " + real_fmt
                        + spacer
                        + real_fmt + " " + real_fmt
                ).format(label, hf, hi, f, i)
                for label, hf, hi, f, i in zip(labels, harm_freqs, harm_ints, freqs, ints)
            ))

        return report

    def _format_group_intensities_table(self, engs, ints, states=None, real_fmt='{:>12.5f}', state_formatting='quanta'):

        if states is None:
            states = self.corrs.states.excitations

        h2w = UnitsData.convert("Hartrees", "Wavenumbers")

        res = {}

        harm_engs = self.zero_order_energies * h2w
        engs = engs * h2w

        zints = self.zero_order_intensities

        for init_idx in self.initial_state_indices:
            subsel = np.concatenate([np.arange(init_idx), np.arange(init_idx+1, len(states))])

            harm_freqs = harm_engs[subsel] - harm_engs[init_idx]
            freqs = engs[subsel] - engs[init_idx]

            if isinstance(zints, dict):
                harm_ints = zints[init_idx][subsel]
            else:
                harm_ints = zints

            if isinstance(ints, dict):
                anh_ints = ints[init_idx][subsel]
            else:
                anh_ints = ints

            res[init_idx] = self._format_intensities_table(states[subsel], freqs, anh_ints, harm_freqs, harm_ints, real_fmt=real_fmt, state_formatting=state_formatting)
            # self._format_energies_table(
            #     states[init],
            #     zpe,
            #     states[subsel],
            #     freqs,
            #     real_fmt=real_fmt
            # )

        if self.initial_states is None:
            res = res[0]
        else:
            _ = []
            labels = self._format_state_labels(states, state_formatting)[0]
            for idx, mats in res.items():
                head = "Initial State: {}\n".format(labels[idx] if str_is(state_formatting, 'vector') else labels[idx].rstrip())
                _.append(head + mats)
            max_line_len = max(len(l) for l in _[0].splitlines())
            sep = "\n"+("-"*max_line_len)+"\n"
            res = sep.join(_)

        return res

    def format_intensities_table(self, real_fmt="{:>12.5f}", state_formatting='quanta'):
        return self._format_group_intensities_table(
            self.energies,
            self.intensities,
            states=self.corrs.states.excitations,
            real_fmt=real_fmt,
            state_formatting=state_formatting
        )

    def format_deperturbed_intensities_table(self, real_fmt="{:>12.5f}", state_formatting='quanta'):
        return self._format_group_intensities_table(
            self.deperturbed_energies,
            self.deperturbed_intensities,
            states=self.corrs.states.excitations,
            real_fmt=real_fmt,
            state_formatting=state_formatting
        )


    def _get_spectrum(self,
                     engs,
                      intensities
                     ):
        from ..Spectra import DiscreteSpectrum, MultiSpectrum

        # if states is None:
        states = self.corrs.states.excitations


        h2w = UnitsData.convert("Hartrees", "Wavenumbers")

        res = {}

        harm_engs = self.zero_order_energies * h2w
        engs = engs * h2w

        for init_idx in self.initial_state_indices:
            subsel = np.concatenate([np.arange(init_idx), np.arange(init_idx + 1, len(states))])

            freqs = engs[subsel] - engs[init_idx]

            if isinstance(intensities, dict):
                anh_ints = intensities[init_idx][subsel]
            else:
                anh_ints = intensities

            res[init_idx] = DiscreteSpectrum(freqs, anh_ints)

        return MultiSpectrum(list(res.values()))

    def get_spectrum(self):
        return self._get_spectrum(
            self.energies,
            self.intensities
        )
    def get_deperturbed_spectrum(self):
        return self._get_spectrum(
            self.deperturbed_energies,
            self.deperturbed_intensities
        )

    def _format_operator_table(self, states, val, zo_val, real_fmt="{:>12.5f}", state_formatting='quanta'):
        # simple utility function pulled from the unit tests

        labels, state_width = self._format_state_labels(states, state_formatting)
        if str_is(state_formatting, 'vector'):
            labels = ['  ' + label + ' ' for label in labels]
            state_width += 3

        num_digits = len(real_fmt.format(0))

        spacer = " "
        line_template = (
                "{}" + real_fmt
                + spacer
                + real_fmt
        )
        htag = "Harmonic"; hpad = (num_digits - len(htag))
        atag = "Anharmonic"; apad = (num_digits - len(atag))
        bar = (
                (" " * hpad if hpad > 0 else "") + htag
                + spacer
                + (" " * apad if apad > 0 else "") + atag
                )

        report = ["State" + " " * (state_width - len("State")) + bar]
        report = report + [
                line_template.format(label, hi, i)
                for label, hi, i in zip(labels, zo_val, val)
            ]
        report = "\n".join(report)

        return report

    def _format_group_operator_table(self, operator_data, states=None, real_fmt='{:>12.5f}', state_formatting='quanta'):

        if states is None:
            states = self.corrs.states.excitations

        res = {}

        for init_idx in self.initial_state_indices:
            zo_val = self._compute_corr_to_order(operator_data[0][1], 0)[init_idx]

            if self.degenerate_transformation is None:
                val = operator_data[0][0]
            else:
                val = operator_data[1][0]
            val = val[init_idx]

            res[init_idx] = self._format_operator_table(states, val, zo_val, real_fmt=real_fmt, state_formatting=state_formatting)
            # self._format_energies_table(
            #     states[init],
            #     zpe,
            #     states[subsel],
            #     freqs,
            #     real_fmt=real_fmt
            # )

        if self.initial_states is None:
            res = res[0]
        else:
            _ = []
            labels = self._format_state_labels(states, state_formatting)[0]
            for idx, mats in res.items():
                head = "Initial State: {}\n".format(labels[idx] if str_is(state_formatting, 'vector') else labels[idx].rstrip())
                _.append(head + mats)
            max_line_len = max(len(l) for l in _[0].splitlines())
            sep = "\n"+("-"*max_line_len)+"\n"
            res = sep.join(_)

        return res

    def format_operator_table(self, operators, real_fmt="{:>12.5f}", state_formatting='quanta'):

        if not isinstance(operators, dict):
            operators = {'Operator': operators}
        corr_data = self.operator_correction_data(operators)
        states = self.corrs.states.excitations

        res = []
        for k, dat in corr_data.items():
            res.append(
                "{sep} {k} {sep}\n{tab}".format(k=k,
                                                sep="=" * 50,
                                                tab=self._format_group_operator_table(
                                                    dat,
                                                    states=states,
                                                    real_fmt=real_fmt,
                                                    state_formatting=state_formatting
                                                ))
            )
        res = "\n".join(res)

        return res
