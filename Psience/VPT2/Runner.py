"""
A little package of utilities for setting up/running VPT jobs
"""
from __future__ import annotations


from McUtils.Parallelizers import Parallelizer
import numpy as np, sys, os, itertools, scipy, traceback as tb, math

from McUtils.Data import UnitsData, AtomData
from McUtils.Scaffolding import ParameterManager, Logger
from McUtils.Zachary import FiniteDifferenceDerivative
from McUtils.Extensions import ModuleLoader
import McUtils.Numputils as nput
import McUtils.Iterators as itut
from McUtils.Formatters import TableFormatter
import McUtils.Devutils as dev
import McUtils.Formatters as mfmt

from ..BasisReps import (
    BasisStateSpace, HarmonicOscillatorProductBasis, BasisStateSpaceFilter, PropertyCorrectionFilter, SelectionRuleStateSpace, StateMaker
)
from ..Molecools import Molecule
from ..Spectra import DiscreteSpectrum

from .DegeneracySpecs import DegeneracySpec, DegenerateMultiStateSpace
from .Hamiltonian import PerturbationTheoryHamiltonian
from .Solver import PerturbationTheorySolver
from .Terms import ExpansionTerms
from .Analytic import (PerturbationTheoryEvaluator, AnalyticPerturbationTheorySolver,
                       _log_evaluation_time, _timed_evaluation)
from .Corrections import AnalyticPerturbationTheoryCorrections

VPTStateMaker = StateMaker # alias

# --------------------------------------------------------------------------------------------- #
#  named runner defaults (formerly EvaluatorDefaults.py)
# Named runner defaults. Explicit settings always take precedence.
#
# The legacy profile selects supported legacy algorithms, not historical bugs.
# Derivative sub-options are resolved by ExpansionTerms from expansion_handling_mode.
# --------------------------------------------------------------------------------------------- #

_PROFILES = {
    'new': dict(
        expansion_handling_mode='new',
        use_block_recurrence=True,
        operator_contraction_method='direct',
        factorized_coriolis=True,
        state_space_storage='auto',
        correction_storage='auto',
        resonance_memory_constrained=True,
        strong_coupling_property_filter=True
    ),
    'old': dict(
        expansion_handling_mode='old',
        use_block_recurrence=False,
        operator_contraction_method='tensor',
        factorized_coriolis=False,
        state_space_storage='memory',
        correction_storage='dense',
        resonance_memory_constrained=False,
        strong_coupling_property_filter=False
    )
}


def resolve_evaluator_defaults(evaluator_defaults='new', options=None):
    """Return a fresh option map; None retains the selected profile's default."""
    if not isinstance(evaluator_defaults, str) or evaluator_defaults not in _PROFILES:
        raise ValueError("evaluator_defaults must be 'new' or 'old'")
    result = dict(_PROFILES[evaluator_defaults])
    if options is not None:
        result.update((key, value) for key, value in options.items()
                      if value is not None or key not in result)
    return result


__all__ = [
    "VPTRunner",
    "VPTSystem",
    "VPTStateSpace",
    "VPTStateMaker",
    "VPTHamiltonianOptions",
    "VPTRuntimeOptions",
    "VPTSolverOptions",
    "AnalyticVPTRunner"
]

__reload_hook__ = ["..BasisReps", "..Molecools", ".DegeneracySpecs", ".Hamiltonian", ".Solver", ".StateFilters", ".Analytic"]

class VPTSystem:
    """
    Provides a little helper for setting up the input
    system for a VPT job

    :details:
    When using functions of internal (Z-matrix/polyspherical) coordinates, a sample form of the conversion function is
    ```python
    def conv(r, t, f, **kwargs):
        '''
        Takes the bond lengths (`r`), angles `(t)` and dihedrals `(f)`,
        and returns new coordinates that are functions of these coordinates
        '''
        ... # convert the coordinates
        return np.array([r, t, f])
    ```
    and then the inverse function will take the output of `conv` and return the original Z-matrix/polyspherical coordinates.
    """

    __props__ = (
        "internals",
        "modes",
        "local_modes",
        "mode_selection",
        "mode_transformation",
        "full_surface_mode_selection",
        "potential_derivatives",
        "potential_function",
        "order",
        "dipole_derivatives",
        "dummy_atoms",
        "eckart_embed"
    )
    def __init__(self,
                 mol,
                 internals=None,
                 dummy_atoms=None,
                 modes=None,
                 local_modes=None,
                 mode_selection=None,
                 mode_transformation=None,
                 full_surface_mode_selection=None,
                 potential_derivatives=None,
                 potential_function=None,
                 order=2,
                 dipole_derivatives=None,
                 eckart_embed=False,
                 copy_mol=False
                 ):
        """
        :param mol: the molecule or system specification to use (doesn't really even need to be a molecule)
        :type mol: str | list | Molecule
        :param internals: the Z-matrix for the internal coordinates optionally with a specification of a `conversion` and `inverse`
        To supply a conversion function, provide a `dict` like so
        ```python
        {
            'zmatrix': [[atom1, bond1, angle1, dihed1], [atom2, bond2, angle2, dihed2], ...] or None,
            'conversion': 'a function to convert from Z-matrix coordinates to desired coordinates',
            'inverse': 'the inverse conversion'
        }
        ```
        :type internals: list | dict
        :param modes: the normal modes to use if not already supplied by the Molecule
        :type modes: MolecularVibrations|dict
        :param potential_derivatives: the derivatives of the potential to use for expansions
        :type potential_derivatives: Iterable[np.ndarray]
        :param dipole_derivatives: the set of dipole derivatives to use for expansions
        :type dipole_derivatives: Iterable[np.ndarray]
        """
        if not isinstance(mol, Molecule):
            mol = Molecule.construct(mol)
        elif copy_mol:
            mol = mol.copy()

        if internals is not None:
            if dummy_atoms is not None:
                dummy_specs = []
                for where, coord_spec in dummy_atoms:
                    if any(isinstance(x, (float, np.floating)) for x in coord_spec):
                        pos = coord_spec
                    else:
                        ref_1, ref_2, ref_3 = coord_spec
                        a = mol.coords[ref_1] - mol.coords[ref_2]
                        b = mol.coords[ref_3] - mol.coords[ref_2]
                        c = np.cross(a, b)
                        pos = mol.coords[ref_2] + 2 * c / np.linalg.norm(c)
                    dummy_specs.append([where, pos])
                mol = mol.insert_atoms(["X"]*len(dummy_atoms), [d[1] for d in dummy_specs], [d[0] for d in dummy_specs])
            mol.internals = internals
        self.mol = mol

        self.full_surface_mode_selection = full_surface_mode_selection
        if potential_derivatives is not None:
            self.mol.potential_derivatives = potential_derivatives
        elif potential_function is not None:
            self.get_potential_derivatives(potential_function, order=order)
        if dipole_derivatives is not None:
            _ = list(dipole_derivatives[:1])
            for n,w in enumerate(dipole_derivatives[1:]):
                w = np.asanyarray(w)
                if w.shape == (3,):
                    if np.allclose(w, [0, 0, 0]):
                        pd = self.mol.potential_derivatives
                        w = np.zeros((pd[0].shape[0],)*(n+1)+(3,), dtype=float)
                    else:
                        raise ValueError("shape mismatch for dipole derivs")
                _.append(w)
            dipole_derivatives = _
            self.mol.dipole_derivatives = dipole_derivatives

        if local_modes is not None:
            if modes is not None:
                raise ValueError("can't handle having `local_modes` and `modes` passed")
            if hasattr(local_modes, 'items'):
                opts = local_modes.copy()
                local_modes = (opts.pop('matrix', None), opts.pop('inverse', None))
            elif len(local_modes) != 2:
                opts = {}
                local_modes = (local_modes, None)
            elif nput.is_numeric_array_like(local_modes):
                opts = {}
                local_modes = np.asanyarray(local_modes)
                if local_modes.ndim == 2:
                    local_modes = (local_modes, None)
            else:
                opts = {}
            modes = self.prep_local_modes(*local_modes, **opts)

            pot_ders = self.mol.potential_derivatives
            if pot_ders[2].shape[0] != pot_ders[1].shape[0]:
                RQ = modes['inverse'] @ self.mol.normal_modes.modes.basis.matrix
                # RQ = inverse@OHH.normal_modes.modes.basis.inverse.T
                pot_ders = list(pot_ders[:2]) + nput.tensor_reexpand(
                    [RQ],
                    pot_ders[2:],
                    order=2
                )
                self.mol.potential_derivatives = pot_ders

            dip_ders = self.mol.dipole_derivatives
            if dip_ders is not None and dip_ders[2].shape[0] != dip_ders[1].shape[0]:
                RQ = modes['inverse'] @ self.mol.normal_modes.modes.basis.matrix
                # RQ = inverse@OHH.normal_modes.modes.basis.inverse.T
                dip_ders = list(dip_ders[:2]) + nput.tensor_reexpand(
                    [RQ],
                    dip_ders[2:],
                    order=2
                )
                self.mol.dipole_derivatives = dip_ders

        self.use_local_modes = local_modes is not None
        if modes is not None:
            self.mol.normal_modes = modes
        self.mode_selection = mode_selection
        if mode_transformation is not None: #TODO: make consistent with imp in Hamiltonian
            if (
                    len(mode_transformation) == 2
                    and nput.is_array_like(mode_transformation[0])
            ):
                tf, inv = mode_transformation
                tf = np.asanyarray(tf)
                if tf.ndim == 2:
                    mode_transformation = (tf, np.asanyarray(inv))
                else:
                    mode_transformation = np.asanyarray(mode_transformation)
                    mode_transformation = (mode_transformation, mode_transformation.T)
            else:
                mode_transformation = np.asanyarray(mode_transformation)
                mode_transformation = (mode_transformation, mode_transformation.T)
        self.mode_transformation = mode_transformation

        if eckart_embed is True:
            self.mol = self.mol.get_embedded_molecule()
        else:
            if isinstance(eckart_embed, np.ndarray):
                ref = self.mol.copy()
                ref.coords = eckart_embed
                eckart_embed = ref
            if isinstance(eckart_embed, Molecule):
                self.mol = self.mol.get_embedded_molecule(eckart_embed)

    def prep_local_modes(self, dRdX, dXdR=None, sort_freqs=False):
        """
        **LLM Docstring**

        Build a set of "local mode" normal-mode data (frequencies, mode matrix, and its inverse) from a set of Cartesian-to-internal Jacobians, by rescaling the force-constant and G-matrix diagonals into a locally-diagonal (Duschinsky-like) basis.

        :param dRdX: the internals-by-Cartesians Jacobian; used to derive `dXdR` if not given
        :type dRdX: np.ndarray | None
        :param dXdR: the Cartesians-by-internals Jacobian; derived from `dRdX` via pseudo-inverse if not given
        :type dXdR: np.ndarray | None
        :param sort_freqs: whether to sort the resulting modes by ascending frequency
        :type sort_freqs: bool
        :return: a dict with `'matrix'`, `'inverse'`, and `'freqs'` keys describing the local-mode basis
        :rtype: dict
        """
        if dXdR is None:
            dXdR = np.linalg.pinv(dRdX)
        elif dRdX is None:
            dRdX = np.linalg.pinv(dXdR)

        XR = dRdX
        RX = dXdR
        f0 = RX @ self.mol.potential_derivatives[1] @ RX.T
        gx = self.mol.get_gmatrix(use_internals=False)
        g0 = XR.T @ gx @ XR
        a = np.diag(np.power(np.diag(g0)/np.diag(f0), 1/4))
        ai = np.diag(np.power(np.diag(f0)/np.diag(g0), 1/4))
        f_loc = a @ f0 @ a

        freqs = np.diag(f_loc)
        modes = XR @ ai @ np.diag(1 / np.sqrt(freqs))
        inverse = np.diag(np.sqrt(freqs)) @ a @ RX
        if sort_freqs:
            ord = np.argsort(freqs)
            freqs = freqs[ord,]
            modes = modes[:, ord]
            inverse = inverse[ord, :]

        return {
            'matrix':inverse.T,
            'inverse':modes.T,
            'freqs':freqs
        }

    @property
    def nmodes(self):
        """
        Provides the number of modes in the system

        :return:
        :rtype:
        """
        if self.mode_selection is not None:
            if isinstance(self.mode_selection, dict):
                mode_spec = self.mode_selection.get('derivatives', None)
                if mode_spec is None:
                    mode_spec = self.mode_selection.get('modes', None)
            else:
                mode_spec = self.mode_selection
            return len(mode_spec)
        elif self.mode_transformation is not None:
            return self.mode_transformation[0].shape[1]
        else:
            return len(self.mol.normal_modes.modes.freqs)

    def get_potential_derivatives(self, potential_function, order=2, **fd_opts):
        """
        Computes potential derivatives for the given function through finite difference

        :param potential_function:
        :type potential_function:
        :param order:
        :type order:
        :param fd_opts:
        :type fd_opts:
        :return:
        :rtype:
        """
        deriv_gen = FiniteDifferenceDerivative(potential_function,
                                               function_shape=((None, None), 0),
                                               stencil=5 + order,
                                               mesh_spacing=1e-3,
                                               **fd_opts
                                               ).derivatives(self.mol.coords)
        self.mol.potential_derivatives = deriv_gen.derivative_tensor(list(range(1, order+3)))

    @classmethod
    def from_harmonic_scan(cls, scan_array):
        """
        **LLM Docstring**

        Intended to build a `VPTSystem` from a harmonic potential-energy scan array. Not implemented.

        :param scan_array: the scan data to build the system from
        :type scan_array: object
        :return: never returns
        :rtype: VPTSystem
        :raises NotImplementedError: always
        """
        raise NotImplementedError("loading from a Harmonic scan needs to be implemented")

class VPTStateSpace:
    """
    Provides a helper to make it easier to set up the input
    state spaces/degenerate spaces to run the perturbation theory

    :details:

    There are multiple possible values for the `degeneracy_specs`.
    The simplest is to use the automatic approach, in which we supply a numeric type (`int`, `float`, etc.) to use as the `WFC` threshold.
    The next simplest is to explicitly supply the groups we want, like

    ```python
    [
        [ # the first resonant space
            state_1,
            state_2,
            state_3
        ],
        [ # the second
            state_5, state_11, ...
        ],
        ...
    ]
    ```

    We can also supply pairs of relations for determining resonances, like

    ```python
    [
        [state_1,  state_2], # A first relation
        [state_3,  state_4],  # another relation
        ...
    ]
    ```

    To allow for extra options, you can also supply a `dict`. If you wanted to have a different `wfc_threshold` and you wanted to do the secondary resonant space splitting step with a very large threshold, you could do that by supplying

    ```python
    {
        'wfc_threshold':.1,
        'energy_cutoff':1.0 # in Hartree
    }
    ```

    or you can explicitly add extra groups to the pairs of polyad rules by saying

    ```python
    {
        'polyads':[
                [state_1,  state_2], # A first relation
                [state_3,  state_4],  # another relation
                ...
            ],
        'extra_groups': [
            [ # the first resonant space
                state_a,
                state_b,
                state_c
            ],
            [ # the second
                state_d, state_e, ...
            ],
            ...
        ]
    }
    ```

    This also allows us to define more resonance handling strategies.

    The Martin Test is supported,
    ```python
    {
        'martin_threshold':.1/219465, #in Hartree
    }
    ```

    As are total quanta vectors/polyads
    ```python
    {
        'nT': [1, 1, 1, 0, 2, 2, 0] # e.g.
    }
    ```
    """

    __props__ = (
        "degeneracy_specs",
        "state_formatting",
    )
    def __init__(self,
                 states,
                 degeneracy_specs=None,
                 system=None,
                 frequencies=None,
                 evaluator=None,
                 state_formatting='quanta'
                 ):
        """
        :param states: A list of states or a number of quanta to target
        :type states: list | int
        :param degeneracy_specs: A specification of degeneracies, either as polyads, explicit groups of states, or parameters to a method. (see Details for more info)
        :type degeneracy_specs: 'auto' | list | dict
        """

        self.system = system
        self.state_formatting = state_formatting
        if not isinstance(states, BasisStateSpace):
            states = BasisStateSpace(
                HarmonicOscillatorProductBasis(len(states[0])),
                states
            )
        basis = states.basis

        self.states = states
        self.state_space = states
        self.state_list = states.excitations.tolist()


        self.degenerate_states = None
        self.degenerate_pairs = None

        if degeneracy_specs is None:
            degeneracy_specs = [degeneracy_specs]
        elif nput.is_atomic(degeneracy_specs) or isinstance(degeneracy_specs, dict):
            degeneracy_specs = [degeneracy_specs]
        elif not all(nput.is_atomic(d) or isinstance(d, dict) for d in degeneracy_specs):
            degeneracy_specs = [degeneracy_specs]

        self.degeneracy_specs = []

        new_states = []
        deg_state_blocks = []
        deg_pair_blocks = []
        all_states = np.asanyarray(self.state_list)
        for spec in degeneracy_specs:
            deg_spec, deg_states = self.build_degenerate_state_spaces(spec, states,
                                                                      evaluator=evaluator,
                                                                      system=system, freqs=frequencies)
            self.degeneracy_specs.append(deg_spec)

            if deg_states is not None:
                if isinstance(deg_states, BasisStateSpace):
                    new_states.append(deg_states.excitations)
                else:
                    new_states.extend(deg_states)
                    deg_state_blocks.extend(deg_states)
                    if deg_spec.application_order == 'pre':
                        deg_pair_blocks.append(
                            deg_spec.get_polyad_pairs(
                                # BasisStateSpace(self.states.basis, self.state_list),
                                groups=deg_states
                            )
                        )

        if all(ds is None for ds in self.degeneracy_specs):
            self.degeneracy_specs = None

        if len(new_states) > 0:
            all_states = np.concatenate([all_states] + new_states, axis=0)
            ustates, ord = np.unique(all_states, axis=0, return_index=True)
            ord = np.argsort(ord)
            all_states = ustates[ord,]
            self.states = BasisStateSpace(basis, all_states)
            self.state_list = all_states.tolist()

        if len(deg_state_blocks) == 0:
            self.degenerate_states = None
        else:
            self.degenerate_states = DegeneracySpec.merge_state_blocks(deg_state_blocks)

        if len(deg_pair_blocks) == 0:
            self.degenerate_pairs = None
        else:
            self.degenerate_pairs = np.unique(np.concatenate(deg_pair_blocks, axis=0), axis=0)

    @classmethod
    def from_system_and_spec(cls, system, spec, **opts):
        """
        **LLM Docstring**

        Build a `VPTStateSpace` from a system and a flexible state specification: passes an already-built `VPTStateSpace` through unchanged, dispatches a bare integer to `from_system_and_quanta` (states up to that many quanta), and otherwise treats `spec` as an explicit state list.

        :param system: the system (molecule/mode context) the states are defined relative to
        :type system: VPTSystem
        :param spec: the state specification: an existing `VPTStateSpace`, an integer quanta cutoff, or an explicit list of states
        :type spec: VPTStateSpace | int | Iterable
        :param opts: extra options forwarded to the constructor used
        :type opts: dict
        :return: the resolved state space
        :rtype: VPTStateSpace
        """
        if isinstance(spec, VPTStateSpace): return spec

        if nput.is_int(spec):
            return cls.from_system_and_quanta(system, spec, **opts)
        else:
            return cls(spec, system=system, **opts)

    @classmethod
    def from_system_and_quanta(cls, system, quanta, target_modes=None, only_target_modes=False, **opts):
        """
        Takes a system and a number of quanta and constructs a state space
        based on that

        :param system:
        :type system:
        :param quanta:
        :type quanta:
        :param opts: any of the options supported by
        :type opts:
        :return:
        :rtype:
        """
        n_modes = system.nmodes
        states = cls.get_state_list_from_quanta(
            quanta,
            n_modes,
            target_modes=target_modes,
            only_target_modes=only_target_modes
        )

        return cls(
            states,
            system=system,
            **opts
        )

    @classmethod
    def get_state_list_from_quanta(cls, n_quanta, n_modes, target_modes=None, only_target_modes=False):
        """
        Gets states up to `n_quanta` over `n_modes`

        :param n_quanta: the number of quanta to provide excitations for
        :type n_quanta: int | Iterable[int]
        :param n_modes: the number of modes in the system
        :type n_modes: int
        :param target_modes: modes that must be excited
        :type target_modes: Iterable[int]
        :param only_target_modes: whether or not to _only_ support excitations in the `target_modes`
        :type only_target_modes: bool
        :return:
        :rtype:
        """
        if nput.is_int(n_quanta):
            n_quanta = range(n_quanta+1)
        whee = [np.flip(x) for x in BasisStateSpace.from_quanta(
            HarmonicOscillatorProductBasis(n_modes),
            n_quanta
        ).excitations]
        if target_modes is not None:
            whee = [
                p for p in whee if sum(p) == 0 or any(p[i] > 0 for i in target_modes)
            ]
            if only_target_modes:
                whee = [p for p in whee if all(j in target_modes or x == 0 for j,x in enumerate(p))]
        return whee

    def build_degenerate_state_spaces(self, degeneracy_specs, states, system=None,
                                      evaluator=None,
                                      freqs=None) -> '(None|DegeneracySpec, None|list[np.ndarray])':
        """
        :param degeneracy_specs:
        :type degeneracy_specs:
        :return:
        :rtype:
        """

        spec = DegeneracySpec.from_spec(degeneracy_specs)
        if spec is None:
            return None, None
        if hasattr(spec, 'evaluator') and spec.evaluator is None:
            spec.evaluator = (evaluator.for_degeneracy_spec(spec)
                if callable(getattr(type(evaluator), "for_degeneracy_spec", None)) else evaluator)
        if not hasattr(spec, 'frequencies') or spec.frequencies is None:
            if freqs is None:
                freqs = system.mol.normal_modes.modes.freqs
            spec.frequencies = freqs
        if spec.application_order == "pre":
            state_formatting = getattr(self, 'state_formatting', 'quanta')
            group_filter = spec.get_degenerate_group_filter(
                evaluator=evaluator.eval if evaluator is not None else None
            )
            if hasattr(group_filter, 'items'):
                group_filter = dict(group_filter, state_formatting=state_formatting)
            new_states = DegenerateMultiStateSpace.from_spec(
                spec,
                states=states,
                evaluator=evaluator,
                # full_basis=self.full_basis,
                group_filter=group_filter,
                default_group_filter=PerturbationTheorySolver.filter_degenerate_group,
                state_formatting=state_formatting,
                log_groups=True
            )
            # uuh = [
            #     np.concatenate([[i], s.excitations], axis=0)
            #     for i, s in zip(new_states.representative_space.excitations, new_states.spaces)
            # ]
            # print([
            #     s.excitations
            #     for s in new_states.spaces
            # ])
            return spec, [
                s.excitations
                for s in new_states.spaces
            ]
        else:# hasattr(spec, 'prep_states'):
            return (spec, spec.prep_states(states))

        # elif isinstance(degeneracy_specs, dict):
        #     # dispatch on mode
        #     degeneracy_specs = degeneracy_specs.copy()
        #     if 'polyads' in degeneracy_specs:
        #         polyads = degeneracy_specs['polyads']
        #         del degeneracy_specs['polyads']
        #         return DegenerateMultiStateSpace.get_degenerate_polyad_space(
        #             self.state_list,
        #             polyads,
        #             **degeneracy_specs
        #         )
        #     else:
        #         NotImplementedError(
        #             "couldn't infer degenerate space construction mode from spec {}".format(degeneracy_specs)
        #         )
        # elif all(DegenerateMultiStateSpace._is_polyad_rule(d, n_modes) for d in degeneracy_specs):
        #     return DegenerateMultiStateSpace.get_degenerate_polyad_space(
        #         self.state_list,
        #         degeneracy_specs
        #     )
        # else:
        #     raise NotImplementedError("don't know what to do with degeneracy spec {}".format(degeneracy_specs))

    def filter_generator(self, target_property, order=2, initial_states=None, postfilters=None,
                         complete_resonance_property_spaces=True):
        """
        **LLM Docstring**

        Build a callable that produces a state-space filter for a given target property, by binding `target_property`/`order`/`initial_states`/`postfilters` and delegating each call to `get_state_space_filter`; used to supply `state_space_filter_generator`-style hooks that need to be re-evaluated against different candidate state sets.

        :param target_property: the property (e.g. `'intensities'`) the filter should be built for
        :type target_property: str
        :param order: the perturbation-theory order to build the filter for
        :type order: int
        :param initial_states: the initial states the filtered property is computed relative to
        :type initial_states: Iterable | None
        :param postfilters: extra post-transformation filters to apply
        :type postfilters: object | None
        :return: the constructed filter-generating function
        :rtype: callable
        """
        def planner_options(opts):
            # A solver can override the option on an already constructed runner.
            enabled = opts.pop('complete_resonance_property_spaces',
                               complete_resonance_property_spaces)
            opts['complete_resonance_property_spaces'] = enabled
            if enabled:
                opts.setdefault('degenerate_spaces', self.degenerate_states)
            else:
                opts.pop('degenerate_spaces', None)
            return opts

        def filter(states, **opts):
            """
            **LLM Docstring**

            Build the state-space filter for a given candidate set of states, using the target property/order/initial-states/postfilters captured from the enclosing `filter_generator` call.

            :param states: the candidate states to build the filter relative to
            :type states: object
            :param opts: extra options forwarded to `get_state_space_filter`
            :type opts: dict
            :return: the constructed state-space filter
            :rtype: BasisStateSpaceFilter
            """
            opts = planner_options(opts)
            return self.get_state_space_filter(states,
                                               initial_states=initial_states,
                                               target=target_property,
                                               order=order, postfilters=postfilters,
                                               **opts
                                               )
        filter.target_property = target_property
        filter.complete_resonance_property_spaces = complete_resonance_property_spaces
        filter._resonance_property_space_options = True
        filter.correction_filter = PropertyCorrectionFilter.from_property(
            self.states, initial_space=initial_states, order=order,
            target_property=target_property, degenerate_spaces=self.degenerate_states,
            complete_resonance_property_spaces=complete_resonance_property_spaces)
        filter.estimate_storage = lambda states, **opts: self.get_state_space_filter(
            states, initial_states=initial_states, target=target_property, order=order,
            postfilters=postfilters, estimate=True, **planner_options(opts))
        return filter
    def get_filter(self, target_property, order=2, initial_states=None, postfilters=None):
        """
        Obtains a state space filter for the given target property
        using the states we want to get corrections for

        :param target_property:
        :type target_property:
        :param order:
        :type order:
        :return:
        :rtype:
        """
        return self.get_state_space_filter(self.state_list,
                                           target=target_property,
                                           order=order,
                                           initial_states=initial_states,
                                           postfilters=postfilters
                                           )
    @classmethod
    def get_state_space_filter(cls, states, initial_states=None, n_modes=None, order=2, target='wavefunctions', postfilters=None, estimate=False, **opts):
        """
        Gets `state_space_filters` for the input `states` targeting some property

        :param states: the input states
        :type states:
        :param n_modes:
        :type n_modes: int
        :param target: the property to target, one of `('frequencies', 'intensities', 'wavefunctions')`
        :type target: str
        :return:
        :rtype:
        """

        if n_modes is None:
            if isinstance(states, BasisStateSpace):
                n_modes = states.ndim
            else:
                n_modes = len(states[0])

        # if order != 2:
        #     raise ValueError("state space filters currently only implemented at second order")
        build = (BasisStateSpaceFilter.estimate_property_storage if estimate
                 else BasisStateSpaceFilter.from_property_rules)
        if target == 'wavefunctions':
            if estimate:
                return build(
                    np.zeros((1,n_modes),dtype=int) if initial_states is None else initial_states,
                    states, [HarmonicOscillatorProductBasis(n_modes).selection_rules(*['x']*(i+2))
                             for i in range(1,order+1)], None, order=order, filtered=False)
            return (None if postfilters is None else
                    BasisStateSpaceFilter.from_postfilters(states,postfilters,order=order))
        elif target == 'intensities':
            return build(
                np.zeros((1,n_modes),dtype=int) if initial_states is None else initial_states,
                states,
                [
                    HarmonicOscillatorProductBasis(n_modes).selection_rules(*["x"]*i) for i in range(3, order+3)
                ],
                [
                    HarmonicOscillatorProductBasis(n_modes).selection_rules(*["x"]*i) for i in range(1, order+2)
                ],
                order=order,
                postfilters=postfilters,
                **opts
            )
        elif target == 'frequencies':
            # return {
            #     (1, 1): ([],),
            #     (2, 0): (None, [[0]])
            # }
            return build(
                np.zeros((1,n_modes),dtype=int) if initial_states is None else initial_states,
                states,
                [
                    HarmonicOscillatorProductBasis(n_modes).selection_rules(*["x"] * i) for i in range(3, order + 3)
                ],
                None,
                order=order,
                postfilters=postfilters, compact=opts.get('compact',False),
                complete_resonance_property_spaces=opts.get('complete_resonance_property_spaces',True),
                **({'degenerate_spaces':opts['degenerate_spaces']}
                   if opts.get('complete_resonance_property_spaces',True) and 'degenerate_spaces' in opts else {})
                # [
                #     # (),
                #     # (),
                #     # ()
                #     # HarmonicOscillatorProductBasis(n_modes).selection_rules("x"),
                #     # HarmonicOscillatorProductBasis(n_modes).selection_rules("x", "x"),
                #     # HarmonicOscillatorProductBasis(n_modes).selection_rules("x", "x", "x")
                # ]
            )

class VPTHamiltonianOptions:
    """
    Provides a helper to keep track of the levers available for
    setting up the Hamiltonian
    """

    __props__ = (
        "mode_selection",
        "mode_transformation",
        "local_mode_couplings",
        "local_mode_coupling_order",
        "full_surface_mode_selection",
        "include_potential",
        "include_gmatrix",
        "include_coriolis_coupling",
        "include_pseudopotential",
        "include_only_mode_couplings",
        "potential_terms",
        "kinetic_terms",
        "coriolis_terms",
        "pseudopotential_terms",
        "include_dipole",
        "dipole_terms",
        "dipole_derivatives",
        "undimensionalize_normal_modes",
        "use_numerical_jacobians",
        "eckart_embed_derivatives",
        "eckart_embed_planar_ref_tolerance",
        "strip_dummy_atoms",
        "strip_embedding_coordinates",
        "mixed_derivative_handling_mode",
        "mixed_derivative_warning_threshold",
        "mixed_derivative_handle_zeros",
        "rephase_modes",
        "backpropagate_internals",
        "direct_propagate_cartesians",
        "zero_mass_term",
        "use_internal_modes",
        "internal_fd_mesh_spacing",
        "internal_fd_stencil",
        "cartesian_fd_mesh_spacing",
        "cartesian_fd_stencil",
        "cartesian_analytic_deriv_order",
        "cartesian_by_internal_derivative_method",
        "internal_by_cartesian_order",
        "cartesian_by_internal_order",
        "expansion_handling_mode",
        "jacobian_warning_threshold",
        "check_input_force_constants",
        "hessian_tolerance",
        "grad_tolerance",
        "freq_tolerance",
        "g_derivative_threshold",
        "gmatrix_tolerance",
        'use_cartesian_kinetic_energy',
        'operator_coefficient_threshold',
        'imaginary_frequency_handling_mode'
    )

    def __init__(self,
                 mode_selection=None,
                 mode_transformation=None,
                 local_mode_couplings=None,
                 local_mode_coupling_order=None,
                 full_surface_mode_selection=None,
                 include_potential=None,
                 include_gmatrix=None,
                 include_coriolis_coupling=None,
                 include_pseudopotential=None,
                 include_only_mode_couplings=None,
                 potential_terms=None,
                 kinetic_terms=None,
                 coriolis_terms=None,
                 pseudopotential_terms=None,
                 include_dipole=None,
                 dipole_terms=None,
                 dipole_derivatives=None,
                 undimensionalize_normal_modes=None,
                 use_numerical_jacobians=None,
                 eckart_embed_derivatives=None,
                 eckart_embed_planar_ref_tolerance=None,
                 strip_dummy_atoms=None,
                 strip_embedding_coordinates=None,
                 mixed_derivative_handling_mode=None,
                 mixed_derivative_warning_threshold=None,
                 mixed_derivative_handle_zeros=None,
                 rephase_modes=None,
                 backpropagate_internals=None,
                 direct_propagate_cartesians=None,
                 zero_mass_term=None,
                 internal_fd_mesh_spacing=None,
                 internal_fd_stencil=None,
                 cartesian_fd_mesh_spacing=None,
                 cartesian_fd_stencil=None,
                 cartesian_analytic_deriv_order=None,
                 cartesian_by_internal_derivative_method=None,
                 internal_by_cartesian_order=None,
                 cartesian_by_internal_order=None,
                 expansion_handling_mode=None,
                 jacobian_warning_threshold=None,
                 check_input_force_constants=None,
                 hessian_tolerance=None,
                 grad_tolerance=None,
                 freq_tolerance=None,
                 g_derivative_threshold=None,
                 gmatrix_tolerance=None,
                 use_internal_modes=None,
                 use_cartesian_kinetic_energy=None,
                 operator_coefficient_threshold=None,
                 imaginary_frequency_handling_mode=None
                 ):
        """
        :param mode_selection: the set of the supplied normal modes to do perturbation theory on
        :type mode_selection: Iterable[int]|None
        :param include_coriolis_coupling: whether or not to include Coriolis coupling in Cartesian normal mode calculation
        :type include_coriolis_coupling: bool
        :param include_pseudopotential: whether or not to include the pseudopotential/Watson term
        :type include_pseudopotential: bool
        :param potential_terms: explicit values for the potential terms (e.g. from analytic models), should be a list of tensors starting with the Hessian with each axis of length `nmodes`
        :type potential_terms: Iterable[np.ndarray]
        :param kinetic_terms: explicit values for the kinetic terms (e.g. from analytic models), same format as for the potential
        :type kinetic_terms: Iterable[np.ndarray]
        :param coriolis_terms: explicit values for the Coriolis terms
        :type coriolis_terms: Iterable[np.ndarray]
        :param pseudopotential_terms: explicit values for the psuedopotential terms
        :type pseudopotential_terms: Iterable[np.ndarray]
        :param undimensionalize_normal_modes: whether or not to convert normal modes into dimensional coordinates
        :type undimensionalize_normal_modes: bool
        :param use_numerical_jacobians: whether or not to use numerical differentiation when getting coordinate transformations
        :type use_numerical_jacobians: bool
        :param eckart_embed_derivatives: whether or not to use Eckart embedding when getting Cartesian to internal transformations (needed for proper results)
        :type eckart_embed_derivatives: bool
        :param strip_dummy_atoms: whether or not to strip off dummy atoms when doing transformations
        :type strip_dummy_atoms: bool
        :param strip_embedding_coordinates: whether or not to strip off translation/rotation embedding coordinates when doing transformations
        :type strip_embedding_coordinates: bool
        :param mixed_derivative_handling_mode: how to handle differences between numerical/analytical mixed derivatives of potential/dipole terms
        :type mixed_derivative_handling_mode: bool
        :param backpropagate_internals: whether or not to do Cartesian coordinate calculations with values backpropagated from internals
        :type backpropagate_internals: bool
        :param internal_fd_mesh_spacing: mesh spacing for finite difference of Cartesian coordinates with internals
        :type internal_fd_mesh_spacing: float
        :param internal_fd_stencil: stencil for finite difference of Cartesian coordinates with internals
        :type internal_fd_stencil: int
        :param cartesian_fd_mesh_spacing: mesh spacing for finite difference of internal coordinates with respect to Cartesians
        :type cartesian_fd_mesh_spacing: float
        :param cartesian_fd_stencil: stencil for finite difference of internal coordinates with respect to Cartesians
        :type cartesian_fd_stencil: int
        :param cartesian_analytic_deriv_order: order of analytic derivatives to use for derivatives of internal coordinates with respect to Cartesians (supports `0` or `1`)
        :type cartesian_analytic_deriv_order: int
        :param jacobian_warning_threshold: the value at which to warn that the Jacobian is ill-conditions
        :type jacobian_warning_threshold: float
        :param check_input_force_constants: whether or not to check that the input force constants match the input frequencies
        :type check_input_force_constants: bool
        :param hessian_tolerance: the deviation to allow when transforming from Cartesian to internal Hessian
        :type hessian_tolerance: float
        :param grad_tolerance: the size of the norm of the gradient above which to print a warning
        :type grad_tolerance: float
        :param freq_tolerance: the deviation from the input frequencies to allow when transforming from Cartesians to internals
        :type freq_tolerance: float
        :param g_derivative_threshold: the size of the norm of any G-matrix derivative above which to print a warning
        :type g_derivative_threshold: float
        :param operator_coefficient_threshold: the minimum size of a coefficient to keep when evaluating representation terms
        :type operator_coefficient_threshold: float|None
        """
        all_opts = dict(
            mode_selection=mode_selection,
            mode_transformation=mode_transformation,
            local_mode_couplings=local_mode_couplings,
            local_mode_coupling_order=local_mode_coupling_order,
            full_surface_mode_selection=full_surface_mode_selection,
            include_potential=include_potential,
            include_gmatrix=include_gmatrix,
            include_coriolis_coupling=include_coriolis_coupling,
            include_pseudopotential=include_pseudopotential,
            include_only_mode_couplings=include_only_mode_couplings,
            potential_terms=potential_terms,
            kinetic_terms=kinetic_terms,
            coriolis_terms=coriolis_terms,
            pseudopotential_terms=pseudopotential_terms,
            include_dipole=include_dipole,
            dipole_terms=dipole_terms,
            dipole_derivatives=dipole_derivatives,
            undimensionalize=undimensionalize_normal_modes,
            numerical_jacobians=use_numerical_jacobians,
            use_internal_modes=use_internal_modes,
            eckart_embed_derivatives=eckart_embed_derivatives,
            eckart_embed_planar_ref_tolerance=eckart_embed_planar_ref_tolerance,
            strip_dummies=strip_dummy_atoms,
            strip_embedding=strip_embedding_coordinates,
            mixed_derivative_handling_mode=mixed_derivative_handling_mode,
            mixed_derivative_warning_threshold=mixed_derivative_warning_threshold,
            mixed_derivative_handle_zeros=mixed_derivative_handle_zeros,
            rephase_modes=rephase_modes,
            backpropagate_internals=backpropagate_internals,
            direct_propagate_cartesians=direct_propagate_cartesians,
            zero_mass_term=zero_mass_term,
            internal_fd_mesh_spacing=internal_fd_mesh_spacing,
            internal_fd_stencil=internal_fd_stencil,
            cartesian_fd_mesh_spacing=cartesian_fd_mesh_spacing,
            cartesian_fd_stencil=cartesian_fd_stencil,
            cartesian_analytic_deriv_order=cartesian_analytic_deriv_order,
            cartesian_by_internal_derivative_method=cartesian_by_internal_derivative_method,
            expansion_handling_mode=expansion_handling_mode,
            internal_by_cartesian_order=internal_by_cartesian_order,
            cartesian_by_internal_order=cartesian_by_internal_order,
            jacobian_warning_threshold=jacobian_warning_threshold,
            check_input_force_constants=check_input_force_constants,
            hessian_tolerance=hessian_tolerance,
            grad_tolerance=grad_tolerance,
            freq_tolerance=freq_tolerance,
            g_derivative_threshold=g_derivative_threshold,
            gmatrix_tolerance=gmatrix_tolerance,
            use_cartesian_kinetic_energy=use_cartesian_kinetic_energy,
            operator_coefficient_threshold=operator_coefficient_threshold,
            imaginary_frequency_handling_mode=imaginary_frequency_handling_mode
        )

        real_opts = {}
        for o, v in all_opts.items():
            if v is not None:
                real_opts[o] = v

        self.opts = real_opts

class VPTRuntimeOptions:
    """
    Provides a helper to keep track of the options available
    for configuring the way the code runs
    """

    __props__ = (
        "operator_chunk_size",
        "operator_contraction_method",
        "use_analytic_harmonic_diagonal",
        "factorized_coriolis",
        'matrix_element_threshold',
        "logger",
        "verbose",
        "state_formatting",
        "checkpoint",
        "results",
        "memory_constrained",
        "state_space_storage", "state_space_scratch", "hamiltonian_storage",
        "state_space_memory_limit", "state_space_block_size", "state_space_resident_bytes", "state_space_flush_buffer",
        "correction_storage", "correction_memory_limit", "correction_block_size", "correction_block_bytes",
        "correction_spill_directory", "correction_resident_bytes", "correction_spill_bytes", "correction_spill_segment_bytes",
        "resonance_memory_constrained", "resonance_block_size",
        "checkpoint_keys",
        "use_cached_representations",
        "use_cached_basis",
        "nondeg_hamiltonian_precision"
    )
    def __init__(self,
                 operator_chunk_size=None,
                 operator_contraction_method=None,
                 factorized_coriolis=None,
                 matrix_element_threshold=None,
                 nondeg_hamiltonian_precision=None,
                 logger=None,
                 verbose=None,
                 checkpoint=None,
                 results=None,
                 parallelizer=None,
                 memory_constrained=None,
                 state_space_storage=None,
                 state_space_memory_limit=None,
                 state_space_block_size=None,
                 state_space_resident_bytes=None,
                 state_space_scratch=None,
                 correction_storage=None,
                 correction_memory_limit=None,
                 correction_block_size=None,
                 correction_block_bytes=None,
                 correction_spill_directory=None,
                 correction_resident_bytes=None,
                 correction_spill_bytes=None,
                 correction_spill_segment_bytes=None,
                 resonance_memory_constrained=None,
                 resonance_block_size=None,
                 hamiltonian_storage=None,
                 checkpoint_keys=None,
                 use_cached_representations=None,
                 use_cached_basis=None,
                 use_analytic_harmonic_diagonal=None,
                 state_formatting=None,
                 state_space_flush_buffer=None
                 ):
        """
        :param operator_chunk_size: the number of representation matrix elements to calculate in at one time
        :type operator_chunk_size: int|None default:None
        :param use_analytic_harmonic_diagonal: enable the native harmonic quadratic
            diagonal shortcut (default True); False restores general contraction.
        :param matrix_element_threshold: the minimum size of matrix element to keep
        :type matrix_element_threshold: float|None default:None
        :param nondeg_hamiltonian_precision: the precision with which to print out elements in the degenerate coupling Hamiltonians in the log file
        :type nondeg_hamiltonian_precision: int
        :param logger: the `Logger` object to use when logging the status of the calculation (`True` means log normally)
        :type logger: str|Logger|bool|None default:None
        :param state_formatting: 'quanta' (default) for compact occupation labels in all
            matrix VPT diagnostics; 'vector' retains full excitation vectors
        :param results: the `Checkpointer` to write corrections out to
        :type results: str|Checkpointer|None default:None
        :param parallelizer: the `Parallelizer` to use for parallelizing the evaluation of matrix elements
        :type parallelizer: Parallelizer|None default:None
        :param memory_constrained: whether or not to attempt memory optimizations (`None` means attempt for >20D problems)
        :type memory_constrained: bool|None
        :param state_space_storage: 'auto' (default), 'memory', or 'external'; auto
            selects mapped state generation above the property-rule RAM estimate.
        :param state_space_memory_limit: estimated state-space RAM cutoff in bytes;
            default 5_000_000_000. None disables automatic switching.
        :param state_space_block_size: maximum generated pair block, default 65536.
        :param state_space_flush_buffer: optional MappedArrayFlushBuffer or a dict
            of its max_bytes/max_files settings for external-state intermediate
            merges. None keeps immediate flushes. Final mapped outputs always
            flush. Queue limits count file sizes, not process RAM or dirty pages.
        :param correction_storage: 'auto' (new preset), 'dense' (old preset), or
            'sparse', or 'compact' (adaptive rows, packed support and row-block matrices).
            Auto selects compact in memory-constrained mode; otherwise it selects
            dense or sparse according to the correction-memory budget.
        :param correction_memory_limit: dense collector switch point in bytes;
            defaults to the existing state_space_memory_limit. Explicit limits override this
            default. No scheduler-specific policy is introduced. This is not a cap
            on the recurrence, Hamiltonian, or final nonzero correction payload.
        :param correction_block_bytes: compact-mode block/workspace target in bytes,
            default 64 MiB; a single row can exceed it. Also guards explicit whole-array exports.
            This is not a total-RAM cap. Ignored by the unchanged dense/sparse paths.
        :param correction_spill_bytes: optional compact-row file capacity in bytes;
            None disables spill. The process RSS and shared scratch budget are separate.
        :param correction_resident_bytes: soft resident correction-payload target;
            defaults to correction_spill_bytes when spill is enabled. If the disk
            allowance is exhausted, subsequent rows remain resident.
        :param correction_spill_directory: temporary mapped-row directory;
            defaults to state_space_scratch or the configured system temporary directory.
        :param correction_spill_segment_bytes: adjustable mapped segment capacity;
            defaults to eight correction_block_bytes. One row may require a larger segment.
        :param correction_block_size: dense values scanned per sparse conversion
            block; defaults to state_space_block_size. No correction files written.
        :param checkpoint: the `Checkpointer` to write Hamiltonians and other bits out to
        :type checkpoint: str|Checkpointer|None default:None
        :param checkpoint_keys: which keys to save in the checkpoint
        :type checkpoint_keys: Iterable[str]|None
        :param use_cached_representations: whether other not to use Hamiltonian reps from the checkpoint
        :type use_cached_representations: bool
        :param use_cached_basis: whether other not to use bases from the checkpoint
        :type use_cached_basis: bool
        """
        ham_run_opts = dict(
            operator_chunk_size=operator_chunk_size,
            operator_contraction_method=operator_contraction_method,
            use_analytic_harmonic_diagonal=use_analytic_harmonic_diagonal,
            factorized_coriolis=factorized_coriolis,
            logger=logger,
            checkpoint=checkpoint,
            results=results,
            parallelizer=parallelizer,
            matrix_element_threshold=matrix_element_threshold
        )
        real_ham_opts = {}
        for o, v in ham_run_opts.items():
            if v is not None:
                real_ham_opts[o] = v
        self.ham_opts = real_ham_opts

        solver_run_opts = dict(
            state_formatting=state_formatting,
            # operator_chunk_size=operator_chunk_size,
            memory_constrained=memory_constrained,
            state_space_storage=state_space_storage,
            state_space_memory_limit=state_space_memory_limit,
            state_space_block_size=state_space_block_size,
            state_space_resident_bytes=state_space_resident_bytes,
            state_space_scratch=state_space_scratch,
            state_space_flush_buffer=state_space_flush_buffer,
            correction_storage=correction_storage,
            correction_memory_limit=correction_memory_limit,
            correction_block_size=correction_block_size,
            correction_block_bytes=correction_block_bytes,
            correction_spill_directory=correction_spill_directory,
            correction_resident_bytes=correction_resident_bytes,
            correction_spill_bytes=correction_spill_bytes,
            correction_spill_segment_bytes=correction_spill_segment_bytes,
            resonance_memory_constrained=resonance_memory_constrained,
            resonance_block_size=resonance_block_size,
            hamiltonian_storage=hamiltonian_storage,
            verbose=verbose,
            checkpoint_keys=checkpoint_keys,
            # results=results,
            use_cached_representations=use_cached_representations,
            use_cached_basis=use_cached_basis,
            nondeg_hamiltonian_precision=nondeg_hamiltonian_precision
        )
        real_solver_run_opts = {}
        for o, v in solver_run_opts.items():
            if v is not None:
                real_solver_run_opts[o] = v
        self.solver_opts = real_solver_run_opts

class VPTSolverOptions:
    """
    Provides a helper to keep track of the options available
    for configuring the way the perturbation theory is applied

    :details:
    The `basis_postfilters` have multiple possible values.
    Here are the currently supported cases

    ```python
    {
        'max_quanta': [2, -1, 1, -1, ...] # the max number of quanta allowed in a given mode in the basis (-1 means infinity)
    }
    ```

    - for excluding transitions

    ```python
    {
        'excluded_transitions': [[0, 0, 1, 0, ...], [1, 0, 0, 0, ...], ...] # a set of transitions that are forbidden on the input states
    }
    ```

    - for excluding based on a test

    ```python
    {
        'test': func # a function that takes the basis and tests if states should be allowed
    }
    ```
    """

    __props__ = (
        "order",
        "expansion_order",
        "coupled_states",
        "total_space",
        "flat_total_space",
        "state_space_iterations",
        "state_space_terms",
        "state_space_filters",
        "extended_state_space_filter_generator",
        "extended_state_space_postprocessor",
        "allow_post_PT_calc",
        "modify_degenerate_perturbations",
        "gaussian_resonance_handling",
        "ignore_odd_order_energies",
        "intermediate_normalization",
        "use_block_recurrence",
        "wigner_2n1",
        "wavefunction_workspace_bytes",
        "sparse_low_order_corrections",
        "evaluation_mode",
        "zero_element_warning",
        "degenerate_states",
        "zero_order_energy_corrections",
        "handle_strong_couplings",
        "project_new_state_resonances",
        "strong_coupling_property_filter",
        "complete_resonance_property_spaces",
        "strong_coupling_correction_filter",
        # "strong_coupling_test_modes",
        # "strong_couplings_state_filter",
        # "strongly_coupled_group_filter",
        # "extend_strong_coupling_spaces",
        # "strong_coupling_zero_order_energy_cutoff",
        "low_frequency_mode_cutoff",
        "check_overlap"
    )
    def __init__(self,
                 order=2,
                 expansion_order=None,
                 coupled_states=None,
                 total_space=None,
                 flat_total_space=None,
                 state_space_iterations=None,
                 state_space_terms=None,
                 state_space_filters=None,
                 extended_state_space_filter_generator=None,
                 extended_state_space_postprocessor=None,
                 allow_post_PT_calc=None,
                 modify_degenerate_perturbations=None,
                 gaussian_resonance_handling=None,
                 ignore_odd_order_energies=None,
                 intermediate_normalization=None,
                 zero_element_warning=None,
                 degenerate_states=None,
                 handle_strong_couplings=None,
                 strong_coupling_test_modes=None,
                 strong_couplings_state_filter=None,
                 strongly_coupled_group_filter=None,
                 extend_strong_coupling_spaces=None,
                 strong_coupling_zero_order_energy_cutoff=None,
                 low_frequency_mode_cutoff=None,
                 zero_order_energy_corrections=None,
                 check_overlap=None,
                 use_block_recurrence=None,
                 wigner_2n1=None,
                 wavefunction_workspace_bytes=None,
                 sparse_low_order_corrections=None,
                 strong_coupling_property_filter=None,
                 strong_coupling_correction_filter=None,
                 evaluation_mode=None,
                 project_new_state_resonances=None,
                 complete_resonance_property_spaces=None
                 ):
        """
        :param evaluation_mode: Omitted/None preserves all current stored paths, including H(0).
            Explicit 'runtime' or 'positions' enables the evaluated matrix backend,
            with vector H(0), stored H(1), and the selected mode for higher orders.
            A dict changes only the listed orders; unlisted orders stay stored.
            'stored' explicitly selects the existing implementation.
        :param order: the order of perturbation theory to apply
        :type order: int
        :type order: int
        :param expansion_order: the order to go to in the expansions of the perturbations, this can be supplied for different properties independently, like
        ```python
        expansion_order = {
            'potential':some_int,
            'kinetic':some_int,
            'dipole':some_int
        }
        ```
        :type expansion_order: int | dict
        :param degenerate_states: the set of degeneracies to handle
        :type degenerate_states: Iterable[BasisStateSpace]
        :param coupled_states: explicit bases of states to use at each order in the perturbation theory
        :type coupled_states: Iterable[SelectionRuleStateSpace]
        :param total_space: the total state spaces at each order in the perturbation theory
        :type total_space: Iterable[BasisStateSpace]
        :param flat_total_space: the union of all of the total state spaces
        :type flat_total_space: BasisStateSpace
        :param state_space_iterations: the order to go to when getting the `coupled_states`
        :type state_space_iterations: int
        :param state_space_terms: the explicit set of terms to include, as a tuple `(i, j)` which indicates `(H(i), |n(j)>)`
        :type state_space_terms: Iterable[(int, int)]
        :param state_space_filters: filters that can be used to cut down on the size of bases (see `VPTRunner.get_state_space_filter`)
        :type state_space_filters: dict
        :param allow_post_PT_calc: whether to do the post-perturbation theory variational calculation for degeneracy handling
        :type allow_post_PT_calc: bool
        :param modify_degenerate_perturbations: whether to modify the perturbation representation matrices themselves when doing degeneracy handling
        :type modify_degenerate_perturbations: bool
        :param gaussian_resonance_handling: whether or not to skip the post-PT variational calculation for states with more than two quanta of excitation
        :type gaussian_resonance_handling: bool
        :param ignore_odd_order_energies: whether or not to skip actually calculating the energy corrections for odd orders
        :type ignore_odd_order_energies: bool
        :param intermediate_normalization: whether or not to use 'intermediate normalization' in the wavefunctions
        :type intermediate_normalization: bool
        :param zero_element_warning: whether or not to warn if an element of the representations evaluated to zero (i.e. we wasted effort)
        :type zero_element_warning: bool
        :param low_frequency_mode_cutoff: the energy below which to consider a mode to be "low frequency"
        :type low_frequency_mode_cutoff: float (default:500 cm-1)
        :param zero_order_energy_corrections: energies to use for the zero-order states instead of the diagonal of `H(0)`
        :type zero_order_energy_corrections: dict
        :param check_overlap: whether or not to ensure states are normalized in the VPT
        :type check_overlap: bool default:True
        :param complete_resonance_property_spaces: rebuild property support by default
            for all references after resonance discovery and retaining resolved peer paths.
            Set False to recover the previous, cheaper filtering behavior.
        :type complete_resonance_property_spaces: bool
        :param project_new_state_resonances: opt in to one final projection-only pass for
            strong partners of discovery-added states outside the retained state list.
            Does not extend the basis or final resonance Hamiltonians.
        :type project_new_state_resonances: bool
        :param use_block_recurrence: use the matrix recurrence for resonance blocks (default True
            in the solver); False selects the original scalar recurrence
        :type use_block_recurrence: bool
        :param wigner_2n1: solve wavefunctions only through order//2 and build energies
            (and resonance blocks) through `order` with the 2n+1 Rayleigh-Ritz rule;
            transition moments and other operator corrections through `order` use the
            Lagrangian 2n+1 rule (`WignerPropertySeries`). Requires use_block_recurrence.
        :type wigner_2n1: bool
        """
        """
        
        
        
        """
        all_opts = dict(
            order=order,
            expansion_order=expansion_order,
            coupled_states=coupled_states,
            total_space=total_space,
            flat_total_space=flat_total_space,
            degenerate_states=degenerate_states,
            handle_strong_couplings=handle_strong_couplings,
            project_new_state_resonances=project_new_state_resonances,
            strong_coupling_test_modes=strong_coupling_test_modes,
            strong_couplings_state_filter=strong_couplings_state_filter,
            strongly_coupled_group_filter=strongly_coupled_group_filter,
            extend_strong_coupling_spaces=extend_strong_coupling_spaces,
            strong_coupling_zero_order_energy_cutoff=strong_coupling_zero_order_energy_cutoff,
            low_frequency_mode_cutoff=low_frequency_mode_cutoff,
            state_space_iterations=state_space_iterations,
            state_space_terms=state_space_terms,
            state_space_filters=state_space_filters,
            extended_state_space_filter_generator=extended_state_space_filter_generator,
            extended_state_space_postprocessor=extended_state_space_postprocessor,
            allow_post_PT_calc=allow_post_PT_calc,
            modify_degenerate_perturbations=modify_degenerate_perturbations,
            gaussian_resonance_handling=gaussian_resonance_handling,
            ignore_odd_order_energies=ignore_odd_order_energies,
            intermediate_normalization=intermediate_normalization,
            zero_element_warning=zero_element_warning,
            zero_order_energy_corrections=zero_order_energy_corrections,
            check_overlap=check_overlap,
            use_block_recurrence=use_block_recurrence,
            wigner_2n1=wigner_2n1,
            wavefunction_workspace_bytes=wavefunction_workspace_bytes,
            sparse_low_order_corrections=sparse_low_order_corrections,
            evaluation_mode=evaluation_mode,
            strong_coupling_property_filter=strong_coupling_property_filter,
            complete_resonance_property_spaces=complete_resonance_property_spaces,
            strong_coupling_correction_filter=strong_coupling_correction_filter
        )

        real_opts = {}
        for o, v in all_opts.items():
            if v is not None:
                real_opts[o] = v

        self.opts = real_opts

    @staticmethod
    def _harmonic_energies(corrected_fundamental_freqs, states):
        """

        :param corrected_fundamental_freqs:
        :type corrected_fundamental_freqs:
        :param states:
        :type states:
        :return:
        :rtype:
        """
        corrected_fundamental_freqs = np.asanyarray(corrected_fundamental_freqs)
        return np.dot(np.array(states) + 1 / 2, corrected_fundamental_freqs)

    @staticmethod
    def get_zero_order_energies(corrected_fundamental_freqs, states):
        """

        :param corrected_fundamental_freqs:
        :type corrected_fundamental_freqs:
        :param states:
        :type states:
        :return:
        :rtype:
        """
        corrected_fundamental_freqs = np.asanyarray(corrected_fundamental_freqs)
        return [
            (s, np.dot(np.array(s) + 1 / 2, corrected_fundamental_freqs))
            for s in states
        ]

class VPTRunner:
    """
    A helper class to make it easier to run jobs by making the inputs/options
    clear and making it easier to customize run options.

    evaluator_defaults='new' selects accelerated derivatives, direct contractions,
    factorized Coriolis terms, the block recurrence, automatic state-space storage
    and property-use coupling screening. 'old' selects the supported legacy paths.
    Explicit options take precedence; historical correctness fixes stay in place.
    """

    def __init__(self,
                 system,
                 states,
                 initial_states=None,
                 hamiltonian_options=None,
                 solver_options=None,
                 runtime_options=None,
                 evaluator_defaults="new",
                 target_property="intensities",
                 strong_coupling_property_rules=None
                 ):
        """
        :param system: the system to run perturbation theory on
        :type system: VPTSystem
        :param hamiltonian_options: options to configure the Hamiltonian
        :type hamiltonian_options: VPTHamiltonianOptions
        :param solver_options: options to configure the way the perturbation theory is applied
        :type solver_options: VPTSolverOptions
        :param runtime_options: options to configure the way the code runs
        :type runtime_options: VPTRuntimeOptions
        """

        if not isinstance(system, VPTSystem):
            raise NotImplementedError("{} needs to be fed a {} as its `{}` argument".format(
                type(self).__name__,
                VPTSystem.__name__,
                "system"
            ))

        if not isinstance(states, VPTStateSpace):
            raise NotImplementedError("{} needs to be fed a {} as its `{}` argument".format(
                type(self).__name__,
                VPTStateSpace.__name__,
                "states"
            ))

        self.system = system
        self.states = states
        if initial_states is None:
            initial_states = VPTStateSpace.from_system_and_quanta(self.system, 0)
        self.initial_states = initial_states

        self._ham = None
        self._wfns = None
        self.evaluator_defaults = evaluator_defaults
        self.target_property = target_property or 'intensities'
        par = ParameterManager(**resolve_evaluator_defaults(evaluator_defaults))
        self.ham_opts = VPTHamiltonianOptions(**par.filter(VPTHamiltonianOptions))
        self.runtime_opts = VPTRuntimeOptions(**par.filter(VPTRuntimeOptions))
        self.pt_opts = VPTSolverOptions(**par.filter(VPTSolverOptions))
        # Copy the maps rather than mutating option objects supplied by a caller.
        if hamiltonian_options is not None:
            self.ham_opts.opts.update(hamiltonian_options.opts)
        if runtime_options is not None:
            self.runtime_opts.ham_opts.update(runtime_options.ham_opts)
            self.runtime_opts.solver_opts.update(runtime_options.solver_opts)
        if solver_options is not None:
            self.pt_opts.opts.update(solver_options.opts)
        if 'strong_coupling_correction_filter' not in self.pt_opts.opts:
            self.pt_opts.opts['strong_coupling_correction_filter'] = (
                PropertyCorrectionFilter.from_property(self.states.states,
                    initial_space=self.initial_states.states,
                    target_property=self.target_property,
                    property_rules=strong_coupling_property_rules,
                    order=self.pt_opts.opts.get('order', 2),
                    degenerate_spaces=self.states.degenerate_states,
                    complete_resonance_property_spaces=self.pt_opts.opts.get('complete_resonance_property_spaces',True)))

    def get_Hamiltonian(self):
        """
        **LLM Docstring**

        Build a `PerturbationTheoryHamiltonian` for this runner's system, combining the configured Hamiltonian and runtime options.

        :return: the constructed Hamiltonian
        :rtype: PerturbationTheoryHamiltonian
        """
        return PerturbationTheoryHamiltonian(
            self.system.mol,
            **self.ham_opts.opts,
            **self.runtime_opts.ham_opts
        )

    @property
    def hamiltonian(self):
        """
        **LLM Docstring**

        The (cached) `PerturbationTheoryHamiltonian` for this runner, built lazily via `get_Hamiltonian` the first time it's needed.

        :return: the Hamiltonian
        :rtype: PerturbationTheoryHamiltonian
        """
        if self._ham is None:
            self._ham = self.get_Hamiltonian()
        return self._ham

    def get_wavefunctions(self, **opts):
        """
        **LLM Docstring**

        Run the full VPT calculation and return the resulting wavefunctions, combining the solver options, degenerate-state/degeneracy-handler settings, and runtime options configured on this runner (with any explicitly passed `opts` taking precedence).

        :param opts: extra options overriding the runner's configured solver/runtime options
        :type opts: dict
        :return: the computed perturbation-theory wavefunctions
        :rtype: PerturbationTheoryWavefunctions
        """
        pt_opts = self.pt_opts.opts.copy()
        if 'degenerate_states' not in pt_opts:
            pt_opts['degenerate_states'] = self.states.degenerate_states
        if 'degeneracy_handlers' not in pt_opts:
            pt_opts['degeneracy_handlers'] = self.states.degeneracy_specs
        return self.hamiltonian.get_wavefunctions(
            self.states.state_list,
            initial_states=self.initial_states.state_list,
            **dict(
                dict(
                    pt_opts,
                    **self.runtime_opts.solver_opts
                ),
                **opts
            )
        )

    def get_solver(self):
        """
        **LLM Docstring**

        Build a `PerturbationTheorySolver` for this runner's target states, without running the full wavefunction calculation, combining the configured solver and runtime options.

        :return: the constructed solver
        :rtype: PerturbationTheorySolver
        """
        pt_opts = self.pt_opts.opts.copy()
        if 'degenerate_states' not in pt_opts:
            pt_opts['degenerate_states'] = self.states.degenerate_states
        if 'degeneracy_handlers' not in pt_opts:
            pt_opts['degeneracy_handlers'] = self.states.degeneracy_specs
        return self.hamiltonian.get_solver(
            self.states.state_list,
            # initial_states=self.initial_states.state_list,
            **pt_opts,
            **self.runtime_opts.solver_opts
        )

    @classmethod
    def print_output_tables(cls,
                            wfns=None, file=None,
                            print_intensities=True,
                            print_energies=True,
                            print_energy_corrections=True,
                            print_transition_moments=True,
                            operators=None,
                            logger=None, sep_char="=", sep_len=100,
                            state_formatting='quanta'):
        """
        Prints a bunch of formatted output data from a PT run

        :param state_formatting: 'quanta' for padded analytic state labels (default),
            or 'vector' for the original excitation arrays
        :param wfns:
        :type wfns:
        :return:
        :rtype:
        """

        if logger is None:
            logger = wfns.logger
        if logger is not None:
            def print_block(label, *args, **kwargs):
                """
                **LLM Docstring**

                Print a labeled block of text, either via the logger (with the label as a block tag) or via plain `print` calls bracketed by a formatted label/footer line, depending on which branch of the enclosing `print_output_tables` is active. Two separate definitions of this closure exist, one per branch.

                :param label: the block's label/tag
                :type label: str
                :param args: the content to print, joined with spaces
                :type args: tuple
                :param kwargs: extra options forwarded to the underlying print/log call
                :type kwargs: dict
                :return: None
                :rtype: None
                """
                with logger.block(tag=label):
                    logger.log_print(
                        " ".join("{}".format(x) for x in args),
                        message_prepper=None if dev.str_is(state_formatting, 'vector') else str.splitlines,
                        **kwargs
                    )
        else:
            if file is None:
                file = sys.stdout

            def print_label(label, file=file, **opts):
                """
                **LLM Docstring**

                Print a centered section-label line, padded on both sides with `sep_char` to a total width of `sep_len`, for use in the non-logger branch of `print_output_tables`.

                :param label: the label text to center
                :type label: str
                :param file: the file-like object to print to; defaults to the enclosing `file`
                :type file: object
                :param opts: extra options forwarded to `print`
                :type opts: dict
                :return: None
                :rtype: None
                """
                lablen = len(label) + 2
                split_l = int(np.floor((sep_len - lablen) / 2))
                split_r = int(np.ceil((sep_len - lablen) / 2))
                print(sep_char * split_l, label, sep_char * split_r, **opts, file=file)

            def print_footer(label=None, file=file, **opts):
                """
                **LLM Docstring**

                Print a full-width separator line of `sep_char` repeated `sep_len` times, for use in the non-logger branch of `print_output_tables`.

                :param label: unused, accepted for interface consistency with `print_block`
                :type label: str | None
                :param file: the file-like object to print to; defaults to the enclosing `file`
                :type file: object
                :param opts: extra options forwarded to `print`
                :type opts: dict
                :return: None
                :rtype: None
                """
                print(sep_char * sep_len, **opts, file=file)

            def print_block(label, *args, file=file, **kwargs):
                """
                **LLM Docstring**

                Print a labeled block of text, either via the logger (with the label as a block tag) or via plain `print` calls bracketed by a formatted label/footer line, depending on which branch of the enclosing `print_output_tables` is active. Two separate definitions of this closure exist, one per branch.

                :param label: the block's label/tag
                :type label: str
                :param args: the content to print, joined with spaces
                :type args: tuple
                :param kwargs: extra options forwarded to the underlying print/log call
                :type kwargs: dict
                :return: None
                :rtype: None
                """
                print_label(label, file=file, **kwargs)
                print(*args, file=file, **kwargs)
                print_footer(file=file, **kwargs)

        if print_energy_corrections:
            print_block("Energy Corrections", wfns.format_energy_corrections_table(state_formatting=state_formatting))
        if print_energies:
            if wfns.degenerate_transformation is not None:
                print_block("Deperturbed Energies",
                            wfns.format_deperturbed_energies_table(state_formatting=state_formatting)
                            )
                print_block(
                    "Degenerate Energies",
                    wfns.format_energies_table(state_formatting=state_formatting)
                )
            else:
                print_block("States Energies",
                    wfns.format_energies_table(state_formatting=state_formatting)
                )

        if print_intensities:
            ints = wfns.intensities # to make sure they're computed before printing starts
            if print_transition_moments:
                if wfns.degenerate_transformation is not None:
                    for a, m in zip(["X", "Y", "Z"], wfns.format_deperturbed_dipole_contribs_tables(state_formatting=state_formatting)):
                        print_block("{} Deperturbed Dipole Contributions".format(a), m)

                    print_block("Deperturbed IR Data",
                                wfns.format_deperturbed_intensities_table(state_formatting=state_formatting)
                                )

                for a, m in zip(["X", "Y", "Z"], wfns.format_dipole_contribs_tables(state_formatting=state_formatting)):
                    print_block("{} Dipole Contributions".format(a), m)
            print_block("IR Data", wfns.format_intensities_table(state_formatting=state_formatting))

        if operators is not None:
            print_block("Operator Data", wfns.format_operator_table(operators, state_formatting=state_formatting))


    def print_tables(self,
                     wfns=None, file=None,
                     print_intensities=True,
                     print_energy_corrections=True,
                     print_transition_moments=True,
                     operators=None,
                     logger=None,
                     sep_char="=", sep_len=100,
                     state_formatting='quanta'):
        """
        Prints a bunch of formatted output data from a PT run

        :param state_formatting: 'quanta' for padded analytic state labels (default),
            or 'vector' for the original excitation arrays
        :param wfns:
        :type wfns:
        :return:
        :rtype:
        """

        if wfns is None:
            wfns = self.get_wavefunctions()

        if isinstance(logger, Logger):
            logger = logger
        elif logger is True:
            logger = wfns.logger
        elif logger is None:
            logger = Logger()
        else:
            logger = Logger(logger)


        self.print_output_tables(wfns=wfns, file=file,
                                 print_intensities=print_intensities,
                                 print_energy_corrections=print_energy_corrections,
                                 print_transition_moments=print_transition_moments,
                                 operators=operators, logger=logger,
                                 sep_char=sep_char, sep_len=sep_len,
                                 state_formatting=state_formatting)

        return wfns

    def get_Nielsen_energies(self, return_split=False, return_X=False, **potential_params):
        """
        **LLM Docstring**

        Compute harmonic and anharmonic (Nielsen-formula) vibrational energies for the target states, via the Hamiltonian's own `get_Nielsen_energies`.

        :param return_split: whether to also return the anharmonicity split out separately
        :type return_split: bool
        :param return_X: whether to also return the underlying X anharmonicity-constant matrix
        :type return_X: bool
        :param potential_params: extra options forwarded to `PerturbationTheoryHamiltonian.get_Nielsen_energies`
        :type potential_params: dict
        :return: `(harmonic, total)` energies, or `(harmonic, total, x_matrix)` if `return_split`/`return_X` is set
        :rtype: tuple
        """
        harm, anh, x = self.hamiltonian.get_Nielsen_energies(
            self.states.state_list,
            return_split=return_split,
            return_X=True,
            **potential_params
        )
        tot = harm + anh
        if return_split or return_X:
            return harm, tot, x
        else:
            return harm, tot

    def print_Nielsen_frequencies(self, logger=None, state_formatting='quanta', **potential_params):
        """
        **LLM Docstring**

        Compute the Nielsen-formula harmonic and anharmonic transition frequencies (relative to the ground state) and print them as a formatted state/frequency table.

        :param logger: `None` to print directly, `True` to use the Hamiltonian's own logger, or an explicit logger to print into a block
        :type logger: Logger | bool | None
        :param state_formatting: 'quanta' (default) for compact occupation labels, or 'vector' for raw excitation vectors
        :type state_formatting: str
        :param potential_params: extra options forwarded to `get_Nielsen_energies`
        :type potential_params: dict
        :return: None
        :rtype: None
        """
        harm, tot = self.get_Nielsen_energies(return_split=False, return_X=False, **potential_params)
        nielsh = (harm - harm[0]) * UnitsData.hartrees_to_wavenumbers
        nielsh[0] = harm[0] * UnitsData.hartrees_to_wavenumbers
        niels = (tot - tot[0]) * UnitsData.hartrees_to_wavenumbers
        niels[0] = tot[0] * UnitsData.hartrees_to_wavenumbers
        # runner.print_tables(print_intensities=False)
        #TODO: allow alternate formatting
        states = self.states.state_list
        if not dev.str_is(state_formatting, 'vector'):
            states = [VPTStateMaker.parse_state(s) for s in states]
        tab = mfmt.format_state_vector_frequency_table(
            states,
            np.concatenate([nielsh[:, np.newaxis], niels[:, np.newaxis]], axis=-1),
            freq_header=["Harmonic", "Anharmonic"]
        )

        if logger is None:
            print(tab)
        else:
            if logger is True:
                logger = self.hamiltonian.logger
            with logger.block(tag="Nielsen Frequencies"):
                logger.log_print(tab, message_prepper=None if dev.str_is(state_formatting, "vector") else str.splitlines)

    @classmethod
    def _quanta_coupled_state_spaces(cls, states, order, track=False):
        """
        **LLM Docstring**

        Build, per perturbative order, the set of states coupled to each input state purely by total-quantum-number-change parity/magnitude rules (states within `order` quanta of each other, alternating between odd/even changes by order), used as a coupling space to extend for degenerate treatment.

        :param states: the reference states to build coupled spaces for
        :type states: BasisStateSpace
        :param order: the highest perturbative order to build coupled spaces for
        :type order: int
        :param track: whether to precompute change-index tracking on the resulting spaces
        :type track: bool
        :return: the per-order list of `SelectionRuleStateSpace` coupled spaces
        :rtype: list[SelectionRuleStateSpace]
        """
        exc = states.excitations
        qdiffs = np.sum(np.abs(exc[:, np.newaxis] - exc[np.newaxis, :]), axis=-1)
        # we extend state spaces bidirectionally because symmetry will be applied later
        spaces = [
            np.full((len(states),), None, dtype=object) for _ in range(order)
        ]
        for i,row in enumerate(qdiffs):
            odd_parts = np.where(row % 2 == 1)
            if len(odd_parts) > 0:
                odd_vals = row[odd_parts]
                odd_parts = odd_parts[0]
            else:
                odd_vals = np.array([], dtype=int)
            even_parts = np.where(row % 2 == 0)
            if len(even_parts) > 0:
                even_vals = row[even_parts]
                even_parts = even_parts[0]
            else:
                even_vals = np.array([], dtype=int)

            for j in range(1, order+1):
                if j % 2 == 1 and len(odd_parts) > 0:
                    sel = odd_parts[odd_vals <= j + 2]
                elif j % 2 == 0 and len(even_parts) > 0:
                    sel = even_parts[np.logical_and(even_vals <= j+2, even_parts != i)]
                else:
                    sel = []
                spaces[j-1][i] = states.take_subspace(sel)

        spaces = [
            SelectionRuleStateSpace(states, s) for s in spaces
        ]
        if track:
            for s in spaces:
                s.generate_change_indices()

        return spaces

    @classmethod
    def _matrix_element_filler(cls, new_states, new_spaces, degeneracy_spec):
        """
        **LLM Docstring**

        Extend a set of coupled-state spaces to additionally include quantum-number-based coupling states (via `_quanta_coupled_state_spaces`), either across a single degeneracy-spec-free set of states or per degenerate group. Note the `degeneracy_spec is None` branch contains an unconditional `raise Exception(qspaces, new_spaces)` placed before the union logic that would otherwise complete it, so that branch currently always raises rather than returning extended spaces -- this looks like leftover debugging code.

        :param new_states: the states to compute quantum-number-based couplings for
        :type new_states: BasisStateSpace
        :param new_spaces: the existing per-order coupled-state spaces to extend
        :type new_spaces: list[SelectionRuleStateSpace]
        :param degeneracy_spec: the degenerate groups to compute couplings within, or `None` to compute them across all of `new_states` at once
        :type degeneracy_spec: Iterable[BasisStateSpace] | None
        :return: the extended per-order coupled-state spaces
        :rtype: list[SelectionRuleStateSpace]
        :raises Exception: unconditionally, if `degeneracy_spec` is `None` (leftover debug code)
        """
        order = len(new_spaces)
        track = any(s.track_change_positions for s in new_spaces)
        if degeneracy_spec is None:
            qspaces = cls._quanta_coupled_state_spaces(new_states, order)
            raise Exception(qspaces, new_spaces)
            new_spaces = [
                old.union(new)
                for old, new in zip(new_spaces, qspaces)
            ]
        else:
            for group in degeneracy_spec:
                qspaces = cls._quanta_coupled_state_spaces(group, order, track=track)
                new_spaces = [
                    old.union(new)
                    for old, new in zip(new_spaces, qspaces)
                ]
        return new_spaces
        # raise ValueError(new_states, new_spaces)
    @classmethod
    def construct(cls,
                  system,
                  states,
                  target_property=None,
                  extended_space_target_property=None,
                  basis_filters=None,
                  initial_states=None,
                  corrected_fundamental_frequencies=None,
                  evaluator_defaults="new",
                  strong_coupling_property_rules=None,
                  **opts
                  ):
        """
        **LLM Docstring**

        Top-level constructor that assembles a fully configured `VPTRunner` (and, if target states are given, its resolved `VPTStateSpace`) from a molecule/system specification, target states, and a large set of options split automatically across `VPTSystem`, `VPTStateSpace`, `VPTHamiltonianOptions`, `VPTRuntimeOptions`, and `VPTSolverOptions`.

        :param system: the molecule or system specification to run VPT on
        :type system: str | list | Molecule | VPTSystem
        :param states: the target states, given as a states object, quanta cutoff, or explicit list
        :type states: VPTStateSpace | int | Iterable
        :param target_property: the property (e.g. `'intensities'`) used to build a default state-space filter if `state_space_filters` isn't explicitly given
        :type target_property: str | None
        :param extended_space_target_property: accepted for interface consistency but not directly used in this method's body
        :type extended_space_target_property: object | None
        :param basis_filters: extra post-transformation filters merged into the generated state-space filter
        :type basis_filters: object | None
        :param initial_states: the initial states used both for filter construction and as the runner's own initial states
        :type initial_states: VPTStateSpace | int | Iterable | None
        :param corrected_fundamental_frequencies: replacement fundamental frequencies to use for the underlying molecule's normal modes
        :type corrected_fundamental_frequencies: np.ndarray | None
        :param evaluator_defaults: 'new' (default) or 'old'; explicit options override the preset
        :param strong_coupling_property_rules: operator selection rules indexed by perturbation order;
            None uses dipole rules for intensities and closed paths for frequencies
        :param opts: the full set of system/state-space/Hamiltonian/runtime/solver options, validated against the union of all their `__props__`
        :type opts: dict
        :return: the constructed runner, or `(runner, states)` if target states were given
        :rtype: VPTRunner | tuple[VPTRunner, VPTStateSpace]
        :raises ValueError: if `opts` contains any key not recognized by any of the option classes
        """
        full_opts = (
                VPTSystem.__props__
                + VPTStateSpace.__props__
                + VPTSolverOptions.__props__
                + VPTHamiltonianOptions.__props__
                + VPTRuntimeOptions.__props__
                + VPTSolverOptions.__props__
        )

        misses = set(opts.keys()).difference(set(full_opts))
        if len(misses) > 0:
            raise ValueError("{}: options {} not valid, full listing is {}".format(
                cls.__name__,
                misses,
                "\n  ".join(("",) + full_opts)
            ))

        opts = resolve_evaluator_defaults(evaluator_defaults, opts)
        par = ParameterManager(**opts)
        if not isinstance(system, VPTSystem):
            sys = VPTSystem(system, **par.filter(VPTSystem))
        else:
            sys = system

        if sys.use_local_modes:
            par.ops['local_mode_couplings'] = par.ops.get('local_mode_couplings', True)

        if not isinstance(states, VPTStateSpace):
            if nput.is_int(states) or nput.is_int(states[0]):
                states = VPTStateSpace.from_system_and_quanta(
                    sys,
                    states,
                    **par.filter(VPTStateSpace)
                )
            else:
                states = VPTStateSpace(
                    states,
                    system=sys,
                    **par.filter(VPTStateSpace)
                )

        if initial_states is not None:
            if nput.is_int(initial_states) or nput.is_int(initial_states[0]):
                initial_states = VPTStateSpace.from_system_and_quanta(
                    sys,
                    initial_states,
                    **par.filter(VPTStateSpace)
                )
            else:
                initial_states = VPTStateSpace(
                    initial_states,
                    system=sys,
                    **par.filter(VPTStateSpace)
                )

        if basis_filters is not None:
            basis_filters = BasisStateSpaceFilter.bind_postfilters(basis_filters,
                modes=sys.mol.normal_modes.modes,mode_selection=sys.mode_selection,
                mode_transformation=sys.mode_transformation)
        order = 2 if 'order' not in opts.keys() else opts['order']
        if target_property is None:
            target_property = 'intensities'
        if target_property is not None and 'state_space_filters' not in opts:
            # if 'expansion_order' in opts.keys():
            #     expansion_order = opts['expansion_order']
            # else:
            #     expansion_order = order
            par.ops['state_space_filters'] = states.filter_generator(target_property,
                                                                     initial_states=initial_states.state_list if initial_states is not None else None,
                                                                     order=order,
                                                                     postfilters=basis_filters,
                                                                     complete_resonance_property_spaces=opts.get('complete_resonance_property_spaces',True)
                                                                     )

        if extended_space_target_property is not None:
            if 'extended_state_space_filter_generator' not in opts:
                # if 'expansion_order' in opts.keys():
                #     expansion_order = opts['expansion_order']
                # else:
                #     expansion_order = order
                par.ops['extended_state_space_filter_generator'] = states.filter_generator(
                    extended_space_target_property,
                    initial_states=initial_states.state_list if initial_states is not None else None,
                    order=order,
                    postfilters=basis_filters,
                                                                     complete_resonance_property_spaces=opts.get('complete_resonance_property_spaces',True)
                )
        if 'extended_state_space_postprocessor' not in opts:
            par.ops['extended_state_space_postprocessor'] = cls._matrix_element_filler

        if corrected_fundamental_frequencies is not None and (
                'zero_order_energy_corrections' not in opts
                or opts['zero_order_energy_corrections'] is None
        ):
            par.ops['zero_order_energy_corrections'] = lambda states: VPTSolverOptions._harmonic_energies(
                corrected_fundamental_frequencies,
                states
            )
            # par.ops['zero_order_energy_corrections'] = VPTSolverOptions.get_zero_order_energies(
            #     corrected_fundamental_frequencies,
            #     states.state_list
            # )

        hops = VPTHamiltonianOptions(**par.filter(VPTHamiltonianOptions))
        rops = VPTRuntimeOptions(**par.filter(VPTRuntimeOptions))
        sops = VPTSolverOptions(**par.filter(VPTSolverOptions))

        runner = cls(
            sys,
            states,
            initial_states=initial_states,
            hamiltonian_options=hops,
            runtime_options=rops,
            solver_options=sops,
            evaluator_defaults=evaluator_defaults,
            target_property=target_property,
            strong_coupling_property_rules=strong_coupling_property_rules
        )
        return runner, (sys, states, runner.ham_opts, runner.runtime_opts, runner.pt_opts)
    @classmethod
    def run_simple(cls,
                   system,
                   states,
                   target_property=None,
                   corrected_fundamental_frequencies=None,
                   calculate_intensities=True,
                   plot_spectrum=False,
                   operators=None,
                   evaluator_defaults="new",
                   basis_filters=None,
                   state_formatting='quanta',
                   project_new_state_resonances=False,
                   **opts
                   ):
        """
        The standard runner for VPT.
        Makes a runner using the `construct` method and then calls that
        runner's `print_tables` method after printing out run info.

        :param system: the system spec, either as a `Molecule`, molecule spec (atoms, coords, opts) or a file to construct a `Molecule`
        :type system: list|str|Molecule
        :param states: the states to get corrections for either an `int` (up to that many quanta) or an explicit state list
        :type states: int|list
        :param target_property: the target property to get corrections for (one of 'frequencies', 'intensities', 'wavefunctions')
        :type target_property: str
        :param corrected_fundamental_frequencies: a set of fundamental frequencies to use to get new zero-order energies
        :type corrected_fundamental_frequencies: Iterable[float]|None
        :param basis_filters: generated correction-space constraints. Keys include
            max_quanta/min_quanta (scalar or per-mode; negative max means unbounded),
            partitions (allowed occupation partitions), parity ('even'/'odd'),
            energy_windows (inclusive harmonic-energy intervals) and energy_units
            (default 'Hartrees'). Harmonic frequencies bind automatically in selected
            mode order; an explicit frequencies vector is in Hartrees. A dict keyed
            by (Hamiltonian order, wavefunction order) scopes filters to that stage.
            Requested roots are retained. Filters deliberately constrain the
            intermediate basis. Generic tests retain their existing path.
        :param project_new_state_resonances: after the configured discovery iterations,
            project newly found external partners out of corrections for discovery-added
            states only. Partners remain outside the retained states and final Hamiltonians.
            This approximation is disabled by default.
        :type project_new_state_resonances: bool
        :param calculate_intensities: whether or not to calculate energies
        :type calculate_intensities: bool default:True
        :param state_formatting: 'quanta' (default) logs occupied modes using the analytic
            runner's StateMaker labels, e.g. '1(2)3(1)' and '()' for the ground state;
            'vector' restores full excitation arrays in state listings, solver
            diagnostics, warnings, and the final output tables
        :type state_formatting: str
        :param opts: options that work for a `VPTSystem`, `VPTStateSpace`, `VPTRuntimeOptions`, `VPTSolverOptions`, or `VPTHamiltonianOptions` object which will be filtered automatically
        :type opts:
        """

        runner, (system, states, hops, rops, sops) = cls.construct(
            system,
            states,
            target_property=target_property,
            corrected_fundamental_frequencies=corrected_fundamental_frequencies,
            evaluator_defaults=evaluator_defaults,
            basis_filters=basis_filters,
            state_formatting=state_formatting,
            project_new_state_resonances=project_new_state_resonances,
            **opts
        )
        if (operators is not None or (not calculate_intensities and target_property is None)) and 'strong_coupling_correction_filter' not in opts:
            # Explicit rules/callbacks win; operator degree planning stays in BasisReps.
            rules = opts.get('strong_coupling_property_rules')
            if rules is None and operators is not None:
                rules = PropertyCorrectionFilter.operator_rules(
                    runner.states.states.basis, operators,
                    order=runner.pt_opts.opts.get('order', 2),
                    include_intensities=calculate_intensities)
            runner.pt_opts.opts['strong_coupling_correction_filter'] = (
                PropertyCorrectionFilter.from_property(runner.states.states,
                    initial_space=runner.initial_states.states,
                    target_property=('wavefunctions' if target_property == 'wavefunctions' or
                        (rules is None and operators is not None) else
                        'intensities' if calculate_intensities else 'frequencies'),
                    order=runner.pt_opts.opts.get('order', 2), property_rules=rules,
                    degenerate_spaces=runner.states.degenerate_states,
                    complete_resonance_property_spaces=runner.pt_opts.opts.get('complete_resonance_property_spaces',True)))

        logger = runner.hamiltonian.logger
        state_prepper = lambda a: VPTStateMaker.format_states(a, state_formatting)

        def format_option(key, value):
            # Only known state-bearing options contain occupation vectors. Other
            # integer arrays can be indices, mode selections or numerical data.
            if dev.str_is(state_formatting, 'vector') or value is None:
                return str(value)
            if key == 'zero_order_energy_corrections' and isinstance(value, (list, tuple)):
                return str([(VPTStateMaker.format_state(s) if not nput.is_int(s) else s, e)
                            for s, e in value])
            if key in {'degenerate_states', 'coupled_states', 'total_space', 'flat_total_space'}:
                def format_group(group):
                    if isinstance(group, (list, tuple, np.ndarray)):
                        try:
                            array = np.asarray(group)
                        except ValueError:
                            array = None
                        if array is not None and array.ndim == 2 and array.dtype.kind in 'iuf':
                            return VPTStateMaker.format_states(array)
                        return [format_group(g) for g in group]
                    return group
                return str(format_group(value))
            return str(value)
        with np.printoptions(linewidth=1e8, threshold=1e6):
            with logger.block(tag="Starting Perturbation Theory Runner"):
                with logger.block(tag="Hamiltonian Options"):
                    for k,v in runner.ham_opts.opts.items():
                        logger.log_print("{k}: {v:<100.100}", k=k, v=v, preformatter=lambda *a,k=k,v=v,**kw:dict({'k':k, 'v':format_option(k, v)}, **kw))
                with logger.block(tag="Solver Options"):
                    opts = runner.pt_opts.opts
                    for k,v in opts.items():
                        logger.log_print("{k}: {v:<100.100}", k=k, v=v, preformatter=lambda *a,k=k,v=v,**kw:dict({'k':k, 'v':format_option(k, v)}, **kw))
                with logger.block(tag="Runtime Options"):
                    opts = dict(runner.runtime_opts.ham_opts, **runner.runtime_opts.solver_opts)
                    for k,v in opts.items():
                        logger.log_print("{k}: {v:<100.100}", k=k, v=v, preformatter=lambda *a,k=k,v=v,**kw:dict({'k':k, 'v':format_option(k, v)}, **kw))

                with logger.block(tag="States"):
                    logger.log_print(
                        states.state_list,
                        message_prepper=state_prepper
                    )
                with logger.block(tag="Degeneracies"):
                    if states.degeneracy_specs is not None:
                        for spec in states.degeneracy_specs:
                            if spec.application_order != 'pre':
                                logger.log_print(str(spec))
                    if states.degenerate_states is None and states.degeneracy_specs is None:
                        logger.log_print("None")
                    else:
                        ds = states.degenerate_states
                        if isinstance(ds, list) or (isinstance(ds, tuple) and not dev.str_is(state_formatting, "vector")):
                            for x in states.degenerate_states:
                                logger.log_print(
                                    x,
                                    message_prepper=state_prepper
                                )
                        elif isinstance(ds, np.ndarray) and not dev.str_is(state_formatting, 'vector'):
                            for group in (ds if ds.ndim == 3 else [ds]):
                                logger.log_print(group, message_prepper=state_prepper)
                        else:
                            logger.log_print(str(ds))


                wfns = runner.get_wavefunctions()
                runner.print_tables(
                    wfns=wfns,
                    print_intensities=calculate_intensities,
                    operators=operators,
                    logger=wfns.logger,
                    state_formatting=state_formatting
                )
                if plot_spectrum:
                    wfns.get_spectrum().plot().show()
                return wfns

    class helpers:
        """
        A stub to be replaced with the AnneInputHelpers interface
        """
        @classmethod
        def run_anne_job(cls,
                         base_dir,
                         states=2,
                         calculate_intensities=None,
                         return_analyzer=False,
                         return_runner=False,
                         modes_file=('nm_int.dat', 'modes.dat'),
                         atoms_file='atom.dat',
                         masses_file='mass.dat',
                         coords_file='cart_ref.dat',
                         zmat_file='z_mat.dat',
                         potential_files=('cub.dat', 'quart.dat', 'quintic.dat', 'sextic.dat'),
                         dipole_files=('lin_dip.dat', 'quad_dip.dat', "cub_dip.dat", "quart_dip.dat", 'quintic_dip.dat'),
                         coordinate_transformation=None,
                         coordinate_transformation_file='coordinate_transformation.py',
                         results_file=None,  # 'output.hdf5',
                         order=None,
                         expansion_order=None,
                         energy_units=None,
                         normalization_type=0,
                         **opts
                         ):
            """
            **LLM Docstring**

            Stub placeholder documenting the intended `AnneInputHelpers.run_anne_job` interface for running a VPT job from Anne-format input files; the actual implementation lives on `AnneInputHelpers` and is bound onto `VPTRunner.helpers` at import time, so this method's body (`...`) is never executed.

            :param base_dir: the directory containing the Anne-format input files
            :type base_dir: str
            :param states: the target states (or quanta cutoff) to compute
            :type states: int | Iterable
            :param calculate_intensities: whether to compute IR intensities
            :type calculate_intensities: bool | None
            :param return_analyzer: whether to return a `VPTAnalyzer` instead of raw results
            :type return_analyzer: bool
            :param return_runner: whether to return the constructed `VPTRunner` instead of raw results
            :type return_runner: bool
            :param modes_file: the normal-modes input file(s)
            :type modes_file: str | tuple
            :param atoms_file: the atoms input file
            :type atoms_file: str
            :param masses_file: the masses input file
            :type masses_file: str
            :param coords_file: the Cartesian-coordinates input file
            :type coords_file: str
            :param zmat_file: the Z-matrix input file
            :type zmat_file: str
            :param potential_files: the potential-derivative input files
            :type potential_files: tuple
            :param dipole_files: the dipole-derivative input files
            :type dipole_files: tuple
            :param coordinate_transformation: an explicit `[conversion, inverse]` coordinate-transformation pair
            :type coordinate_transformation: list | None
            :param coordinate_transformation_file: a Python module file defining `conversion`/`inverse` functions
            :type coordinate_transformation_file: str
            :param results_file: where to store the results checkpoint
            :type results_file: str | None
            :param order: the perturbation-theory order
            :type order: int | None
            :param expansion_order: the per-term expansion orders
            :type expansion_order: int | dict | None
            :param energy_units: the units the input energies are given in
            :type energy_units: str | None
            :param normalization_type: which mode-renormalization convention to use
            :type normalization_type: int
            :param opts: extra options forwarded to the underlying runner
            :type opts: dict
            :return: never actually executed (stub body is `...`)
            :rtype: object
            """
            ...
        convert = UnitsData.convert


class AnneInputHelpers:

    @classmethod
    def _check_file(cls, no_file):
        """
        **LLM Docstring**

        Sanity-check that a supposed file path actually looks like a file (rather than raw file content passed by mistake): raises if the string has fewer than 2 lines and contains a `.`, which would be typical of a bare (nonexistent) filename rather than real multi-line data.

        :param no_file: the string that was expected to be an existing file path but wasn't found on disk
        :type no_file: str
        :return: None
        :rtype: None
        :raises FileNotFoundError: if `no_file` looks like a filename rather than raw data
        """
        if len(no_file.splitlines()) < 2 and '.' in no_file:
            raise FileNotFoundError("{} is not a file".format(no_file))

    @classmethod
    def get_tensor_idx(cls, line, inds, m, start_at=0):
        """
        **LLM Docstring**

        Parse one line of a flattened force-constant/tensor data file into its (1-indexed-to-0-indexed) tuple of indices and its value, inserting the value into the running `inds` dict and updating the running maximum index seen.

        :param line: the raw data line to parse, whitespace-separated indices followed by a value
        :type line: str
        :param inds: the running dict mapping index tuples to values, updated in place
        :type inds: dict
        :param m: the running maximum index seen so far
        :type m: int
        :param start_at: which index position to start considering for the running maximum (used to skip a leading Cartesian-component index for dipole tensors)
        :type start_at: int
        :return: the updated maximum index
        :rtype: int
        """
        bits = line.split()
        idx = tuple(int(i) - 1 for i in bits if '.' not in i)
        m = max(m, max(idx[start_at:]))
        val = float(bits[len(idx)])
        inds[idx] = val
        return m

    @classmethod
    def parse_tensor(cls, block, dims=None):
        """
        **LLM Docstring**

        Parse a symmetric force-constant tensor from an Anne-format data file (or its raw string content), filling in every index permutation from the (upper-triangular-only) parsed entries.

        :param block: the file path, or the raw file content as a string
        :type block: str
        :param dims: the tensor's shape; inferred from the largest parsed index and the number of index columns if not given
        :type dims: tuple | None
        :return: the assembled, fully-symmetrized tensor
        :rtype: np.ndarray
        """
        inds = {}
        m = 0
        if os.path.isfile(block):
            with open(block) as f:
                for line in f:
                    line = line.strip()
                    if len(line) > 0:
                        m = cls.get_tensor_idx(line, inds, m)
        else:
            cls._check_file(block)
            for line in block.splitlines():
                line = line.strip()
                if len(line) > 0:
                    m = cls.get_tensor_idx(line, inds, m)
        if dims is None:
            m = m + 1
            n = len(next(iter(inds)))
            dims = (m,) * n
        a = np.zeros(dims)
        for i, v in inds.items():
            for p in itertools.permutations(i):
                a[p] = v
        return a
    @classmethod
    def parse_dipole_tensor(cls, block, dims=None):
        """
        **LLM Docstring**

        Parse a dipole-derivative tensor from an Anne-format data file (or its raw string content), treating the first index column as the Cartesian (x/y/z) component and symmetrizing over the remaining (mode) indices.

        :param block: the file path, or the raw file content as a string
        :type block: str
        :param dims: the tensor's shape (Cartesian-component axis first); inferred from the largest parsed mode index if not given
        :type dims: tuple | None
        :return: the assembled dipole-derivative tensor
        :rtype: np.ndarray
        """
        inds = {}
        m = 0
        if os.path.isfile(block):
            with open(block) as f:
                for line in f:
                    line = line.strip()
                    if len(line) > 0:
                        m = cls.get_tensor_idx(line, inds, m, start_at=1)
        else:
            cls._check_file(block)
            for line in block.splitlines():
                line = line.strip()
                if len(line) > 0:
                    m = cls.get_tensor_idx(line, inds, m, start_at=1)
        if dims is None:
            m = m + 1
            n = len(next(iter(inds)))
            dims = (3,) + (m,) * (n-1)
        a = np.zeros(dims)
        for i, v in inds.items():
            u = i[0]
            i = i[1:]
            for p in itertools.permutations(i):
                p = (u,) + p
                a[p] = v
        # print(">>", a.shape)
        # a = np.transpose(a, list(range(1, a.ndim)) + [0]) # needs to be innermost I guess...
        # print(">", a.shape)
        return a

    @classmethod
    def parse_freqs_line(cls, line):
        """
        **LLM Docstring**

        Parse a whitespace-separated line of frequency values into a NumPy array.

        :param line: the raw line to parse
        :type line: str
        :return: the parsed frequencies, or `None` if the line was empty
        :rtype: np.ndarray | None
        """
        data = [float(x) for x in line.split()]
        if len(data) > 0:
            return np.array(data)
        else:
            return None

    @classmethod
    def parse_modes_line(cls, line, nmodes):
        """
        **LLM Docstring**

        Parse a whitespace-separated, flattened block of mode-matrix values into a `(nmodes, ncols)` array, inferring the number of columns from the total value count and the known number of modes.

        :param line: the raw (possibly multi-line, joined) block of values to parse
        :type line: str
        :param nmodes: the number of modes (rows, before transposing) the flattened data should reshape into
        :type nmodes: int
        :return: the parsed, transposed mode matrix, or `None` if the line was empty
        :rtype: np.ndarray | None
        """
        data = [float(x) for x in line.split()]
        if len(data) > 0:
            l = len(data)
            n = int(l/nmodes)
            return np.array(data).reshape(nmodes, n).T
        else:
            return None

    @classmethod
    def _parse_modes(cls, line_iter, energy_units=None):
        """
        **LLM Docstring**

        Parse the frequencies, mode matrix, and inverse mode matrix out of a sequence of file lines (separated into blank-line-delimited blocks), deriving the inverse from the mode matrix's transpose (with an appropriate unit conversion) if the file doesn't explicitly provide a third block.

        :param line_iter: an iterator over the raw lines to parse
        :type line_iter: Iterable[str]
        :param energy_units: the units the parsed frequencies are given in, used to derive the fallback inverse-matrix scaling; if `None`, units are inferred from the frequency magnitudes
        :type energy_units: str | None
        :return: `(freqs, L, Linv)` -- the frequencies, mode matrix, and its inverse
        :rtype: tuple[np.ndarray, np.ndarray, np.ndarray]
        """

        freqs = None
        L = None
        Linv = None

        block = []
        for line in line_iter:
            line = line.strip()
            if len(line) > 0:
                block.append(line)
            else:
                if len(block) > 0:
                    if freqs is None:
                        freqs = cls.parse_freqs_line(" ".join(block))
                        block = []
                    elif L is None:
                        L = cls.parse_modes_line(" ".join(block), len(freqs))
                        block = []
                    elif Linv is None:
                        Linv = cls.parse_modes_line(" ".join(block), L.shape[1])
                        block = []
                        break
        else:
            if len(block) > 0:
                Linv = cls.parse_modes_line(" ".join(block), L.shape[1])
            else:
                if energy_units is None:
                    if np.max(freqs) > 1:
                        conv = cls.convert("Wavenumbers", "Hartrees")
                    else:
                        conv = 1
                else:
                    conv = cls.convert(freqs, "Hartrees")
                freqs_conv = freqs * conv

                # raise Exception(freqs_conv, np.diag(L.T @ L))
                Linv = L.T #/ freqs[:, np.newaxis]

        return freqs, L, Linv
    @classmethod
    def parse_modes(cls, block, energy_units=None):
        """
        **LLM Docstring**

        Parse the frequencies/mode matrix/inverse from an Anne-format modes file, or the first file that exists among a list of candidate filenames.

        :param block: the file path (or raw file content), or an iterable of candidate file paths to try in order
        :type block: str | Iterable[str]
        :param energy_units: the units the frequencies are given in
        :type energy_units: str | None
        :return: `(freqs, L, Linv)`
        :rtype: tuple[np.ndarray, np.ndarray, np.ndarray]
        """
        if not isinstance(block, str):
            for file in block:
                if os.path.isfile(file):
                    return cls.parse_modes(file, energy_units=energy_units)
        if os.path.isfile(block):
            with open(block) as f:
                return cls._parse_modes(f, energy_units=energy_units)
        else:
            cls._check_file(block)
            return cls._parse_modes(block.splitlines(), energy_units=energy_units)


    @classmethod
    def parse_coords(cls, block):
        """
        **LLM Docstring**

        Parse a Cartesian-coordinates data file (or its raw string content) into an `(natoms, 3)` array.

        :param block: the file path, or the raw file content as a string
        :type block: str
        :return: the parsed coordinates
        :rtype: np.ndarray
        """
        coords = []
        if os.path.isfile(block):
            with open(block) as f:
                for line in f:
                    line = line.strip()
                    if len(line) > 0:
                        coords.append([float(x) for x in line.split()])
        else:
            cls._check_file(block)
            for line in block.splitlines():
                line = line.strip()
                if len(line) > 0:
                    coords.append([float(x) for x in line.split()])
        return np.array(coords)

    @classmethod
    def parse_atoms(cls, block):
        """
        **LLM Docstring**

        Parse an atomic-number data file (or its raw string content) into a list of element symbols.

        :param block: the file path, or the raw file content as a string
        :type block: str
        :return: the parsed element symbols
        :rtype: list[str]
        """
        coords = []
        if os.path.isfile(block):
            with open(block) as f:
                for line in f:
                    line = line.strip()
                    if len(line) > 0:
                        try:
                            coords.extend([int(x) for x in line.split()])
                        except ValueError:
                            pass
        else:
            cls._check_file(block)
            for line in block.splitlines():
                line = line.strip()
                if len(line) > 0:
                    try:
                        coords.extend([int(x) for x in line.split()])
                    except ValueError:
                        pass
        return [AtomData[x]["Symbol"] for x in coords]

    @classmethod
    def parse_masses(cls, block):
        """
        **LLM Docstring**

        Parse a masses data file (or its raw string content) into a list of floating-point mass values.

        :param block: the file path, or the raw file content as a string
        :type block: str
        :return: the parsed masses
        :rtype: list[float]
        """
        coords = []
        if os.path.isfile(block):
            with open(block) as f:
                for line in f:
                    line = line.strip()
                    if len(line) > 0:
                        try:
                            coords.extend([float(x) for x in line.split()])
                        except ValueError:
                            pass
        else:
            cls._check_file(block)
            for line in block.splitlines():
                line = line.strip()
                if len(line) > 0:
                    try:
                        coords.extend([float(x) for x in line.split()])
                    except ValueError:
                        pass
        return coords

    @classmethod
    def parse_zmatrix(cls, block):
        """
        **LLM Docstring**

        Parse a Z-matrix connectivity data file (or its raw string content) into a standard `(natoms, 4)` Z-matrix ordering array, prepending a placeholder dummy-origin row and padding each atom's row out to 4 columns (dropping a redundant 4th input column, if present).

        :param block: the file path, or the raw file content as a string
        :type block: str
        :return: the parsed Z-matrix ordering array
        :rtype: np.ndarray
        """
        _ = 10000
        zmat = [[0, _, _, _]]
        n = 1
        if os.path.isfile(block):
            with open(block) as f:
                for line in f:
                    line = line.strip()
                    if len(line) > 0:
                        split = line.split()
                        if len(split) == 4:
                            split = split[:3]
                        zmat.append([n] + [int(x)-1 for x in split] + [_]*(3-len(split)))
                        n += 1
                    elif len(zmat) > 1:
                        break
        else:
            cls._check_file(block)
            for line in block.splitlines():
                line = line.strip()
                if len(line) > 0:
                    split = line.split()
                    if len(split) == 4:
                        split = split[:3]
                    zmat.append([n] + [int(x) - 1 for x in split] + [_] * (3 - len(split)))
                    n += 1
                elif len(zmat) > 1:
                    break
        return np.array(zmat)

    @classmethod
    def standard_sorting(cls, zmat):
        """
        converts from [r1, r2, r3, ..., a1, a2, ..., t1, t2, ...] coords
        to standard zmat coords
        :param zmat:
        :type zmat:
        :return:
        :rtype:
        """
        if zmat is None:
            return None
        nats = len(zmat)
        ncoords = 3*nats - 6
        if nats < 4:
            return None
        else:
            r_coords = [0, 1, 3]
            a_coords = [2, 4]
            t_coords = [5]
            if nats > 4:
                extra = np.arange(6, ncoords+1)
                r_coords += extra[::4].tolist()
                a_coords += extra[1::4].tolist()
                t_coords += extra[2::4].tolist()
            return np.argsort(np.concatenate([r_coords, a_coords, t_coords]))

    @classmethod
    def get_internal_FG(cls, freqs, modes, inv, sorting=None):
        """
        **LLM Docstring**

        Build the internal-coordinate force-constant (`F`) and kinetic-energy (`G`) matrices from a set of normal-mode frequencies and (mass-weighted, dimensionless) mode/inverse matrices, optionally reordering both to a standard coordinate ordering.

        :param freqs: the mode frequencies
        :type freqs: np.ndarray
        :param modes: the mode matrix (frequency-undimensionalized inside this method)
        :type modes: np.ndarray
        :param inv: the inverse mode matrix
        :type inv: np.ndarray
        :param sorting: a permutation to reorder the resulting `F`/`G` matrices' rows/columns
        :type sorting: np.ndarray | None
        :return: `(F, G)` -- the internal-coordinate force-constant and kinetic-energy matrices
        :rtype: tuple[np.ndarray, np.ndarray]
        """
        modes = modes.T * np.sqrt(freqs)[:, np.newaxis]
        inv = inv.T / np.sqrt(freqs)[np.newaxis, :]
        G = np.dot(modes.T, modes)
        # print(np.dot(modes, modes.T))
        # print(np.dot(modes.T, modes))
        F = np.dot(np.dot(inv, np.diag(freqs ** 2)), inv.T)
        if sorting is not None:
            G = G[np.ix_(sorting, sorting)]
            # print(G)
            # print(np.round(F*219465))
            F = F[np.ix_(sorting, sorting)]
            # print(F)
        return F, G

    @classmethod
    def renormalize_modes(cls, freqs, modes, inv, sorting=None, type=2):
        """
        **LLM Docstring**

        Re-derive a set of normal modes (with a chosen dimensionality convention) from the internal-coordinate `F`/`G` matrices, via a generalized eigenvalue solve, optionally reordering to a standard coordinate ordering first.

        :param freqs: the original mode frequencies
        :type freqs: np.ndarray
        :param modes: the original mode matrix
        :type modes: np.ndarray
        :param inv: the original inverse mode matrix
        :type inv: np.ndarray
        :param sorting: a permutation to reorder the coordinates before re-solving
        :type sorting: np.ndarray | None
        :param type: the mode-dimensionality convention: `0` to just reorder/transpose the given matrices directly, `1`/`2` to re-solve the generalized eigenproblem `F v = freq^2 G v` (in the `G^-1`-inverted or standard form, respectively)
        :type type: int
        :return: `(freq, modes, inv)` -- the (square-rooted) frequencies and the renormalized mode/inverse matrices
        :rtype: tuple[np.ndarray, np.ndarray, np.ndarray]
        """
        if type == 0:
            if sorting is not None:
                om = inv
                modes = modes[sorting, :]
                inv = inv[:, sorting]
            modes, inv = inv.T, modes.T
            freq = freqs
        else:
            F, G = cls.get_internal_FG(freqs, modes, inv, sorting=sorting)
            if type==1:
                G = np.linalg.inv(G)
            freq, modes = scipy.linalg.eigh(F, G, type=type)
            if type == 2:
                modes = modes * np.sqrt(freqs)[np.newaxis, :]
                inv = np.linalg.inv(modes)
            else:
                inv = (modes.T / np.sqrt(freqs)[:, np.newaxis])
                modes = np.linalg.inv(inv)
        return np.sqrt(freq), modes, inv

    @classmethod
    def rerotate_force_field(cls, old_inv, new_modes, old_field, dim_skips=0, sorting=None):
        """
        **LLM Docstring**

        Re-express a force-field expansion (a list of derivative tensors) from one mode basis to another, by first rotating every non-skipped axis back through the old inverse-mode matrix (into internal coordinates) and optionally reordering, then rotating forward again through the new mode matrix.

        :param old_inv: the inverse mode matrix to rotate the old basis's derivative axes back through
        :type old_inv: np.ndarray
        :param new_modes: the (transposed) new mode matrix to rotate the intermediate (internal-coordinate) tensors forward through
        :type new_modes: np.ndarray
        :param old_field: the force-field expansion (list of derivative tensors) in the old mode basis
        :type old_field: list[np.ndarray]
        :param dim_skips: number of trailing axes to leave untouched by the rotation (e.g. a leading Cartesian-component axis)
        :type dim_skips: int
        :param sorting: a permutation to reorder the intermediate (internal-coordinate) tensor axes
        :type sorting: np.ndarray | None
        :return: `(new_field, mid_field)` -- the re-expressed force field in the new mode basis, and the intermediate internal-coordinate-basis force field
        :rtype: tuple[list[np.ndarray], list[np.ndarray]]
        """
        mid_field = []
        final = -1 - dim_skips
        for f in old_field:
            for i in range(f.ndim - dim_skips):
                f = np.tensordot(old_inv, f, axes=[1, final])
                # print(np.round(f*219465))
            if sorting is not None:
                f = f[np.ix_(*(sorting,)*(f.ndim - dim_skips) )]
                # print(np.round(f*219465))
            mid_field.append(f)
        new_field = []
        for f in mid_field:
            for i in range(f.ndim - dim_skips):
                f = np.tensordot(new_modes, f, axes=[1, final])
            new_field.append(f)
        return new_field, mid_field

    @classmethod
    def reexpress_normal_modes(cls, base_modes, old_field, dipole, sorting=None, type=2):
        """
        **LLM Docstring**

        Re-express a potential (and, optionally, dipole) expansion from one normal-mode basis into a renormalized one, via `renormalize_modes` followed by `rerotate_force_field`.

        :param base_modes: the `(freqs, modes, inv)` triple describing the original mode basis
        :type base_modes: tuple
        :param old_field: the potential-energy expansion (force constants) in the original mode basis
        :type old_field: list[np.ndarray]
        :param dipole: the dipole-derivative expansion (one list per Cartesian component) in the original mode basis, or `None`
        :type dipole: list[list[np.ndarray]] | None
        :param sorting: a permutation to reorder the intermediate internal-coordinate axes
        :type sorting: np.ndarray | None
        :param type: the mode-dimensionality convention forwarded to `renormalize_modes`
        :type type: int
        :return: `((freq, matrix, inv), potential_terms, dipole)` -- the renormalized mode data, the re-expressed potential terms, and the re-expressed dipole terms (or `None`)
        :rtype: tuple
        """
        freq, matrix, inv = cls.renormalize_modes(*base_modes, sorting=sorting, type=type)
        potential_terms = cls.rerotate_force_field(
            base_modes[1],
            matrix.T,
            old_field,
            sorting=sorting
        )[0]
        if dipole is not None:
            # print(dipole[0].shape, base_modes[1].shape, matrix.shape)
            dipole = [
                    [0] + cls.rerotate_force_field(
                        base_modes[1],
                        matrix.T,
                        # /np.sqrt(freq)[np.newaxis, :],  # we divide by the sqrt of the frequencies to get the units to work
                        [d[a] for d in dipole],
                        sorting=sorting,
                        dim_skips=1
                        # [
                        #     np.diag(freq),  # in the file I was given the frequencies were in Hartree
                        #     cubics * helpers.convert("Wavenumbers", "Hartrees"),
                        #     quartics * helpers.convert("Wavenumbers", "Hartrees")
                        # ]
                    )[0]
            for a in range(3)
            ]
            # dipole = [np.zeros(3)] + dipole
        return (freq, matrix, inv), potential_terms, dipole

    # @classmethod
    # def rephase_normal_modes(cls, ...):

    convert = UnitsData.convert
    @staticmethod
    def mass(atom):
        """
        **LLM Docstring**

        Look up an atom's mass (in atomic units) from its element symbol.

        :param atom: the element symbol
        :type atom: str
        :return: the atom's mass, converted from atomic mass units to atomic units
        :rtype: float
        """
        return AtomData[atom]["Mass"] * UnitsData.convert("AtomicMassUnits", "AtomicUnitOfMass")

    @classmethod
    def extract_term_lists(cls, checkpoint, terms, skip_dimensions=0, threshold=0, aggregator=None):
        """
        **LLM Docstring**

        Read a set of stored expansion terms out of a checkpoint file and flatten each one into a list of `(index..., value)` rows -- restricted to non-redundant (sorted) index combinations and, optionally, thresholded to only significant values -- for later text-file export.

        :param checkpoint: the checkpoint file path to read from
        :type checkpoint: str
        :param terms: the checkpoint key naming the expansion to extract
        :type terms: str
        :param skip_dimensions: number of leading tensor axes to exclude from the symmetry/threshold filtering (e.g. a leading Cartesian-component axis)
        :type skip_dimensions: int
        :param threshold: minimum absolute value required for an entry to be included; `0` includes everything
        :type threshold: float
        :param aggregator: an optional function to transform the raw list of stored term tensors before flattening (e.g. to reassemble dipole components)
        :type aggregator: callable | None
        :return: a list, one entry per expansion order, of flattened `(idx1, idx2, ..., value)` row lists (1-indexed)
        :rtype: list[list[tuple]]
        """
        from McUtils.Scaffolding import Checkpointer

        data = Checkpointer.from_file(checkpoint)
        terms = data[terms]
        if aggregator is not None:
            terms = aggregator(terms)

        term_files = []
        for t in terms:
            term_list = []
            ndim = t.ndim - skip_dimensions
            use_t = threshold<=0
            for idx in np.ndindex(*t.shape):
                if (use_t or np.abs(t[idx]) > threshold) and all(idx[i] <= idx[i+1] for i in range(skip_dimensions, ndim-1)):
                    term_list.append(tuple(i+1 for i in idx) + (t[idx],))
            term_files.append(term_list)
        return term_files

    @classmethod
    def write_term_lists(cls, terms, file_template=None, int_fmt="{:>3.0f}", float_fmt="{:>16.8e}", index_function=None):
        """
        **LLM Docstring**

        Write a set of flattened term-list data (as produced by `extract_term_lists`) out to text files (or in-memory string buffers, if no file template is given), one file per expansion order.

        :param terms: the per-order flattened term-list data to write
        :type terms: list[list[tuple]]
        :param file_template: a filename template (with a single `{}` placeholder for the order index) to write each order's file to; if `None`, an in-memory `io.StringIO` is used instead
        :type file_template: str | None
        :param int_fmt: the format string used for integer-valued columns (indices)
        :type int_fmt: str
        :param float_fmt: the format string used for floating-point-valued columns
        :type float_fmt: str
        :param index_function: a function mapping the order index to the value substituted into `file_template`; identity by default
        :type index_function: callable | None
        :return: the list of written file paths (or in-memory `StringIO` buffers), one per order
        :rtype: list
        """
        import io

        res = []
        if index_function is None:
            index_function = lambda i:i
        for i, t in enumerate(terms):
            if file_template is None:
                file = io.StringIO()
            else:
                file = file_template.format_tex(index_function(i))
            with file if file_template is None else open(file, 'w+') as out:
                out.writelines(
                    " ".join((int_fmt if nput.is_int(x) else float_fmt).format(x) for x in row)+"\n"
                    for row in t
                )
            res.append(file)
        return res

    @classmethod
    def extract_terms(cls, chk, out, terms, default_output='output.hdf5', aggregator=None, index_function=None, skip_dimensions=0):
        """
        **LLM Docstring**

        Extract and write out a named expansion's terms from a checkpoint (or a directory containing a default-named checkpoint file), via `extract_term_lists` and `write_term_lists`.

        :param chk: the checkpoint file path, or a directory containing `default_output`
        :type chk: str
        :param out: the output filename template
        :type out: str
        :param terms: the checkpoint key naming the expansion to extract
        :type terms: str
        :param default_output: the default checkpoint filename to look for within `chk` if it's a directory
        :type default_output: str
        :param aggregator: an optional function to transform the raw term data before flattening
        :type aggregator: callable | None
        :param index_function: a function mapping the order index to the value substituted into the output filename template
        :type index_function: callable | None
        :param skip_dimensions: number of leading tensor axes to exclude from symmetry filtering
        :type skip_dimensions: int
        :return: the list of written output files/buffers
        :rtype: list
        """
        if os.path.isdir(chk):
            woof = os.getcwd()
            try:
                os.chdir(chk)
                return cls.write_term_lists(
                    cls.extract_term_lists(default_output, terms, aggregator=aggregator, skip_dimensions=skip_dimensions),
                    file_template=out,
                    index_function=index_function
                )
            finally:
                os.chdir(woof)
        else:
            return cls.write_term_lists(
                cls.extract_term_lists(chk, terms, aggregator=aggregator, skip_dimensions=skip_dimensions),
                file_template=out,
                index_function=index_function
            )
    @classmethod
    def extract_potential(cls, chk, out='potential_expansion_{}.dat'):
        """
        **LLM Docstring**

        Extract and write out the potential-energy expansion terms from a checkpoint, via `extract_terms`.

        :param chk: the checkpoint file path or directory
        :type chk: str
        :param out: the output filename template
        :type out: str
        :return: the list of written output files/buffers
        :rtype: list
        """
        return cls.extract_terms(chk, out, 'potential_terms', index_function=lambda i:i+2)
    @classmethod
    def extract_gmatrix(cls, chk, out='gmatrix_expansion_{}.dat'):
        """
        **LLM Docstring**

        Extract and write out the G-matrix expansion terms from a checkpoint, via `extract_terms`.

        :param chk: the checkpoint file path or directory
        :type chk: str
        :param out: the output filename template
        :type out: str
        :return: the list of written output files/buffers
        :rtype: list
        """
        return cls.extract_terms(chk, out, 'gmatrix_terms')
    @classmethod
    def extract_dipole_expansion(cls, chk, out='dipole_expansion_{}.dat'):
        """
        **LLM Docstring**

        Extract and write out the dipole-derivative expansion terms from a checkpoint, via `extract_terms`, first regrouping the per-axis (`x`/`y`/`z`) stored terms into single per-order tensors with a leading Cartesian-component axis.

        :param chk: the checkpoint file path or directory
        :type chk: str
        :param out: the output filename template
        :type out: str
        :return: the list of written output files/buffers
        :rtype: list
        """
        def agg(terms):
            """
            **LLM Docstring**

            Regroup the per-axis (`x`/`y`/`z`) stored dipole-term dict into a list of per-order tensors, each with the Cartesian-component axis first.

            :param terms: the dict of per-axis term lists (keyed `'x'`, `'y'`, `'z'`), from the enclosing scope
            :type terms: dict
            :return: the list of per-order, Cartesian-component-first tensors
            :rtype: list[np.ndarray]
            """
            return [
                np.array([terms[a][i] for a in ['x', 'y', 'z']])
                for i in range(len(terms['x']))
            ]
        return cls.extract_terms(chk, out, 'dipole_terms', aggregator=agg, skip_dimensions=1)

    @classmethod
    def run_anne_job(cls,
                     base_dir,
                     states=2,
                     initial_states=0,
                     # operators=[{'coords':[[0, 1], ... ,...]}], # coords_zero, coords_first, coords_second <-
                     calculate_intensities=None,
                     return_analyzer=False,
                     return_runner=False,
                     modes_file=('nm_int.dat', 'modes.dat'),
                     atoms_file='atom.dat',
                     masses_file='mass.dat',
                     coords_file='cart_ref.dat',
                     zmat_file='z_mat.dat',
                     potential_files=('cub.dat', 'quart.dat', 'quintic.dat', 'sextic.dat'),
                     dipole_files=('lin_dip.dat', 'quad_dip.dat', "cub_dip.dat", "quart_dip.dat", 'quintic_dip.dat'),
                     coordinate_transformation=None,
                     coordinate_transformation_file='coordinate_transformation.py',
                     results_file=None,#'output.hdf5',
                     order=None,
                     expansion_order=None,
                     energy_units=None,
                     normalization_type=0,
                     **opts
                     ):
        """
        **LLM Docstring**

        Run a full VPT calculation from a directory of Anne-format input files (normal modes, atoms, masses, coordinates, Z-matrix, potential/dipole expansions, and an optional custom coordinate transformation), parsing and re-expressing the inputs as needed before dispatching to `VPTRunner.construct`/`run_simple` or `VPTAnalyzer.run_VPT`.

        :param base_dir: the directory containing the Anne-format input files (or `None`/`"."` to use the current directory)
        :type base_dir: str | None
        :param states: the target states (or quanta cutoff) to compute
        :type states: int | Iterable
        :param initial_states: the initial states to compute transitions from
        :type initial_states: int | Iterable
        :param calculate_intensities: whether to compute IR intensities; defaults to whether dipole data is available
        :type calculate_intensities: bool | None
        :param return_analyzer: whether to run via `VPTAnalyzer.run_VPT` and return an analyzer
        :type return_analyzer: bool
        :param return_runner: whether to run via `VPTRunner.construct` and return the constructed runner (without running)
        :type return_runner: bool
        :param modes_file: the normal-modes input file(s), tried in order
        :type modes_file: str | tuple
        :param atoms_file: the atoms input file
        :type atoms_file: str
        :param masses_file: the masses input file
        :type masses_file: str
        :param coords_file: the Cartesian-coordinates input file
        :type coords_file: str
        :param zmat_file: the Z-matrix input file
        :type zmat_file: str | None
        :param potential_files: the potential-derivative input files
        :type potential_files: tuple
        :param dipole_files: the dipole-derivative input files
        :type dipole_files: tuple
        :param coordinate_transformation: an explicit `[conversion, inverse]` coordinate-transformation function pair
        :type coordinate_transformation: list | None
        :param coordinate_transformation_file: a Python module file defining `conversion`/`inverse` functions, used if `coordinate_transformation` isn't given
        :type coordinate_transformation_file: str
        :param results_file: where to store the results checkpoint
        :type results_file: str | None
        :param order: the perturbation-theory order
        :type order: int | None
        :param expansion_order: the per-term expansion orders
        :type expansion_order: int | dict | None
        :param energy_units: the units the input energies/frequencies are given in; inferred from magnitude if not given
        :type energy_units: str | None
        :param normalization_type: which mode-renormalization convention to use when re-expressing into internal coordinates
        :type normalization_type: int
        :param opts: extra options forwarded to the underlying runner/analyzer
        :type opts: dict
        :return: the run results (wavefunctions, analyzer, or runner, depending on `return_analyzer`/`return_runner`)
        :rtype: object
        :raises ValueError: if `coordinate_transformation` is given without both a conversion and inverse function
        """
        from .Analyzer import VPTAnalyzer

        og_dir = os.getcwd()
        if base_dir is not None and base_dir == ".":
            base_dir = None
        try:
            if base_dir is not None:
                os.chdir(base_dir)

            base_freqs, base_mat, base_inv = cls.parse_modes(modes_file)
            if energy_units is None:
                if np.max(base_freqs) > 1:
                    conv = cls.convert("Wavenumbers", "Hartrees")
                else:
                    conv = 1
            else:
                conv = cls.convert(energy_units, "Hartrees")
            base_freqs *= conv
            potential = [cls.parse_tensor(f) for f in potential_files if os.path.isfile(f)]
            if energy_units is None:
                if max(np.max(np.abs(x)) for x in potential) > 1:
                    conv = cls.convert("Wavenumbers", "Hartrees")
                else:
                    conv = 1
            else:
                conv = cls.convert(energy_units, "Hartrees")
            potential = [t * conv for t in potential]
            if os.path.exists(masses_file):
                masses = cls.parse_masses(masses_file)
            else:
                masses = None
            if masses is not None:
                masses = np.asanyarray(masses)
            #     if np.min(np.abs(masses)) < 100:
            #         masses = cls.convert('AtomicMassUnits', 'AtomicUnitOfMass')*masses
            if masses is None or os.path.isfile(atoms_file):
                atoms = cls.parse_atoms(atoms_file)
            else:
                atoms = ['H']*len(masses)
            coords = cls.parse_coords(coords_file)
            if zmat_file is None:
                zmat = None
            else:
                if os.path.isfile(zmat_file):
                    zmat = cls.parse_zmatrix(zmat_file)
                else:
                    zmat = None
            sorting = cls.standard_sorting(zmat)  # we need to re-sort our internal coordinates
            if coordinate_transformation is None:
                if os.path.isfile(coordinate_transformation_file):
                    tf_mod = ModuleLoader().load(coordinate_transformation_file)
                    if not hasattr(tf_mod, 'conversion') or not hasattr(tf_mod, 'inverse'):
                        raise ValueError("Coordinate transformation module {} needs both '{}' and '{}' methods".format(
                            coordinate_transformation_file,
                            'conversion',
                            'inverse'
                        ))
                    coordinate_transformation = [tf_mod.conversion, tf_mod.inverse]
            if coordinate_transformation is not None:
                if callable(coordinate_transformation) or len(coordinate_transformation) != 2:
                    raise ValueError("need both a coordinate transformation and inverse passed like `[tf, inv]`")
                zmat = {
                    'zmatrix':zmat,
                    'conversion':coordinate_transformation[0],
                    'inverse':coordinate_transformation[1]
                }
            if os.path.exists(dipole_files[0]):
                dipole_terms = [cls.parse_dipole_tensor(f) for f in dipole_files if os.path.isfile(f)]
                # if energy_units is None:
                #     if np.max(np.abs(potential[0])) > 1:
                #         conv = cls.convert("Wavenumbers", "Hartrees")
                #     else:
                #         conv = 1
                # else:
                #     conv = cls.convert(energy_units, "Hartrees")
            else:
                dipole_terms = None
            # raise Exception(sorting)
            if zmat is not None:
                (freq, matrix, inv), potential_terms, dipole_terms = cls.reexpress_normal_modes(
                    (base_freqs, base_mat, base_inv),
                    [np.diag(base_freqs)] + potential,
                    dipole_terms,
                    sorting=sorting,
                    type=normalization_type
                )
            else:
                freq, matrix, inv = base_freqs, base_mat, base_inv
                potential_terms = [np.diag(base_freqs)] + potential
                    # print(dipole[0].shape, base_modes[1].shape, matrix.shape)
                dipole_terms = [
                    [0] + [d[a] for d in dipole_terms]
                    for a in range(3)
                ]
            # if type == 0:
            #     # (freq, matrix, inv) = (base_freqs, base_mat, base_inv)
            #     potential_terms = [np.diag(base_freqs)] + potential
            # if dipole_terms is not None:
            #     dipole_terms = [
            #         [0] + [d[a] for d in dipole_terms]
            #         for a in range(3)
            #     ]

            if calculate_intensities is None:
                calculate_intensities = dipole_terms is not None

            # raise Exception(np.diag(potential_terms[0]) * UnitsData.convert("Hartrees", "Wavenumbers"), freq*UnitsData.convert("Hartrees", "Wavenumbers"))
            if return_analyzer:
                runner = lambda *a, **kw:VPTAnalyzer.run_VPT(*a, calculate_intensities=calculate_intensities, **kw)
            elif return_runner:
                runner = VPTRunner.construct
            else:
                runner = lambda *a, **kw:VPTRunner.run_simple(*a, calculate_intensities=calculate_intensities, **kw)

            if expansion_order is None:
                expansion_order = {}
            if isinstance(expansion_order, dict):
                if 'potential' not in expansion_order:
                    expansion_order['potential'] = len(potential_terms) - 1
                if 'kinetic' not in expansion_order:
                    expansion_order['kinetic'] = 2
                if dipole_terms is not None and 'dipole' not in expansion_order:
                    expansion_order['dipole'] = len(dipole_terms[0]) - 2
            if order is None:
                if nput.is_int(expansion_order):
                    if expansion_order > 2:
                        order = expansion_order
                    else:
                        order = 2
                else:
                    order = expansion_order['potential']

            res = runner(
                [atoms, coords, dict(masses=masses)],
                states,
                initial_states=initial_states,
                modes={
                    "freqs": freq,
                    "matrix": matrix,
                    "inverse": inv
                },
                potential_terms=potential_terms,
                dipole_terms=dipole_terms,
                internals=zmat,
                order=order,
                expansion_order=expansion_order,
                results=results_file,
                **opts
            )
            if return_analyzer:
                res.print_output_tables(
                    print_intensities=calculate_intensities,
                    print_energies=not calculate_intensities
                )

        finally:
            os.chdir(og_dir)

        return res
    @classmethod
    def run_fchk_job(cls,
                     base_dir,
                     states=2,
                     calculate_intensities=None,
                     return_analyzer=False,
                     return_runner=False,
                     # modes_file='nm_int.dat',
                     # atoms_file='atom.dat',
                     # masses_file='mass.dat',
                     # coords_file='cart_ref.dat',
                     zmat_file='z_mat.dat',
                     # potential_files=('cub.dat', 'quart.dat', 'quintic.dat', 'sextic.dat'),
                     # dipole_files=('lin_dip.dat', 'quad_dip.dat', "cub_dip.dat", "quart_dip.dat", 'quintic_dip.dat'),
                     fchk_file='fchk.fchk',
                     results_file='output.hdf5',
                     **opts
                     ):
        """
        **LLM Docstring**

        Run a VPT calculation using a Gaussian FChk file for the molecule/potential/dipole data, together with an optional Z-matrix file for the internal-coordinate specification, dispatching to `VPTRunner.construct`/`run_simple` or `VPTAnalyzer.run_VPT`.

        :param base_dir: the directory containing the FChk (and optional Z-matrix) file
        :type base_dir: str
        :param states: the target states (or quanta cutoff) to compute
        :type states: int | Iterable
        :param calculate_intensities: whether to compute IR intensities
        :type calculate_intensities: bool | None
        :param return_analyzer: whether to run via `VPTAnalyzer.run_VPT` and return an analyzer
        :type return_analyzer: bool
        :param return_runner: whether to run via `VPTRunner.construct` and return the constructed runner (without running)
        :type return_runner: bool
        :param zmat_file: the Z-matrix input file; if missing, Cartesian coordinates are used directly
        :type zmat_file: str | None
        :param fchk_file: the Gaussian FChk file to load the molecule/potential/dipole data from
        :type fchk_file: str
        :param results_file: where to store the results checkpoint
        :type results_file: str
        :param opts: extra options forwarded to the underlying runner/analyzer
        :type opts: dict
        :return: the run results (wavefunctions, analyzer, or runner, depending on `return_analyzer`/`return_runner`)
        :rtype: object
        """
        from .Analyzer import VPTAnalyzer

        curdir = os.getcwd()
        try:
            os.chdir(base_dir)

            if return_analyzer:
                runner = lambda *a, **kw:VPTAnalyzer.run_VPT(*a, calculate_intensities=calculate_intensities, **kw)
            elif return_runner:
                runner = VPTRunner.construct
            else:
                runner = lambda *a, **kw:VPTRunner.run_simple(*a, calculate_intensities=calculate_intensities, **kw)
            # raise Exception([a.shape for a in dipole_terms])

            if zmat_file is None:
                zmat = None
            else:
                if os.path.isfile(zmat_file):
                    zmat = cls.parse_zmatrix(zmat_file)
                else:
                    zmat = None

            res = runner(
                fchk_file,
                states,
                internals=zmat,
                results=results_file,
                **opts
            )
            if return_analyzer:
                res.print_output_tables(
                    print_intensities=calculate_intensities,
                    print_energies=not calculate_intensities
                )

        finally:
            os.chdir(curdir)

    @classmethod
    def get_internal_expansion(cls, fchk, internals, states=2, **opts):
        """
        **LLM Docstring**

        Build a throwaway `VPTRunner` for a given FChk file and internal-coordinate specification, purely to extract the resulting internal-coordinate potential/kinetic expansion and mode transformation data (without running the full perturbation theory).

        :param fchk: the Gaussian FChk file to load
        :type fchk: str
        :param internals: the internal-coordinate (Z-matrix) specification to use
        :type internals: object
        :param states: the (nominal) target states used to construct the throwaway runner
        :type states: int | Iterable
        :param opts: extra options forwarded to `VPTRunner.construct`
        :type opts: dict
        :return: a dict with `'runner'`, `'freqs'`, `'molecule'`, `'kinetic'`, `'potential'`, `'modes'`, `'states'`, `'fchk'`, and `'zmatrix'` entries describing the extracted internal-coordinate expansion
        :rtype: dict
        """
        test_runner, _ = VPTRunner.construct(
            fchk,
            states,
            internals=internals,
            logger=False
        )
        test_freqs = test_runner.hamiltonian.modes.freqs
        test_V = test_runner.hamiltonian.V_terms
        test_modes = test_V.internal_L_matrix
        test_inver = test_V.internal_L_inverse
        return {
            "runner":test_runner,
            "freqs":test_freqs,
            "molecule":test_runner.hamiltonian.molecule,
            "kinetic":test_runner.hamiltonian.G_terms,
            "potential":test_V,
            "modes":[test_modes, test_inver],
            "states":states,
            "fchk":fchk,
            "zmatrix":internals
        }

    @classmethod
    def run_internal_expansion(cls, expansion_data, calculate_intensities=False, **opts):
        """
        **LLM Docstring**

        Run a VPT calculation directly from a previously extracted internal-coordinate expansion (as produced by `get_internal_expansion`), reusing its modes and truncated (harmonic/cubic/quartic) potential expansion.

        :param expansion_data: the expansion data dict, as returned by `get_internal_expansion`
        :type expansion_data: dict
        :param calculate_intensities: whether to compute IR intensities
        :type calculate_intensities: bool
        :param opts: accepted for interface consistency but not used in this method's body
        :type opts: dict
        :return: the computed VPT wavefunctions
        :rtype: PerturbationTheoryWavefunctions
        """
        test_V = expansion_data['potential']
        return VPTRunner.run_simple(
            expansion_data['fchk'],
            expansion_data['states'],
            modes={
                "freqs": expansion_data['freqs'],
                "matrix": expansion_data['modes'][0],
                "inverse": expansion_data['modes'][1]
            },
            internals=expansion_data['zmatrix'],
            potential_terms=[test_V[0], test_V[1], test_V[2]],
            undimensionalize_normal_modes=False,
            calculate_intensities=calculate_intensities
        )

    # @classmethod
    # def make_nt_polyad(cls, nt):  #this should be of the form num of quanta give same E
    #     results=[]
    #     for i in range(len(nt)):
    #         for j in range(i+1,len(nt)):
    #             a=nt[i]
    #             b=nt[j]
    #             if a <= 0 or b <= 0:
    #                 continue  # this skips to the next step in the loop
    #             if a>b:
    #                 a, b = b, a
    #                 i, j = j, i
    #             if b%a==0:
    #                 b=b//a
    #                 a=1
    #             baselist=[0]*len(nt)
    #             baselist[i]=a
    #             twolist=[0]*len(nt)
    #             twolist[j]=b
    #             results.append([baselist,twolist])
    #     return results

VPTRunner.helpers = AnneInputHelpers


class MultiVPTStateSpace:
    """
    Generalizes a VPTStateSpace to pairs of initial and final spaces
    """
    def __init__(self, state_space_pairs,
                 system=None,
                 degeneracy_specs=None,
                 evaluator=None,
                 **opts
                 ):
        """
        **LLM Docstring**

        Build a collection of `(initial, target)` `VPTStateSpace` pairs sharing a common system, resolving each pair's spec, merging any per-pair degenerate-state groupings that overlap across pairs into a single consistent set (re-including the merged groups' states into every affected pair), and computing a flattened union of all states/degenerate-state pairs across the whole collection.

        :param state_space_pairs: the `(initial, target)` state-space specs, or a bare single target-state spec (paired with the ground state `0`)
        :type state_space_pairs: object | list[list]
        :param system: the system (molecule/mode context) the states are defined relative to
        :type system: VPTSystem | None
        :param degeneracy_specs: the degeneracy specification(s) to apply when resolving each `VPTStateSpace`
        :type degeneracy_specs: object | None
        :param evaluator: an evaluator to forward to `VPTStateSpace.from_system_and_spec` for degeneracy handling
        :type evaluator: object | None
        :param opts: extra options forwarded to `VPTStateSpace.from_system_and_spec`
        :type opts: dict
        :return: None
        :rtype: None
        """
        if (
                nput.is_numeric(state_space_pairs)
                or isinstance(state_space_pairs, VPTStateSpace)
                or all(nput.is_numeric(o) for o in state_space_pairs[0])
        ):
            state_space_pairs = [[0, state_space_pairs]]

        state_space_pairs = [
            [
                VPTStateSpace.from_system_and_spec(system,
                                                   [initial_space]
                                                        if not nput.is_numeric(initial_space) and nput.is_numeric(initial_space[0]) else
                                                   initial_space,
                                                   degeneracy_specs=degeneracy_specs,
                                                   evaluator=evaluator,
                                                   **opts),
                VPTStateSpace.from_system_and_spec(system,
                                                   target_space,
                                                   degeneracy_specs=degeneracy_specs,
                                                   evaluator=evaluator,
                                                   **opts
                                                   )
            ]
            for initial_space, target_space in state_space_pairs
        ]

        self.space_pairs = state_space_pairs

        flat_states = np.unique(
            np.concatenate([
                s.state_list
                for pair in self.space_pairs
                for s in pair
            ]),
            axis=0
        )
        flat_space = VPTStateSpace(flat_states, system=system, degeneracy_specs=None, **opts)

        flat_deg_blocks = [
                s.degenerate_states
                for pair in self.space_pairs
                for s in pair
                if s.degenerate_states is not None
            ]
        flat_degs = np.unique(
            [
                p
                for pair in self.space_pairs
                for s in pair
                for p in (s.degenerate_pairs if s.degenerate_pairs is not None else [])
            ], axis=0
        )
        if len(flat_degs) == 0: flat_degs = None
        if len(flat_deg_blocks) == 0:
            flat_deg_blocks = None
        elif len(flat_deg_blocks) == 1:
            flat_deg_blocks = flat_deg_blocks[0]
        else:
            blocks_to_merge = [
                f
                for block in flat_deg_blocks
                for f in (block if block is not None else [])
                if len(f) > 1
            ]
            flat_deg_blocks = DegeneracySpec.merge_state_blocks(blocks_to_merge)

            basis = self.space_pairs[0][0].states.basis
            all_friends = [
                BasisStateSpace(
                    basis,
                    d
                )
                for d in flat_deg_blocks
            ]


            new_pairs = []
            for pair in self.space_pairs:
                pp = []
                for space in pair:
                    space = space.states
                    for friend in all_friends:
                        intersects = len(friend.intersection(space)) > 0
                        if intersects:
                            space = space.union(friend)
                    pp.append(VPTStateSpace(space))
                new_pairs.append(pp)
            self.space_pairs = new_pairs

        self.flat_space = flat_space
        self.flat_space.degenerate_states = flat_deg_blocks
        self.flat_space.degenerate_pairs = flat_degs
        self.degenerate_pairs = flat_degs
        self.degenerate_pairs_by_state = DegeneracySpec.state_specific_pairs(
            [] if flat_deg_blocks is None else flat_deg_blocks
        )

    @property
    def state_list_pairs(self):
        """
        **LLM Docstring**

        The `[initial_state_list, target_state_list]` pairs for every `(initial, target)` space pair in this collection.

        :return: the list of state-list pairs
        :rtype: list[list]
        """
        return [
            [init.state_list, target.state_list]
            for init, target in self.space_pairs
        ]
    # @property
    # def state_list(self):
    #     return self.flat_space.state_list
    # @property
    # def degenerate_pairs(self):
    #     return self.flat_space.degenerate_pairs
    # @property
    # def degenerate_states(self):
    #     return self.flat_space.degenerate_states



import contextlib, time

@contextlib.contextmanager
def _timed_vpt_step(logger, step, evaluator=None):
    """Report total phase time and separate compiled-backend work at normal verbosity."""
    before={} if evaluator is None else evaluator.compilation_statistics()
    logger.log_print("{step}: started",step=step,log_level=Logger.LogLevel.Normal)
    started=time.perf_counter();failed=False
    try:yield
    except BaseException:
        failed=True
        raise
    finally:
        logger.log_print("{step}: {status} after {elapsed:.3f}s",step=step,
            status='failed' if failed else 'completed',elapsed=time.perf_counter()-started,
            log_level=Logger.LogLevel.Normal)
        if evaluator is not None:
            after=evaluator.compilation_statistics()
            delta={key:after.get(key,0)-before.get(key,0) for key in
                ['requests','compilations','cache_hits','compilation_seconds','cache_lookup_seconds','preparation_seconds','evaluation_seconds']}
            logger.log_print("{step}: expression compilation {compilation_seconds:.3f}s ({compilations} new, {cache_hits} reused); cache lookup {cache_lookup_seconds:.3f}s; compiled preparation {preparation_seconds:.3f}s; numerical evaluation {evaluation_seconds:.3f}s",
                step=step,**delta,log_level=Logger.LogLevel.Normal)


class AnalyticVPTRunner:
    def __init__(self,
                 expansions,
                 order=None, expansion_order=None, freqs=None, internals=True, logger=None,
                 hamiltonian=None, checkpoint=None,
                 dipole_expansion=None,
                 allowed_terms=None,
                 allowed_coefficients=None,
                 disallowed_coefficients=None,
                 allowed_energy_changes=None,
                 intermediate_normalization=None,
                 polynomial_representation='path',
                 combine_kinetic_coefficients=True,
                 degeneracy_handling=None,
                 block_recurrence=True,
                 energy_rule='recursive',
                 local_mode_couplings=None,
                 local_mode_coupling_order=None,
                 parallelizer=None,
                 expressions_folder=None,
                  compile=True,
                 compilation_options=None,
                 evaluation_options=None,
                 evaluation_mode=None,
                 energy_expansion_order=4,
                 wavefunction_expansion_order=3
                 ):
        """
        **LLM Docstring**

        Set up an analytic (symbolic) VPT evaluator, either wrapping an already-built `PerturbationTheoryEvaluator` directly or constructing one from a raw set of Taylor-expansion coefficients and an `AnalyticPerturbationTheorySolver` built for the requested order, and resolving the dipole expansion (from the attached classic Hamiltonian, if any and not given directly) needed for transition-moment/intensity calculations.

        :param expansions: the raw per-order `[V, G, ...]` expansion coefficients, or an already-built `PerturbationTheoryEvaluator`
        :type expansions: list | PerturbationTheoryEvaluator
        :param order: the perturbation-theory order to build the solver for
        :type order: int | None
        :param expansion_order: the per-term expansion orders used to resolve the dipole expansion's default order
        :type expansion_order: dict | None
        :param freqs: the mode frequencies
        :type freqs: np.ndarray | None
        :param internals: whether the expansion is expressed in internal coordinates
        :type internals: bool
        :param logger: logger for diagnostics
        :type logger: Logger | None
        :param hamiltonian: an associated classic `PerturbationTheoryHamiltonian`, used as a fallback source for the dipole expansion and other molecule-specific data
        :type hamiltonian: PerturbationTheoryHamiltonian | None
        :param checkpoint: checkpoint file/object for caching intermediate symbolic expressions
        :type checkpoint: str | Checkpointer | None
        :param dipole_expansion: explicit dipole-derivative expansion terms to use instead of deriving them from `hamiltonian`
        :type dipole_expansion: list[np.ndarray] | None
        :param allowed_terms: restrict the analytic solver to only these perturbation term types
        :type allowed_terms: object | None
        :param allowed_coefficients: restrict the analytic solver to only these expansion coefficients
        :type allowed_coefficients: object | None
        :param disallowed_coefficients: exclude these expansion coefficients from the analytic solver
        :type disallowed_coefficients: object | None
        :param allowed_energy_changes: restrict the analytic solver to only these energy-change patterns
        :type allowed_energy_changes: object | None
        :param intermediate_normalization: whether to use intermediate (rather than full) normalization in the analytic solver
        :type intermediate_normalization: bool | None
        :param energy_rule: 'recursive' (E[k] from Y[1..k-1]) or 'wigner' (the same E[k] from Y[0..k//2], 2n+1 rule)
        :type energy_rule: str
        :param polynomial_representation: ``'path'`` for the canonical DAG backend or ``'eager'`` for the legacy tree backend
        :type polynomial_representation: str
        :param combine_kinetic_coefficients: combine internal potential/kinetic vertices before recurrence expansion (default True); False retains the raw coefficient basis for comparisons
        :type combine_kinetic_coefficients: bool
        :param local_mode_couplings: extra local-mode coupling terms to inject into the Hamiltonian when running VPT
        :type local_mode_couplings: list | None
        :param local_mode_coupling_order: the perturbative order local-mode couplings should be injected at
        :type local_mode_coupling_order: int | None
        :param parallelizer: parallelization backend for the evaluator
        :type parallelizer: Parallelizer | None
        Conditional resonance membership is inferred from degeneracy_specs
        through the existing state-space preparation and discovery pipeline;
        no separate resonance_condition is accepted.

        :param block_recurrence: include shared symbolic F[k] feedback and block normalization in filtered handling of resolved resonances (default True); False retains the legacy filtered recurrence for comparisons. In conditional handling, select the block recurrence (True) or ordered transformation (False). Projected handling is unchanged. F corrections stay in the DAG and resonance-change domains bind only at evaluation time.
        :param compile: Compile final expressions by default; False selects the uncompiled evaluator.
        :param expressions_folder: legacy directory of reusable compiled symbolic shards; numerical output is configured separately
        :param compilation_options: bounded compilation settings plus optional ir_file, compiled_file, storage_backend and reuse_only library settings
        :param evaluation_options: task/batch sizes, numerical cutoffs, shared-memory options and an independent evaluation_folder
        :param energy_expansion_order: highest energy order kept as an expanded symbolic expression (default 4). In actions evaluation higher orders are factored: unrestricted energies are exact action polynomials contracted from expanded factors, and resonance blocks come from the native filtered recurrence on bound H channels, with change domains bound at evaluation time.
        :param wavefunction_expansion_order: highest expanded wavefunction order used by the factored energies (default 3)
        :return: None
        :rtype: None
        """
        # self.expansions = expansions
        # if order is None: order = len(expansions) - 1
        self.order = order
        self.expansion_order = expansion_order
        # if freqs is None: freqs = 2*np.diag(expansions[0][0])
        # self.freqs = freqs
        self.ham = hamiltonian
        if not isinstance(expansions, PerturbationTheoryEvaluator):
            self.eval = PerturbationTheoryEvaluator(
                AnalyticPerturbationTheorySolver.from_order(
                    order,
                    internals=internals,
                    logger=logger,
                    checkpoint=checkpoint,
                    allowed_terms=allowed_terms,
                    allowed_coefficients=allowed_coefficients,
                    disallowed_coefficients=disallowed_coefficients,
                    allowed_energy_changes=allowed_energy_changes,
                    intermediate_normalization=intermediate_normalization,
                    polynomial_representation=polynomial_representation,
                    combine_kinetic_coefficients=combine_kinetic_coefficients,
                    energy_rule=energy_rule,
                ),
                expansions,
                freqs=freqs,
                parallelizer=parallelizer,
                expressions_folder=expressions_folder,
                compile=compile,
                compilation_options=compilation_options,
                evaluation_options=evaluation_options, evaluation_mode=evaluation_mode,
                degeneracy_handling=degeneracy_handling, block_recurrence=block_recurrence,
                energy_expansion_order=energy_expansion_order,
                wavefunction_expansion_order=wavefunction_expansion_order
            )
        else:
            if expansions.solver.resonance_condition is not None:
                raise TypeError('AnalyticVPTRunner infers resonances from degeneracy_specs; '
                                'a separate solver resonance_condition is not supported')
            self.eval = expansions
            if not isinstance(block_recurrence, (bool, np.bool_)):
                raise TypeError('block_recurrence must be boolean')
            self.eval.block_recurrence = bool(block_recurrence)
            self.eval.compile_expressions = compile is not False
            if expressions_folder is not None:self.eval.expressions_folder = expressions_folder
            if compilation_options is not None:self.eval.compilation_options = dict(compilation_options)
            if evaluation_options is not None:self.eval.evaluation_options = dict(evaluation_options)
            from .Evaluators import _validate_evaluation_mode
            mode = self.eval.evaluation_options.get('evaluation_mode') if evaluation_mode is None else evaluation_mode
            self.eval.evaluation_options['evaluation_mode'] = _validate_evaluation_mode(
                mode, nmodes=len(self.eval.freqs))
            if degeneracy_handling is not None or self.eval.evaluation_options['evaluation_mode'] == 'actions':
                self.eval.degeneracy_handling = self.eval.resolve_degeneracy_handling(
                    degeneracy_handling, self.eval.evaluation_options['evaluation_mode'])
            if parallelizer is not None:self.eval.parallelizer = Parallelizer.lookup(parallelizer)
            self.eval.energy_expansion_order = energy_expansion_order
            self.eval.wavefunction_expansion_order = wavefunction_expansion_order
        if dipole_expansion is None and self.ham is not None:
            if expansion_order is None:
                expansion_order = {}
            expansion_order = expansion_order.get('dipole', len(self.eval.expansions) - 1)
            dipole_expansion = self.ham.dipole_terms
            if hasattr(dipole_expansion, 'get_terms'):
                dipole_expansion = dipole_expansion.get_terms(expansion_order)
            elif hasattr(dipole_expansion, '__getitem__'):
                dipole_expansion = dipole_expansion[:expansion_order+1]
        self.dipole_expansion = dipole_expansion
        self.logger = self.eval.solver.logger
        self.local_mode_couplings=local_mode_couplings
        self.local_mode_coupling_order=-1 if local_mode_coupling_order is None else local_mode_coupling_order

    @classmethod
    def from_hamiltonian(cls,
                         ham, order,
                         expansion_order=None,
                         logger=None,
                         checkpoint=None,
                         parallelizer=None,
                         allowed_terms=None,
                         allowed_coefficients=None,
                         disallowed_coefficients=None,
                         allowed_energy_changes=None,
                         take_diagonal_v4_terms=None,
                         two_mode_only=False,
                         intermediate_normalization=None,
                         polynomial_representation='path',
                         combine_kinetic_coefficients=True,
                         degeneracy_handling=None,
                         block_recurrence=True,
                         corrected_fundamental_frequencies=None,
                         expressions_folder=None,
                  compile=True,
                         compilation_options=None,
                         evaluation_options=None,
                         evaluation_mode=None,
                         evaluator_defaults='new',
                         energy_expansion_order=4,
                         wavefunction_expansion_order=3,
                         **opts):
        """
        A driver powered by a classic PerturbationTheoryHamiltonian object

        :param ham:
        :param take_diagonal_v4_terms: None retains full quartic terms for 'new' defaults;
            'old' defaults retain only repeated-index iijk terms in V4 and G2.
            Explicit True/False overrides the profile.
        :param evaluator_defaults: 'new' (default) or 'old', matching the other runner factories
        :param two_mode_only: select the stricter legacy iiii/iijj subset instead
        :param polynomial_representation: ``'path'`` for the canonical DAG backend or ``'eager'`` for timing/comparison runs
        :return:
        """
        if 'resonance_condition' in opts:
            raise TypeError('supply degeneracy_specs instead of resonance_condition')
        resolve_evaluator_defaults(evaluator_defaults)
        if take_diagonal_v4_terms is None:
            take_diagonal_v4_terms = evaluator_defaults == 'old'
        exp_orders = ham._get_expansion_orders(expansion_order, order)
        exps = ham.get_perturbations(
            exp_orders,
            return_reps=False, **opts
        )
        internals = ham.molecule.internals is not None
        _ = []
        for n,e in enumerate(exps):
            if n == 0:
                if corrected_fundamental_frequencies is not None:
                    V = np.diag(corrected_fundamental_frequencies) / 2
                    G = np.diag(corrected_fundamental_frequencies) / 2
                else:
                    V, G = e
                    V = np.diag(np.diag(V)) # zero out small off diags
                    G = np.diag(np.diag(G)) # zero out small off diags
                e = [V, G]
            if n > 1:
                if not internals:
                    V, G, Z, W = e
                    e = [V, G, 0, Z, W]
                else:
                    V, G, Z, U = e
                    e = [V, G, U, Z, 0]
            if n == 2 and (take_diagonal_v4_terms or two_mode_only):
                e = ExpansionTerms.restrict_quartic_expansion(e, two_mode_only=two_mode_only)
            _.append(e)

        exps = _
        new = cls(
            exps,
            order,
            internals=internals,
            hamiltonian=ham,
            expansion_order=exp_orders,
            logger=ham.logger if logger is None else logger,
            parallelizer=parallelizer,
            checkpoint=ham.checkpointer if checkpoint is None else checkpoint,
            expressions_folder=expressions_folder,
                compile=compile,
            compilation_options=compilation_options,
            evaluation_options=evaluation_options, evaluation_mode=evaluation_mode,
            allowed_terms=allowed_terms,
            allowed_coefficients=allowed_coefficients,
            disallowed_coefficients=disallowed_coefficients,
            allowed_energy_changes=allowed_energy_changes,
            intermediate_normalization=intermediate_normalization,
            polynomial_representation=polynomial_representation,
            combine_kinetic_coefficients=combine_kinetic_coefficients,
            degeneracy_handling=degeneracy_handling, block_recurrence=block_recurrence,
            local_mode_couplings=ham.local_mode_couplings,
            local_mode_coupling_order=ham.local_mode_coupling_order,
            energy_expansion_order=energy_expansion_order,
            wavefunction_expansion_order=wavefunction_expansion_order
        )
        new.evaluator_defaults = evaluator_defaults
        return new

    @classmethod
    def construct(cls,
                  system,
                  states=None,
                  *,
                  order=2,
                  expressions_file=None,
                  expressions_folder=None,
                  compile=True,
                  compilation_options=None,
                  evaluation_options=None,
                  evaluation_mode=None,
                  allowed_terms=None,
                  allowed_coefficients=None,
                  disallowed_coefficients=None,
                  allowed_energy_changes=None,
                  mixed_derivative_handling_mode=None,
                  degeneracy_specs=None,
                  corrected_fundamental_frequencies=None,
                  parallelizer=None,
                  polynomial_representation='path',
                  combine_kinetic_coefficients=True,
                  degeneracy_handling=None,
                  block_recurrence=True,
                  take_diagonal_v4_terms=None,
                  two_mode_only=False,
                  energy_expansion_order=4,
                  wavefunction_expansion_order=3,
                  **settings
                  ) -> tuple[AnalyticVPTRunner, MultiVPTStateSpace]:
            """
            **LLM Docstring**

            Build an `AnalyticVPTRunner` (and, if target states are given, its resolved `MultiVPTStateSpace`) directly from a molecule/system specification: builds a throwaway single-state `VPTRunner` to assemble the classic Hamiltonian, then derives the analytic evaluator from it via `from_hamiltonian`.

            :param system: the molecule or system specification to run VPT on
            :type system: str | list | Molecule | VPTSystem
            :param states: the target states (possibly as `(initial, target)` pairs)
            :type states: object | None
            :param order: the perturbation-theory order
            :type order: int
            :param expressions_file: checkpoint file for caching the analytic expressions
            :type expressions_file: str | None
        Conditional resonance membership is inferred from degeneracy_specs
        through the existing state-space preparation and discovery pipeline;
        no separate resonance_condition is accepted.

        :param block_recurrence: include shared symbolic F[k] feedback and block normalization in filtered handling of resolved resonances (default True); False retains the legacy filtered recurrence for comparisons. In conditional handling, select the block recurrence (True) or ordered transformation (False). Projected handling is unchanged. F corrections stay in the DAG and resonance-change domains bind only at evaluation time.
        :param compile: Compile final expressions by default; False selects the uncompiled evaluator.
        :param expressions_folder: compiled expression cache, independent of the intermediate expressions_file checkpoint
        :param compilation_options: settings for bounded final-expression compilation
        :param evaluation_options: settings for resumable subset tasks and native numerical evaluation
            :param allowed_terms: restrict the analytic solver to only these perturbation term types
            :type allowed_terms: object | None
            :param allowed_coefficients: restrict the analytic solver to only these expansion coefficients
            :type allowed_coefficients: object | None
            :param disallowed_coefficients: exclude these expansion coefficients from the analytic solver
            :type disallowed_coefficients: object | None
            :param allowed_energy_changes: restrict the analytic solver to only these energy-change patterns
            :type allowed_energy_changes: object | None
            :param mixed_derivative_handling_mode: the mixed-derivative handling mode to use when building the classic Hamiltonian
            :type mixed_derivative_handling_mode: str
            :param degeneracy_specs: the degeneracy specification(s) to build the `MultiVPTStateSpace` with
            :type degeneracy_specs: object | None
            :param corrected_fundamental_frequencies: replacement fundamental frequencies to use
            :type corrected_fundamental_frequencies: np.ndarray | None
            :param parallelizer: parallelization backend for the evaluator
            :type parallelizer: Parallelizer | None
            :param polynomial_representation: ``'path'`` for the canonical DAG backend or ``'eager'`` for the legacy tree backend
            :type polynomial_representation: str
            :param settings: extra options forwarded to `VPTRunner.construct`
            :type settings: dict
            :return: the constructed runner, or `(runner, states)` if `states` was given
            :rtype: AnalyticVPTRunner | tuple[AnalyticVPTRunner, MultiVPTStateSpace]
            """

            if 'resonance_condition' in settings:
                raise TypeError('supply degeneracy_specs instead of resonance_condition')
            runner, _ = VPTRunner.construct(
                system,
                1,
                order=order,
                mixed_derivative_handling_mode=mixed_derivative_handling_mode,
                **settings
            )
            if isinstance(degeneracy_specs, (list, tuple)) and len(degeneracy_specs) == 0:
                degeneracy_specs = None

            opts = runner.pt_opts.opts
            new = cls.from_hamiltonian(
                runner.hamiltonian,
                opts.get('order', order),
                checkpoint=expressions_file,
                expressions_folder=expressions_folder,
                compile=compile,
                compilation_options=compilation_options,
                evaluation_options=evaluation_options, evaluation_mode=evaluation_mode,
                parallelizer=parallelizer,
                expansion_order=opts.get('expansion_order', None),
                allowed_terms=allowed_terms,
                allowed_coefficients=allowed_coefficients,
                disallowed_coefficients=disallowed_coefficients,
                allowed_energy_changes=allowed_energy_changes,
                polynomial_representation=polynomial_representation,
                combine_kinetic_coefficients=combine_kinetic_coefficients,
                degeneracy_handling=degeneracy_handling, block_recurrence=block_recurrence,
                take_diagonal_v4_terms=take_diagonal_v4_terms,
                evaluator_defaults=runner.evaluator_defaults,
                two_mode_only=two_mode_only,
                intermediate_normalization=opts.get('intermediate_normalization', None),
                corrected_fundamental_frequencies=corrected_fundamental_frequencies,
                energy_expansion_order=energy_expansion_order,
                wavefunction_expansion_order=wavefunction_expansion_order
            )



            if isinstance(new, AnalyticVPTRunner):
                new.evaluator_defaults = getattr(runner, "evaluator_defaults", settings.get("evaluator_defaults", "new"))
                defaults = resolve_evaluator_defaults(new.evaluator_defaults, settings)
                new._property_discovery_settings = dict(settings,
                    strong_coupling_property_filter=runner.pt_opts.opts.get(
                        "strong_coupling_property_filter", defaults["strong_coupling_property_filter"]))
            if states is not None and not isinstance(states, MultiVPTStateSpace):
                if (
                        isinstance(degeneracy_specs, (list, tuple, np.ndarray))
                        and all(isinstance(d, (list, tuple, np.ndarray)) and len(d) == 2
                            for d in degeneracy_specs)
                        and nput.is_numeric(degeneracy_specs[0][0][0])
                ):
                    degeneracy_specs = {'polyads': degeneracy_specs}
                from .DegeneracySpecs import AnalyticPropertyDiscovery, uses_automatic_discovery
                discovery = new
                if uses_automatic_discovery(degeneracy_specs):
                    packet = MultiVPTStateSpace(states, runner.system, degeneracy_specs=None)
                    discovery = AnalyticPropertyDiscovery(new, packet, new._property_discovery_settings)
                states = MultiVPTStateSpace(
                    states,
                    runner.system,
                    degeneracy_specs=degeneracy_specs,
                    evaluator=discovery
                )
            if states is not None:
                return new, states
            else:
                return new

    @classmethod
    def from_file(cls, file_name, order=2,
                  allowed_terms=None,
                  allowed_coefficients=None,
                  disallowed_coefficients=None,
                  allowed_energy_changes=None,
                  expressions_file=None,
                  polynomial_representation='path',
                  combine_kinetic_coefficients=True,
                  take_diagonal_v4_terms=None,
                  two_mode_only=False,
                  expressions_folder=None,
                  compile=True,
                  compilation_options=None,
                  evaluation_options=None,
                  evaluation_mode=None,
                  parallelizer=None,
                  block_recurrence=True,
                  **settings):
        """
        **LLM Docstring**

        Build an `AnalyticVPTRunner` from a molecule file (e.g. an FChk), via a throwaway single-state `VPTRunner.construct` followed by `from_hamiltonian`.

        :param file_name: the molecule file to load
        :type file_name: str
        :param order: the perturbation-theory order
        :type order: int
        :param allowed_terms: restrict the analytic solver to only these perturbation term types
        :type allowed_terms: object | None
        :param allowed_coefficients: restrict the analytic solver to only these expansion coefficients
        :type allowed_coefficients: object | None
        :param disallowed_coefficients: exclude these expansion coefficients from the analytic solver
        :type disallowed_coefficients: object | None
        :param allowed_energy_changes: restrict the analytic solver to only these energy-change patterns
        :type allowed_energy_changes: object | None
        :param expressions_file: checkpoint file for caching the analytic expressions
        :type expressions_file: str | None
        Conditional resonance membership is inferred from degeneracy_specs
        through the existing state-space preparation and discovery pipeline;
        no separate resonance_condition is accepted.

        :param block_recurrence: include shared symbolic F[k] feedback and block normalization in filtered handling of resolved resonances (default True); False retains the legacy filtered recurrence for comparisons. In conditional handling, select the block recurrence (True) or ordered transformation (False). Projected handling is unchanged. F corrections stay in the DAG and resonance-change domains bind only at evaluation time.
        :param compile: Compile final expressions by default; False selects the uncompiled evaluator.
        :param expressions_folder: compiled expression cache, independent of the intermediate expressions_file checkpoint
        :param compilation_options: settings for bounded final-expression compilation
        :param evaluation_options: settings for resumable subset tasks and native numerical evaluation
        :param polynomial_representation: ``'path'`` for the canonical DAG backend or ``'eager'`` for the legacy tree backend
        :type polynomial_representation: str
        :param settings: extra options forwarded to `VPTRunner.construct`
        :type settings: dict
        :return: the constructed runner
        :rtype: AnalyticVPTRunner
        """
        if 'resonance_condition' in settings:
            raise TypeError('supply degeneracy_specs instead of resonance_condition')
        runner, _ = VPTRunner.construct(
            file_name,
            1,
            order=order,
            **settings
        )

        opts = runner.pt_opts.opts
        new = cls.from_hamiltonian(
            runner.hamiltonian,
            opts.get('order', order),
            checkpoint=expressions_file,
            parallelizer=parallelizer,
            expressions_folder=expressions_folder,
                compile=compile,
            compilation_options=compilation_options,
            evaluation_options=evaluation_options, evaluation_mode=evaluation_mode,
            expansion_order=opts.get('expansion_order', None),
            allowed_terms=allowed_terms,
            allowed_coefficients=allowed_coefficients,
            disallowed_coefficients=disallowed_coefficients,
            allowed_energy_changes=allowed_energy_changes,
            polynomial_representation=polynomial_representation,
            combine_kinetic_coefficients=combine_kinetic_coefficients,
            take_diagonal_v4_terms=take_diagonal_v4_terms,
            evaluator_defaults=runner.evaluator_defaults,
            two_mode_only=two_mode_only, block_recurrence=block_recurrence
        )
        if isinstance(new, AnalyticVPTRunner):
            new.evaluator_defaults = getattr(runner, "evaluator_defaults", settings.get("evaluator_defaults", "new"))
            defaults = resolve_evaluator_defaults(new.evaluator_defaults, settings)
            new._property_discovery_settings = dict(settings,
                strong_coupling_property_filter=runner.pt_opts.opts.get(
                    "strong_coupling_property_filter", defaults["strong_coupling_property_filter"]))
        return new

    def precompile(self, correction='energy', order=None, **options):
        """Compile final analytic expressions; numerical inputs remain late-bound."""
        return self.eval.precompile(correction=correction, order=self.order if order is None else order, **options)

    def precompile_action_expansion(self, order=2, correction='energy', **options):
        """Compile unrestricted symbolic action coefficients through the requested order."""
        return self.eval.precompile_action_expansion(order=order,correction=correction,**options)

    def get_action_expansion(self, order=2, correction='energy', **options):
        """Return ([C, w, X, Y, ...], kernels), with nondecreasing tensor indices and no state fitting."""
        return self.eval.get_action_expansion(order=order,correction=correction,**options)

    def precompile_frequency_corrections(self, initial_state, final_state, order=None, **options):
        return self.eval.precompile_frequency_corrections(initial_state, final_state,
            order=self.order if order is None else order, **options)

    def get_frequency_corrections(self, initial_state, final_state, order=None, **options):
        """Return per-order transition-frequency corrections using compiled expressions."""
        return self.eval.get_frequency_corrections(initial_state, final_state,
            order=self.order if order is None else order, **options)

    def construct_classic_runner(self,
                                 # system,
                                 states,
                                 system=None,
                                 logger=None,
                                 corrected_fundamental_frequencies=None,
                                 potential_terms=None,
                                 kinetic_terms=None,
                                 coriolis_terms=None,
                                 pseudopotential_terms=None,
                                 dipole_terms=None,
                                 initial_states=None,
                                 **opts
                                 ):
        """
        **LLM Docstring**

        Build a classic `VPTRunner` reproducing this analytic evaluator's expansion data (rescaling the stored symbolic-coefficient conventions back into ordinary Taylor-expansion derivative tensors for potential/kinetic/Coriolis/pseudopotential/dipole terms), for cross-validation against the classic (matrix) VPT solver, or for use where a classic runner interface is required.

        :param states: the target states, or a `MultiVPTStateSpace` (in which case its flattened state space and per-pair initial states are used)
        :type states: object | MultiVPTStateSpace
        :param system: the molecule/system to attach; derived from the associated Hamiltonian, or built as a dummy placeholder molecule, if not given
        :type system: Molecule | None
        :param logger: logger for the constructed runner; defaults to the associated Hamiltonian's logger
        :type logger: Logger | None
        :param corrected_fundamental_frequencies: replacement fundamental frequencies; defaults to this evaluator's own frequencies
        :type corrected_fundamental_frequencies: np.ndarray | None
        :param potential_terms: explicit potential-expansion tensors, bypassing the default rescaling
        :type potential_terms: list[np.ndarray] | None
        :param kinetic_terms: explicit kinetic-expansion tensors, bypassing the default rescaling
        :type kinetic_terms: list[np.ndarray] | None
        :param coriolis_terms: explicit Coriolis-expansion tensors, bypassing the default rescaling
        :type coriolis_terms: list[np.ndarray] | None
        :param pseudopotential_terms: explicit pseudopotential-expansion tensors, bypassing the default rescaling
        :type pseudopotential_terms: list[np.ndarray] | None
        :param dipole_terms: explicit dipole-expansion tensors; defaults to this evaluator's own dipole expansion
        :type dipole_terms: list[np.ndarray] | None
        :param initial_states: the initial states for the classic runner; derived from `states` if it's a `MultiVPTStateSpace`
        :type initial_states: object | None
        :param opts: extra options forwarded to `VPTRunner.construct`
        :type opts: dict
        :return: `(runner, states)`, the constructed classic runner and its resolved state space
        :rtype: tuple
        """
        freqs = (
            self.eval.freqs
                if corrected_fundamental_frequencies is None else
            corrected_fundamental_frequencies
        )
        if isinstance(states, MultiVPTStateSpace):
            if initial_states is None:
                initial_states = np.concatenate([s[0] for s in states.state_list_pairs], axis=0)
            states = states.flat_space
            # system = states.system
        if system is None:
            if hasattr(self.ham, 'molecule'):
                system = self.ham.molecule
            else:
                ndim = len(freqs)
                nats = ((ndim + 6)//3)
                system = Molecule(
                    ['H']*nats, # doesn't need to make sense
                    np.zeros((nats, 3)),
                    normal_modes={
                        'freqs':freqs,
                        'matrix':np.zeros((nats*3, ndim)),
                        'inverse':np.zeros((ndim, nats*3)),
                    }
                )
        opts.setdefault("evaluator_defaults", getattr(self, "evaluator_defaults", "new"))
        return VPTRunner.construct(
            system, states,
            initial_states=initial_states,
            corrected_fundamental_frequencies=freqs,
            potential_terms=(
                [
                    math.factorial(i + 2) * e[0]
                    for i, e in enumerate(self.eval.expansions)
                ]
                    if potential_terms is None else
                potential_terms
            ),
            kinetic_terms=(
                [
                    (2 * math.factorial(i)) * e[1]
                    for i, e in enumerate(self.eval.expansions)
                ]
                    if kinetic_terms is None else
                kinetic_terms
            ),
            coriolis_terms=(
                (
                    [
                        # self.eval.expansions[2][3],
                        (math.factorial(i)) * e[3]
                        for i, e in enumerate(self.eval.expansions[2:])
                    ]
                        if self.ham.molecule.internals is None else
                    None
                )
                    if coriolis_terms is None else
                coriolis_terms
            ),
            pseudopotential_terms=(
                [
                    (8 * math.factorial(i)) * (
                        e[4] if self.ham.molecule.internals is None else e[2]
                    )
                    for i, e in enumerate(self.eval.expansions[2:])
                ]
                    if pseudopotential_terms is None else
                pseudopotential_terms
            ),
            dipole_terms=(
                self.dipole_expansion
                    if dipole_terms is None else
                dipole_terms
            ),
            logger=self.ham.logger if logger is None else logger,
            **opts
            # dipole_terms=dips,
            # intermediate_normalization=False
        )

    @classmethod
    def clear_caches(cls):
        """
        **LLM Docstring**

        Clear the global caches used by the underlying `AnalyticPerturbationTheorySolver` (e.g. cached symbolic expressions shared across instances).

        :return: None
        :rtype: None
        """
        AnalyticPerturbationTheorySolver.clear_caches()

    @classmethod
    def prep_multispace(self, states, freqs, system=None, degeneracy_specs=None):
        """
        **LLM Docstring**

        Coerce a raw state specification into a `MultiVPTStateSpace`, passing an already-built one through unchanged and normalizing a bare `[[raise, lower], ...]` polyad-pair specification into the `{'polyads': ...}` dict form expected by `DegeneracySpec`.

        :param states: the raw state specification, or an already-built `MultiVPTStateSpace`
        :type states: object | MultiVPTStateSpace
        :param freqs: the mode frequencies used to build the underlying `VPTStateSpace`(s)
        :type freqs: np.ndarray
        :param system: the system (molecule/mode context) to associate with the state space
        :type system: object | None
        :param degeneracy_specs: the degeneracy specification(s) to apply
        :type degeneracy_specs: object | None
        :return: the resolved `MultiVPTStateSpace`
        :rtype: MultiVPTStateSpace
        """
        if not isinstance(states, MultiVPTStateSpace):
            if (
                    isinstance(degeneracy_specs, (list, tuple, np.ndarray))
                    and all(isinstance(d, (list, tuple, np.ndarray)) and len(d) == 2
                            for d in degeneracy_specs)
                    and nput.is_numeric(degeneracy_specs[0][0][0])
            ):
                degeneracy_specs = {'polyads':degeneracy_specs}

            states = MultiVPTStateSpace(states,
                                        frequencies=freqs,
                                        system=system,
                                        degeneracy_specs=degeneracy_specs
                                        )

        return states

    class _dummy_system:
        def __init__(self, runner):
            """
            **LLM Docstring**

            Wrap this `AnalyticVPTRunner` so it exposes just enough of the `VPTSystem` interface (specifically, `nmodes`) to be usable in places that expect a full system object but only actually need the mode count.

            :param runner: the `AnalyticVPTRunner` to wrap
            :type runner: AnalyticVPTRunner
            :return: None
            :rtype: None
            """
            self.runner = runner
            self.nmodes = len(self.runner.eval.freqs)
    @_timed_evaluation('Preparing analytic states')
    def prep_states(self, states, degeneracy_specs=None, logger=None):
        """
        **LLM Docstring**

        Coerce a raw state specification into a `MultiVPTStateSpace` using this evaluator's own frequencies and a lightweight dummy system object, via `prep_multispace`.

        :param states: the raw state specification
        :type states: object
        :param degeneracy_specs: the degeneracy specification(s) to apply
        :type degeneracy_specs: object | None
        :return: the resolved `MultiVPTStateSpace`
        :rtype: MultiVPTStateSpace
        """
        from .DegeneracySpecs import resolve_discovery_space
        states = resolve_discovery_space(self, states, degeneracy_specs)
        return self.prep_multispace(states,
                                    self.eval.freqs,
                                    system=self._dummy_system(self),
                                    degeneracy_specs=degeneracy_specs
                                    )
        # else:
        #     return states

    @staticmethod
    def _eval_degeneracies(states, state_specific_degeneracies):
        if state_specific_degeneracies:
            return states.degenerate_pairs_by_state or None
        return states.degenerate_pairs

    def evaluate_expressions(self, states, exprs, zero_cutoff=None, operator_expansions=None,
                             degeneracy_specs=None, verbose=False):
        """
        **LLM Docstring**

        Evaluate a set of arbitrary symbolic perturbation-theory expressions numerically for the given target states, via the underlying `PerturbationTheoryEvaluator`.

        :param states: the target states to evaluate the expressions for
        :type states: object
        :param exprs: the symbolic expression(s) to evaluate
        :type exprs: object
        :param zero_cutoff: the magnitude below which a term is treated as exactly zero
        :type zero_cutoff: float | None
        :param operator_expansions: extra operator expansions the expressions may reference
        :type operator_expansions: object | None
        :param degeneracy_specs: the degeneracy specification(s) to apply when resolving the state space
        :type degeneracy_specs: object | None
        :param verbose: whether to log detailed evaluation progress
        :type verbose: bool
        :return: the evaluated expression results
        :rtype: object
        """
        state_space, degenerate_states = self.prep_states(states, degeneracy_specs=degeneracy_specs,)
        return self.eval.evaluate_expressions(
            state_space.state_list,
            exprs,
            operator_expansions=operator_expansions,
            degenerate_states=degenerate_states,
            verbose=verbose,
            zero_cutoff=zero_cutoff
        )

    @_timed_evaluation('Matrix correction call (total)')
    def get_matrix_corrections(self, states, order=None, degeneracy_specs=None, zero_cutoff=None, verbose=False):
        """
        **LLM Docstring**

        Compute the perturbative matrix-element corrections for the given target states, via the underlying `PerturbationTheoryEvaluator`.

        :param states: the target states to compute corrections for
        :type states: object
        :param order: the perturbation-theory order to compute to
        :type order: int | None
        :param degeneracy_specs: the degeneracy specification(s) to apply
        :type degeneracy_specs: object | None
        :param zero_cutoff: the magnitude below which a term is treated as exactly zero
        :type zero_cutoff: float | None
        :param verbose: whether to log detailed evaluation progress
        :type verbose: bool
        :return: the matrix-element corrections
        :rtype: object
        """
        states = self.prep_states(states, degeneracy_specs=degeneracy_specs,)
        return self.eval.get_matrix_corrections(states.state_list,
                                                order=order,
                                                verbose=verbose,
                                                zero_cutoff=zero_cutoff)

    @_timed_evaluation('Energy correction call (total)')
    def get_energy_corrections(self, states, order=None, degeneracy_specs=None, zero_cutoff=None, verbose=False,
                               state_specific_degeneracies=True, evaluation_mode=None):
        """
        **LLM Docstring**

        Compute the perturbative energy corrections for the given target states, via the underlying `PerturbationTheoryEvaluator`.

        :param states: the target states to compute energy corrections for
        :type states: object
        :param order: the perturbation-theory order to compute to
        :type order: int | None
        :param degeneracy_specs: the degeneracy specification(s) to apply
        :type degeneracy_specs: object | None
        :param zero_cutoff: the magnitude below which a term is treated as exactly zero
        :type zero_cutoff: float | None
        :param verbose: whether to log detailed evaluation progress
        :type verbose: bool
        :return: the per-order energy corrections
        :rtype: np.ndarray
        """
        states = self.prep_states(states, degeneracy_specs=degeneracy_specs)
        return self.eval.get_energy_corrections(
            states.flat_space.state_list,
            order=order,
            degenerate_states=self._eval_degeneracies(states, state_specific_degeneracies),
            degenerate_blocks=states.flat_space.degenerate_states,
            verbose=verbose,
            zero_cutoff=zero_cutoff, evaluation_mode=evaluation_mode
        )
    @_timed_evaluation('Overlap correction call (total)')
    def get_overlap_corrections(self,
                                states,
                                order=None, degeneracy_specs=None,
                                zero_cutoff=None, verbose=False,
                                state_specific_degeneracies=True
                                ):
        """
        **LLM Docstring**

        Compute the perturbative wavefunction-overlap corrections for the given target states, via the underlying `PerturbationTheoryEvaluator`.

        :param states: the target states to compute overlap corrections for
        :type states: object
        :param order: the perturbation-theory order to compute to
        :type order: int | None
        :param degeneracy_specs: the degeneracy specification(s) to apply
        :type degeneracy_specs: object | None
        :param zero_cutoff: the magnitude below which a term is treated as exactly zero
        :type zero_cutoff: float | None
        :param verbose: whether to log detailed evaluation progress
        :type verbose: bool
        :return: the overlap corrections
        :rtype: object
        """
        states = self.prep_states(states, degeneracy_specs=degeneracy_specs)
        return self.eval.get_overlap_corrections(
            states.flat_space.state_list,
            order=order,
            degenerate_states=self._eval_degeneracies(states, state_specific_degeneracies),
            degenerate_blocks=states.flat_space.degenerate_states, verbose=verbose,
            zero_cutoff=zero_cutoff
        )
    @classmethod
    def prep_eval_state_pairs(cls, states):
        """
        **LLM Docstring**

        Flatten a `MultiVPTStateSpace`'s `(initial, final)` state-list pairs into a flat list of `[single_initial_state, final_states]` pairs, one per individual initial state (rather than grouped by pair-block), for direct consumption by the underlying evaluator.

        :param states: the multi-state space to flatten
        :type states: MultiVPTStateSpace
        :return: the flattened `[initial_state, final_states]` pairs
        :rtype: list[list]
        """
        return [
            [s, finals]
            for initials, finals in states.state_list_pairs
            for s in initials
        ]
    @_timed_evaluation('Full wavefunction correction call (total)')
    def get_full_wavefunction_corrections(self,
                                          states,
                                          order=None, degeneracy_specs=None,
                                          zero_cutoff=None, verbose=False,
                                          state_specific_degeneracies=True
                                          ):
        """
        **LLM Docstring**

        Compute the full (all-component) perturbative wavefunction corrections for the given target states, via the underlying `PerturbationTheoryEvaluator`.

        :param states: the target states to compute wavefunction corrections for
        :type states: object
        :param order: the perturbation-theory order to compute to
        :type order: int | None
        :param degeneracy_specs: the degeneracy specification(s) to apply
        :type degeneracy_specs: object | None
        :param zero_cutoff: the magnitude below which a term is treated as exactly zero
        :type zero_cutoff: float | None
        :param verbose: whether to log detailed evaluation progress
        :type verbose: bool
        :return: the full wavefunction corrections
        :rtype: object
        """
        states = self.prep_states(states, degeneracy_specs=degeneracy_specs)
        return self.eval.get_full_wavefunction_corrections(
            self.prep_eval_state_pairs(states),
            order=order,
            degenerate_states=self._eval_degeneracies(states, state_specific_degeneracies),
            degenerate_blocks=states.flat_space.degenerate_states,
            verbose=verbose,
            zero_cutoff=zero_cutoff
        )
    @_timed_evaluation('Wavefunction correction call (total)')
    def get_wavefunction_corrections(self,
                                     states,
                                     order=None, degeneracy_specs=None,
                                     zero_cutoff=None, verbose=False,
                                     state_specific_degeneracies=True
                                     ):
        """
        **LLM Docstring**

        Compute the perturbative wavefunction corrections for the given target states, via the underlying `PerturbationTheoryEvaluator`.

        :param states: the target states to compute wavefunction corrections for
        :type states: object
        :param order: the perturbation-theory order to compute to
        :type order: int | None
        :param degeneracy_specs: the degeneracy specification(s) to apply
        :type degeneracy_specs: object | None
        :param zero_cutoff: the magnitude below which a term is treated as exactly zero
        :type zero_cutoff: float | None
        :param verbose: whether to log detailed evaluation progress
        :type verbose: bool
        :return: the wavefunction corrections
        :rtype: object
        """
        states = self.prep_states(states, degeneracy_specs=degeneracy_specs,)
        # raise Exception(states.state_list_pairs)
        return self.eval.get_wavefunction_corrections(
            self.prep_eval_state_pairs(states),
            order=order,
            degenerate_states=self._eval_degeneracies(states, state_specific_degeneracies),
            degenerate_blocks=states.flat_space.degenerate_states, verbose=verbose,
            zero_cutoff=zero_cutoff
        )

    @classmethod
    def unflatten_corr(cls, states, corrs):
        """
        **LLM Docstring**

        Regroup a flat correction result (expressed over the combined initial/final state spaces) back into the per-`(initial, final)`-block structure implied by a `MultiVPTStateSpace`'s state-list pairs.

        :param states: the multi-state space whose block structure the flat corrections should be regrouped into
        :type states: MultiVPTStateSpace
        :param corrs: the flat correction data (with `initial_states`/`final_states`/`corrections` attributes) to regroup
        :type corrs: object
        :return: the per-block regrouped correction arrays
        :rtype: list[list[np.ndarray]]
        """
        # corr is expressed over the total space of initial states and final states, we group
        # this by initial, final blocks

        init_space = corrs.initial_states
        final_space = corrs.final_states[0]
        for f in corrs.final_states[1:]: final_space = final_space.union(f)
        # we need to map from the corrs back onto the state pairs
        corr_blocks = []
        for initials, finals in states.state_list_pairs:
            subcorr = []
            nord = len(corrs.corrections[0])
            row_inds = init_space.find(initials)
            for n in range(nord):
                order_block = []
                for i in row_inds:
                    col_inds = corrs.final_states[i].find(finals)
                    order_block.append(corrs.corrections[i][n][col_inds])
                subcorr.append(np.array(order_block))
            # nord = len(subcorr[0])
            # subcorr = [
            #     [s[n] for s in subcorr]
            #     for n in range(nord)
            # ]
            corr_blocks.append(subcorr)

        return corr_blocks
    @_timed_evaluation('Operator correction call (total)')
    def get_operator_corrections(self,
                                 operator_expansion, states,
                                 order=None, terms=None, degeneracy_specs=None, verbose=False,
                                 operator_type=None,
                                 check_single=True,
                                 state_specific_degeneracies=True,
                                 **opts
                                 ):
        """
        **LLM Docstring**

        Compute the perturbative corrections to one or more arbitrary operator expansions for the given target states, via the underlying `PerturbationTheoryEvaluator`, then regroup the flat results back into per-block structure via `unflatten_corr`.

        :param operator_expansion: the raw operator expansion(s) to evaluate, each a list of derivative tensors
        :type operator_expansion: list
        :param states: the target states to compute corrections for
        :type states: object
        :param order: the perturbation-theory order to compute to
        :type order: int | None
        :param terms: restrict the evaluation to specific term contributions
        :type terms: object | None
        :param degeneracy_specs: the degeneracy specification(s) to apply
        :type degeneracy_specs: object | None
        :param verbose: whether to log detailed evaluation progress
        :type verbose: bool
        :param operator_type: the operator's symmetry/rank type; inferred from the expansion tensor shapes if not given
        :type operator_type: str | int | None
        :param check_single: whether to auto-detect and wrap a single (rather than multiple) operator expansion
        :type check_single: bool
        :param opts: extra options forwarded to the underlying evaluator
        :type opts: dict
        :return: the per-block regrouped operator corrections
        :rtype: list
        """
        states = self.prep_states(states, degeneracy_specs=degeneracy_specs, logger=opts.get('logger'))

        logger = Logger.lookup(self.logger if opts.get('logger') is None else opts['logger'])
        with _log_evaluation_time(logger, "Preparing operator expansions"):
            is_sing = check_single and (
                nput.is_numeric(operator_expansion[0])
                or nput.is_numeric_array_like(operator_expansion[0])
            )
            if is_sing:
                operator_expansion = [operator_expansion]
            operator_expansion = [
                [np.asanyarray(o) for o in expansion]
                for expansion in operator_expansion
            ]

            if operator_type is None:
                ndim = len(states.flat_space.state_list[0])
                operator_type = itut.counts(operator_expansion[0][0].shape).get(ndim, 0)
                # if operator_type == 0:
                #     operator_type = "transition_moment"

        base_corrs = self.eval.get_operator_corrections(
            operator_expansion,
            self.prep_eval_state_pairs(states),
            order=order, terms=terms,
            verbose=verbose,
            degenerate_states=self._eval_degeneracies(states, state_specific_degeneracies),
            degenerate_blocks=states.flat_space.degenerate_states,
            operator_type=operator_type,
            check_single=False,
            **opts
        )

        with _log_evaluation_time(logger, "Regrouping operator correction results"):
            reconst_corrs = [
                self.unflatten_corr(states, corr)
                for corr in base_corrs
            ]
        # if is_sing:
        #     reconst_corrs = reconst_corrs[0]

        return reconst_corrs

    def construct_corrections_vectors(self, states, corrs):
        """
        **LLM Docstring**

        Assemble a set of flat per-order correction matrices spanning the full flat state space, from one or more raw per-block correction results, indexing rows by the union of every block's initial states.

        :param states: the state space whose flat state list defines the column indexing
        :type states: object
        :param corrs: one (or a list of) raw correction result(s), each with `initial_states`/`final_states`/`corrections`
        :type corrs: object | list
        :return: `(init_states, op_corr_mats)` -- the union of initial states used for row indexing, and the assembled per-order correction matrices (single set if `corrs` was a single result)
        :rtype: tuple
        """

        smol = hasattr(corrs, 'initial_states')
        if smol: corrs = [corrs]

        flat_basis = BasisStateSpace(corrs[0].initial_states.basis, states.state_list)
        init_states = corrs[0].initial_states
        for other_corrs in corrs[1:]: init_states = init_states.union(other_corrs.initial_states)
        ncs = len(flat_basis)
        nrs = len(init_states)
        op_corr_mats = [
            [
                np.zeros((nrs, ncs))
                for _ in corr.corrections[0]
            ]
            for corr in corrs
        ]
        for n, (corr_mats, corr_block) in enumerate(zip(op_corr_mats,corrs)):
            row_inds = flat_basis.find(corr_block.initial_states)
            for row_idx, finals, corrs in zip(row_inds, corr_block.final_states, corr_block.corrections):
                col_idx = flat_basis.find(finals)
                row_idx = (row_idx,) * len(col_idx)
                for o, c in enumerate(corrs):
                    corr_mats[o][row_idx, col_idx] = c
                    corr_mats[o][col_idx, row_idx] = c

        if smol: op_corr_mats = op_corr_mats[0]

        return init_states, op_corr_mats

    def construct_corrections_matrix(self, group, corrs):
        """
        **LLM Docstring**

        Assemble a set of square per-order correction matrices restricted to a single group of states, from one or more raw per-block correction results.

        :param group: the group of states (typically a degenerate block) to build the matrix over
        :type group: object
        :param corrs: one (or a list of) raw correction result(s), each with `initial_states`/`final_states`/`corrections`
        :type corrs: object | list
        :return: the assembled per-order correction matrices, restricted to `group` (single set if `corrs` was a single result)
        :rtype: list
        """

        smol = hasattr(corrs, 'initial_states')
        if smol: corrs = [corrs]

        flat_basis = BasisStateSpace(corrs[0].initial_states.basis, group)
        ns = len(flat_basis)
        op_corr_mats = [
            [
                np.zeros((ns, ns))
                for _ in corr.corrections[0]
            ]
            for corr in corrs
        ]
        for n, (corr_mats, corr_block) in enumerate(zip(op_corr_mats,corrs)):
            initial_inds = flat_basis.find(corr_block.initial_states)
            for row_idx, finals, corrs in zip(initial_inds, corr_block.final_states, corr_block.corrections):
                col_idx = flat_basis.find(finals)
                row_idx = (row_idx,) * len(col_idx)
                for o, c in enumerate(corrs):
                    corr_mats[o][row_idx, col_idx] = c
                    corr_mats[o][col_idx, row_idx] = c

        if smol: op_corr_mats = op_corr_mats[0]

        return op_corr_mats

    @_timed_evaluation('Transition moment correction call (total)')
    def get_transition_moment_corrections(self, states,
                                          dipole_expansion=None, order=None,
                                          degeneracy_specs=None, axes=None,
                                          **opts):
        """
        **LLM Docstring**

        Compute the perturbative transition-dipole-moment corrections for the given target states, using this evaluator's dipole expansion (or an explicitly given one), scaled by the appropriate factorial normalization, via `get_operator_corrections`.

        :param states: the target states to compute transition moments for
        :type states: object
        :param dipole_expansion: an explicit dipole-derivative expansion to use instead of `self.dipole_expansion`
        :type dipole_expansion: list[np.ndarray] | None
        :param order: the perturbation-theory order to compute to; inferred from `self.expansion_order`/the dipole expansion length if not given
        :type order: int | None
        :param degeneracy_specs: the degeneracy specification(s) to apply
        :type degeneracy_specs: object | None
        :param axes: which Cartesian axes to compute transition moments for; defaults to all three
        :type axes: Iterable[int] | None
        :param opts: extra options forwarded to `get_operator_corrections`
        :type opts: dict
        :return: the per-block regrouped transition-moment corrections
        :rtype: list
        """
        states = self.prep_states(states, degeneracy_specs=degeneracy_specs, logger=opts.get('logger'))
        if dipole_expansion is None:
            if order is None:
                if self.expansion_order is not None:
                    order = self.expansion_order.get('dipole', None)
            dipole_expansion = self.dipole_expansion
            if order is not None:
                dipole_expansion = [d[:order+2] for d in dipole_expansion]

        if order is None:
            order = len(dipole_expansion[0]) - 2

        logger = Logger.lookup(self.logger if opts.get('logger') is None else opts['logger'])
        axes = [0, 1, 2] if axes is None else list(axes)
        axis_names = [{0:'x', 1:'y', 2:'z'}.get(axis, str(axis)) for axis in axes]
        expansions = []
        for axis, name in zip(axes, axis_names):
            with _log_evaluation_time(logger, "Preparing transition moment axis {axis}", axis=name):
                expansions.append([value/math.factorial(i)
                                   for i,value in enumerate(dipole_expansion[axis])])
        # The evaluator shares work across axes, so report their elapsed time
        # together rather than splitting the batch into separate calculations.
        with _log_evaluation_time(logger, "Transition moment corrections (axes: {axes}; batched)",
                                  axes=", ".join(axis_names)):
            corrs = self.get_operator_corrections(
                expansions,
                states,
                order=order,
                operator_type='transition_moment',
                **opts
            )

        return corrs

    @staticmethod
    def _contribution_options(options):
        # Public keys follow matrix bra/ket/operator order, not the internal filter order.
        if 'terms' in options or 'target_orders' in options:
            raise ValueError('use term_orders=(bra,ket,operator) and orders for this diagnostic route')
        return options

    @staticmethod
    def _operator_contribution_matrices(corrections, order):
        # Native correction rows are initial kets and columns are final bras.
        # The native analytic correction convention is minus the matrix element.
        return {n:[[-np.asarray(block[n]).T.copy() for block in component]
                   for component in corrections] for n in range(order+1)}

    @_timed_evaluation('Operator term contributions (optional)')
    def get_operator_term_contributions(self, operator_expansion, states, order=None, *,
            orders=None, term_orders=None, validate=True, symbol='A', units='atomic units',
            component_names=None, degeneracy_specs=None, state_specific_degeneracies=True,
            atol=1e-11, rtol=1e-9, **options):
        """Resolve <bra correction|A(operator order)|ket correction> terms on request.

        term_orders uses the matrix-code tuple order (bra,ket,operator). Values use
        physical matrix-element signs and array[bra state,ket state] axes. The
        ordinary calculation is unaffected until this separate method is called.
        """
        from .Corrections import AnalyticTermContributions
        self._contribution_options(options)
        if order is None:order=self.order if self.order is not None else len(self.eval.expansions)-1
        prepared=self.prep_states(states,degeneracy_specs=degeneracy_specs,logger=options.get('logger'))
        def evaluate(filters,n):
            raw=self.get_operator_corrections(operator_expansion,prepared,order=n,terms=filters,
                state_specific_degeneracies=state_specific_degeneracies,**options)
            return self._operator_contribution_matrices(raw,n)
        blocks=[dict(ket_states=ket,bra_states=bra) for ket,bra in prepared.state_list_pairs]
        return AnalyticTermContributions.collect(evaluate,order,orders=orders,term_orders=term_orders,
            validate=validate,symbol=symbol,units=units,state_blocks=blocks,component_names=component_names,
            metadata=dict(kind='operator',state_specific_degeneracies=state_specific_degeneracies),atol=atol,rtol=rtol)

    @_timed_evaluation('Transition-moment term contributions (optional)')
    def get_transition_moment_term_contributions(self, states, order=None, *,
            orders=None, term_orders=None, validate=True, dipole_expansion=None, axes=None,
            degeneracy_specs=None, state_specific_degeneracies=True, atol=1e-11, rtol=1e-9, **options):
        """Decompose transition amplitudes, retaining native derivative factorials.

        These are amplitude contributions. Intensities also contain cross terms
        and must not be obtained by adding squared individual contributions.
        """
        from .Corrections import AnalyticTermContributions
        self._contribution_options(options)
        if order is None:order=self.order if self.order is not None else len(self.eval.expansions)-1
        axes=[0,1,2] if axes is None else list(axes)
        prepared=self.prep_states(states,degeneracy_specs=degeneracy_specs,logger=options.get('logger'))
        def evaluate(filters,n):
            raw=self.get_transition_moment_corrections(prepared,order=n,terms=filters,
                dipole_expansion=dipole_expansion,axes=axes,
                state_specific_degeneracies=state_specific_degeneracies,**options)
            return self._operator_contribution_matrices(raw,n)
        blocks=[dict(ket_states=ket,bra_states=bra) for ket,bra in prepared.state_list_pairs]
        return AnalyticTermContributions.collect(evaluate,order,orders=orders,term_orders=term_orders,
            validate=validate,symbol='mu',units='atomic dipole',state_blocks=blocks,
            component_names=['mu_'+{0:'x',1:'y',2:'z'}.get(axis,str(axis)) for axis in axes],
            metadata=dict(kind='transition_moment_amplitude',state_specific_degeneracies=state_specific_degeneracies),atol=atol,rtol=rtol)

    @_timed_evaluation('Hamiltonian term contributions (optional)')
    def get_hamiltonian_term_contributions(self, states, order=None, *,
            orders=None, term_orders=None, validate=True, degeneracy_specs=None,
            hamiltonian_corrections=None, state_specific_degeneracies=True,
            atol=1e-11, rtol=1e-9, **options):
        """Full <bra|H|ket> decomposition in the resolved reference-state basis.

        Resolved resonance blocks and normalization are retained. Every ordered
        state pair is evaluated; individual terms are never mirrored. Diagonal
        entries include absolute state energies, before ground subtraction.
        """
        from .Corrections import AnalyticTermContributions
        self._contribution_options(options)
        if order is None:order=self.order if self.order is not None else len(self.eval.expansions)-1
        prepared=self.prep_states(states,degeneracy_specs=degeneracy_specs,logger=options.get('logger'))
        references=np.asarray(prepared.flat_space.state_list,dtype=int)
        pairs=[[state,references] for state in references]
        degenerate_states=self._eval_degeneracies(prepared,state_specific_degeneracies)
        degenerate_blocks=prepared.flat_space.degenerate_states
        evaluator=self.eval if hamiltonian_corrections is None else self.eval.modify_hamiltonian(hamiltonian_corrections)
        def evaluate(filters,n):
            raw=evaluator.get_hamiltonian_operator_corrections(pairs,order=n,terms=filters,
                degenerate_states=degenerate_states,degenerate_blocks=degenerate_blocks,**options)
            result={}
            for k in range(n+1):
                columns=[]
                for ket in references:
                    row=int(raw.initial_states.find([ket])[0])
                    indices=raw.final_states[row].find(references)
                    columns.append(-np.asarray(raw.corrections[row][k])[indices])
                result[k]=[[np.stack(columns,axis=1)]]
            return result
        groups=None if degenerate_blocks is None else [np.asarray(group,dtype=int).tolist() for group in degenerate_blocks]
        return AnalyticTermContributions.collect(evaluate,order,orders=orders,term_orders=term_orders,
            validate=validate,symbol='H',units='Hartrees',state_blocks=[dict(ket_states=references,bra_states=references)],
            component_names=['H'],metadata=dict(kind='hamiltonian',resolved_resonance_blocks=groups,
                state_specific_degeneracies=state_specific_degeneracies,absolute_state_energies=True,
                intermediate_normalization=bool(evaluator.solver.intermediate_normalization),
                resonance_condition=repr(getattr(evaluator.solver,'resonance_condition',None))),atol=atol,rtol=rtol)

    def get_freqs(self, states, order=None, degeneracy_specs=None, return_corrections=False, verbose=False,
                  state_specific_degeneracies=True):
        """
        **LLM Docstring**

        Compute the vibrational transition frequencies (in wavenumbers) for the given target states, relative to the ground/reference state.

        :param states: the target states to compute frequencies for
        :type states: object
        :param order: the perturbation-theory order to compute to
        :type order: int | None
        :param degeneracy_specs: the degeneracy specification(s) to apply
        :type degeneracy_specs: object | None
        :param return_corrections: whether to also return the raw per-order energy corrections
        :type return_corrections: bool
        :param verbose: whether to log detailed evaluation progress
        :type verbose: bool
        :return: `(zpe, freqs)`, or `((zpe, freqs), corrections)` if `return_corrections` is set
        :rtype: tuple
        """
        states = self.prep_states(states, degeneracy_specs=degeneracy_specs)
        corrs = self.get_energy_corrections(
            states, order=order, verbose=verbose,
            state_specific_degeneracies=state_specific_degeneracies
        )
        engs = np.sum(corrs, axis=0) * UnitsData.convert("Hartrees", "Wavenumbers")
        freqs = (engs[1:] - engs[0])
        spec_data = engs[0], freqs
        if return_corrections:
            return spec_data, corrs
        else:
            return spec_data

    @_timed_evaluation('Effective Hamiltonian correction call (total)')
    def get_reexpressed_hamiltonian(self, states, order=None,
                                    degeneracy_specs=None, only_degenerate_terms=True,
                                    verbose=False,
                                    hamiltonian_corrections=None,
                                    state_specific_degeneracies=True,
                                    **opts):
        """
        **LLM Docstring**

        Build the deperturbed (degenerate-block) Hamiltonian matrices for each degenerate group of states, re-expressing the analytic Hamiltonian corrections in the basis of each group and summing them into square correction matrices.

        :param states: the target states (used to resolve degenerate groupings)
        :type states: object
        :param order: the perturbation-theory order to compute to
        :type order: int | None
        :param degeneracy_specs: the degeneracy specification(s) to apply
        :type degeneracy_specs: object | None
        :param only_degenerate_terms: whether to include only the strictly degenerate-coupling terms in the reexpressed Hamiltonian
        :type only_degenerate_terms: bool
        :param verbose: whether to log detailed evaluation progress
        :type verbose: bool
        :param hamiltonian_corrections: extra Hamiltonian corrections to fold in
        :type hamiltonian_corrections: object | None
        :param opts: extra options forwarded to the underlying evaluator
        :type opts: dict
        :return: `(all_mats, all_corrs)` -- the summed Hamiltonian matrix and the individual per-order correction matrices, one entry per degenerate group; `None` if there are no degenerate states
        :rtype: tuple | None
        """
        states = self.prep_states(states, degeneracy_specs=degeneracy_specs, logger=opts.get('logger'))
        degs = self._eval_degeneracies(states, state_specific_degeneracies)
        if states.flat_space.degenerate_states is None: return None
        # TODO: break these degenerate states down into directly connected blocks again
        #       for efficiency sake in the case that we got pairs for our polyads
        deg_groups = states.flat_space.degenerate_states
        # raise Exception(deg_groups, degs)
        all_corrs = []
        all_mats = []
        for group in deg_groups:
            ham_corrs = self.eval.get_reexpressed_hamiltonian(
                group,
                order=order,
                degenerate_states=degs,
                degenerate_blocks=deg_groups,
                only_degenerate_terms=only_degenerate_terms,
                hamiltonian_corrections=hamiltonian_corrections,
                verbose=verbose, **opts
            )
            corr_mats = self.construct_corrections_matrix(group, ham_corrs)
            all_corrs.append(corr_mats)
            all_mats.append(sum(corr_mats))
        return all_mats, all_corrs

    def get_wfc_test_states(self, input_states:BasisStateSpace, energy_window):
        """
        **LLM Docstring**

        Identify the candidate states that could plausibly be strongly coupled (via wavefunction-correction magnitude) to a given set of input states, based purely on energy proximity (within `energy_window`) and the maximum possible change in quantum numbers implied by the Hamiltonian expansion's term structure.

        :param input_states: the states to find coupling candidates for
        :type input_states: BasisStateSpace
        :param energy_window: the energy window (around each input state's own energy) to search within
        :type energy_window: float
        :return: the candidate coupling states for each input state
        :rtype: list[BasisStateSpace]
        """
        exc = input_states.excitations
        freqs = self.eval.freqs

        engs = np.dot(exc, freqs)
        quanta = np.sum(exc, axis=1)
        windows = [
            [max(e - energy_window, 0), e + energy_window]
            for e in engs
        ]
        max_state = np.sum(exc, axis=0)
        max_change = max([
            len(h.terms) if h.order > 0 else 0
            for h in self.eval.solver.hamiltonian_expansion
            ])
        max_state = max_state + max_change
        min_quanta = quanta - max_change
        max_quanta = quanta + max_change

        return BasisStateSpace.states_in_windows(
            freqs,
            windows,
            max_state=max_state,
            min_quantas=min_quanta,
            max_quantas=max_quanta
        )

    def get_test_wfn_corrs(self, input_states:BasisStateSpace, energy_window,
                           order=None, degenerate_states=None, target_orders=None,
                           state_specific_degeneracies=True):
        """
        We take the expansions and frequencies that we have and at find the possible terms
        that could possibly lead to a correction greater than the specified threshold
        To do this, we first determine from the expansions what magnitude of energy difference
        could possible lead to terms above this threshold

        ``target_orders`` evaluates only the requested rows while retaining the
        normal rectangular correction result; the other rows are zero-filled.
        This is used by iterative strong-coupling identification so its second
        pass does not evaluate zeroth- or first-order amplitudes again.
        """
        state_pairs = [
                [input, tests] for input, tests in
                zip(input_states.excitations, self.get_wfc_test_states(input_states, energy_window))
                if len(tests) > 0
            ]
        if len(state_pairs) == 0:
            return None
        else:
            if order is None and degenerate_states is None and target_orders is None:
                return self.get_wavefunction_corrections(
                    state_pairs, state_specific_degeneracies=state_specific_degeneracies
                )
            states = self.prep_states(state_pairs)
            if degenerate_states is None:
                degenerate_states = self._eval_degeneracies(states, state_specific_degeneracies)
            elif state_specific_degeneracies and not isinstance(degenerate_states, dict):
                degenerate_states = DegeneracySpec.state_specific_pairs(
                    DegeneracySpec.merge_state_blocks(degenerate_states)
                ) if len(degenerate_states) else None
            if isinstance(degenerate_states, dict) and not degenerate_states:
                degenerate_states = None
            return self.eval.get_wavefunction_corrections(
                self.prep_eval_state_pairs(states), order=order,
                degenerate_states=degenerate_states, target_orders=target_orders
            )

    @staticmethod
    def format_strong_couplings_report(couplings, join=True):
        """Format threshold-selected analytic WFC links by source and order.

        ``couplings`` contains ``(source_index, source_excitation,
        {order: [partner_excitation, ...]})`` entries from the same threshold
        comparisons used to assemble the degenerate state groups.  Keep the
        index only for deterministic ordering; display states using the
        runner's standard spectroscopic state labels.
        """
        lines = []
        for _, source, by_order in sorted(couplings, key=lambda item: item[0]):
            lines.append("state: {}".format(StateMaker.parse_state(source)))
            for order, partners in sorted(by_order.items()):
                prefix = " order {} ".format(order)
                for pos, partner in enumerate(partners):
                    lines.append(
                        (prefix if pos == 0 else " " * len(prefix))
                        + StateMaker.parse_state(partner)
                    )
        if not lines:
            lines = ["None"]
        return "\n".join(lines) if join else lines

    def log_strong_couplings(self, couplings, threshold):
        """Report the couplings actually admitted by ``wfc_threshold``."""
        with self.logger.block(
                tag="Strongly coupled states (threshold={})".format(threshold)):
            self.logger.log_print(
                self.format_strong_couplings_report(couplings, join=False)
            )

    def format_energies_table(self, states, energies, energy_corrections, zpe_pos, number_format=".3f"):
        """
        **LLM Docstring**

        Format a table of state energies/frequencies alongside their per-order corrections, converting to wavenumbers and displaying every non-zero-point-energy state as a frequency shift relative to the ZPE.

        :param states: the states the energies correspond to
        :type states: MultiVPTStateSpace
        :param energies: the total energies (in Hartrees), one per state
        :type energies: np.ndarray
        :param energy_corrections: the per-order energy corrections (in Hartrees)
        :type energy_corrections: np.ndarray
        :param zpe_pos: the index of the zero-point-energy (reference) state
        :type zpe_pos: int
        :param number_format: the format spec used for each numeric column
        :type number_format: str
        :return: the formatted table
        :rtype: str
        """

        nord = len(energy_corrections)
        energy_table_formatter = TableFormatter(
            [StateMaker.parse_state, number_format] + [number_format] * nord,
            row_padding="  ",
            column_join=" | "
        )

        h2w = UnitsData.convert("Hartrees", "Wavenumbers")

        energies = energies * h2w
        flat_corrs = np.array(energy_corrections).T * h2w

        table_data = [
            [s, (e - energies[zpe_pos])  if i != zpe_pos else e] + list((c - flat_corrs[zpe_pos]) if i != zpe_pos else c)
            for i,(s, e, c) in enumerate(
                zip(states.state_list, energies, flat_corrs)
            )
        ]

        return energy_table_formatter.format(
            [
                ["", "", "Corrections"],
                ["State", "ZPE/Freq."] + [str(i*2) for i in range(nord)]
            ],
            table_data,
            header_spans=[
                [1, 1, nord],
                [1, 1] + [1]*nord
            ]
        )

    def format_degenerate_energies_table(self, states, energies, deperturbed_energies, zpe_pos, number_format=".3f"):
        """
        **LLM Docstring**

        Format a table comparing each state's degenerate-perturbation-theory-corrected energy/frequency against its deperturbed counterpart, both relative to the zero-point energy.

        :param states: the states the energies correspond to
        :type states: MultiVPTStateSpace
        :param energies: the degenerate-corrected total energies (in Hartrees)
        :type energies: np.ndarray
        :param deperturbed_energies: the deperturbed total energies (in Hartrees)
        :type deperturbed_energies: np.ndarray
        :param zpe_pos: the index of the zero-point-energy (reference) state
        :type zpe_pos: int
        :param number_format: the format spec used for each numeric column
        :type number_format: str
        :return: the formatted table
        :rtype: str
        """

        energy_table_formatter = TableFormatter(
            [StateMaker.parse_state, number_format, number_format],
            row_padding="  ",
            column_join=" | ",
            headers=[
                ["", "Degenerate", "Deperturbed"],
                ["State", "ZPE/Freq.", "ZPE/Freq."]
            ]
        )

        h2w = UnitsData.convert("Hartrees", "Wavenumbers")

        energies = energies * h2w
        deperturbed_energies = deperturbed_energies * h2w

        table_data = [
            [s, (e - energies[zpe_pos]) if i != zpe_pos else e, (d - energies[zpe_pos]) if i != zpe_pos else d]
            for i,(s, e, d) in enumerate(
                zip(states.state_list, energies, deperturbed_energies)
            )
        ]

        return energy_table_formatter.format(
            table_data
        )

    def format_transition_moment_table(self,
                                       states, transition_moments, transition_moment_corrections,
                                       number_format=".8f"):
        """
        **LLM Docstring**

        Format a table of transition-dipole moments (and their per-order corrections) for each initial-state block in a `MultiVPTStateSpace`, with a labeled header separating each initial state's sub-table when there's more than one.

        :param states: the initial/final state pairs the transition moments correspond to
        :type states: MultiVPTStateSpace
        :param transition_moments: the per-axis, per-block final transition moments
        :type transition_moments: list
        :param transition_moment_corrections: the per-axis, per-block, per-order transition-moment corrections
        :type transition_moment_corrections: list
        :param number_format: the format spec used for each numeric column
        :type number_format: str
        :return: the formatted table(s), concatenated with initial-state header separators
        :rtype: str
        """

        #transition_moment_corrections : xyz x state block
        nord = len(transition_moment_corrections)
        tmom_table_formatter = TableFormatter(
            [StateMaker.parse_state] + [number_format] * (3*(1+nord)),
            row_padding="  ",
            column_join=" | ",
            headers=[
                ["", "Transition Moment"] + ["Order {}".format(i) for i in range(nord)],
                ["States"] + (["x", "y", "z"]*(1+nord))
            ],
            header_spans=[
                [1] + [3]*(1+nord),
                [1] + [1]*(3*(1+nord))
            ]
        )

        all_tables = []
        for i,(initial_states, final_states) in enumerate(states.state_list_pairs):
            for j,init in enumerate(initial_states):
                submoms = [axis_moms[i][j] for axis_moms in transition_moments]
                submom_mor_corrs = [
                    np.array([order_mom_corrs[j] for order_mom_corrs in axis_moms_corrs[i]]).T
                    for axis_moms_corrs in transition_moment_corrections
                ]

                table_data = [
                    [s, tx, ty, tz] + list(sum(zip(cx, cy, cz), ()))
                    for i, (s, tx, ty, tz, cx, cy, cz) in enumerate(
                        zip(final_states, *submoms, *submom_mor_corrs)
                    )
                ]
                fmt_table = tmom_table_formatter.format(table_data)
                if (
                    np.sum(init) > 0
                    or len(initial_states) > 1
                        or len(states.state_list_pairs) > 1
                ):
                    state_fmt = StateMaker.parse_state(init)
                    tlen = len(fmt_table.split("\n", 1)[0])
                    pad = (tlen - 2 - len(state_fmt))//2
                    all_tables.append("="*pad + " " + state_fmt + " " + "="*pad)
                all_tables.append(fmt_table)

        return "\n".join(all_tables)

    def format_operators_table(self,
                              states, keys, operator_values, operator_corrections,
                              number_format=".8f"
                              ):
        """
        **LLM Docstring**

        Format a table of arbitrary operator expectation values (and their per-order corrections) for each initial-state block in a `MultiVPTStateSpace`, with a labeled header separating each initial state's sub-table when there's more than one.

        :param states: the initial/final state pairs the operator values correspond to
        :type states: MultiVPTStateSpace
        :param keys: the operator names/labels, used as column headers
        :type keys: Iterable
        :param operator_values: the per-operator, per-block final operator values
        :type operator_values: list
        :param operator_corrections: the per-operator, per-block, per-order operator corrections
        :type operator_corrections: list
        :param number_format: the format spec used for each numeric column
        :type number_format: str
        :return: the formatted table(s), concatenated with initial-state header separators
        :rtype: str
        """

        nord = len(operator_corrections[0][0])
        nop = len(keys)
        operator_table_formatter = TableFormatter(
            [StateMaker.parse_state] + [number_format] * (nop*(1+nord)),
            row_padding="  ",
            column_join=" | ",
            headers=[
                ["", "Operator"] + ["Order {}".format(i) for i in range(nord)],
                ["States"] + list(keys) * (nord+1)
            ],
            header_spans=[
                [1] + [nop]*(1+nord),
                [1] + [1]*(nop*(1+nord))
            ]
        )

        all_tables = []
        for i,(initial_states, final_states) in enumerate(states.state_list_pairs):
            for j,init in enumerate(initial_states):
                submoms = [axis_moms[i][j] for axis_moms in operator_values]
                submom_mor_corrs = [
                    np.array([order_mom_corrs[j] for order_mom_corrs in op_corrs[i]]).T
                    for op_corrs in operator_corrections
                ]

                csubs = [
                    list(sum(zip(*csub), ()))
                    for csub in zip(*submom_mor_corrs)
                ]
                cvals = [
                    list(p)
                    for p in zip(*submoms)
                ]
                table_data = [
                    [s] + op_vals + csub
                    # list(data)
                    for i, (s, op_vals, csub) in enumerate(
                        zip(final_states, cvals, csubs)
                    )
                ]
                # raise Exception(...)
                fmt_table = operator_table_formatter.format(table_data)
                if (
                    np.sum(init) > 0
                    or len(initial_states) > 1
                        or len(states.state_list_pairs) > 1
                ):
                    state_fmt = StateMaker.parse_state(init)
                    tlen = len(fmt_table.split("\n", 1)[0])
                    pad = (tlen - 2 - len(state_fmt))//2
                    all_tables.append("="*pad + " " + state_fmt + " " + "="*pad)
                all_tables.append(fmt_table)

        return "\n".join(all_tables)

    def format_spectrum_table(self, states, harmonic_spectra, spectra, deperturbed_spectra=None, number_format=".3f"):
        """
        **LLM Docstring**

        Format a table of harmonic, anharmonic, and (optionally) deperturbed IR spectra for each initial-state block in a `MultiVPTStateSpace`, with a labeled header separating each initial state's sub-table when there's more than one.

        :param states: the initial/final state pairs the spectra correspond to
        :type states: MultiVPTStateSpace
        :param harmonic_spectra: the per-block harmonic `DiscreteSpectrum` objects
        :type harmonic_spectra: list
        :param spectra: the per-block anharmonic `DiscreteSpectrum` objects
        :type spectra: list
        :param deperturbed_spectra: the per-block deperturbed `DiscreteSpectrum` objects, if degenerate treatment was applied
        :type deperturbed_spectra: list | None
        :param number_format: the format spec used for each numeric column
        :type number_format: str
        :return: the formatted table(s), concatenated with initial-state header separators
        :rtype: str
        """
        tmom_table_formatter = TableFormatter(
            [StateMaker.parse_state] + [number_format] * (4 if deperturbed_spectra is None else 6),
            row_padding="  ",
            column_join=" | ",
            headers=[
                ["", "Harmonic", "Anharmonic"] + ([] if deperturbed_spectra is None else ["Deperturbed"]),
                ["States"] + ["Freq.", "Int."] * (2 if deperturbed_spectra is None else 3)
            ],
            header_spans=[
                [1] + [2] * (2 if deperturbed_spectra is None else 3),
                [1] + [1]*(4 if deperturbed_spectra is None else 6)
            ]
        )

        all_tables = []
        for i,(initial_states, final_states) in enumerate(states.state_list_pairs):
            for j,init in enumerate(initial_states):
                spec = spectra[i][j]# type: DiscreteSpectrum
                harm = harmonic_spectra[i][j]# type: DiscreteSpectrum
                dep = deperturbed_spectra[i][j] if deperturbed_spectra is not None else None

                table_data = [
                    list(x)
                    for x in (
                        zip(final_states, harm.frequencies, harm.intensities, spec.frequencies, spec.intensities)
                            if deperturbed_spectra is None else
                        zip(final_states,
                            harm.frequencies, harm.intensities,
                            spec.frequencies, spec.intensities,
                            dep.frequencies, dep.intensities
                            )
                    )
                ]
                fmt_table = tmom_table_formatter.format(table_data)
                if (
                    np.sum(init) > 0
                    or len(initial_states) > 1
                        or len(states.state_list_pairs) > 1
                ):
                    state_fmt = StateMaker.parse_state(init)
                    tlen = len(fmt_table.split("\n", 1)[0])
                    pad = (tlen - 2 - len(state_fmt))//2
                    all_tables.append("="*pad + " " + state_fmt + " " + "="*pad)
                all_tables.append(fmt_table)

        return "\n".join(all_tables)

    def prep_operators(self, operator_expansions, operator_terms, order=None):
        """
        **LLM Docstring**

        Normalize a user-supplied operator specification (raw expansion coefficients, in either list or named-dict form) into the fully-expanded per-mode-basis operator terms needed for correction calculations, using `self.ham.prep_operator_terms` to expand raw finite coefficients if pre-expanded `operator_terms` weren't already given directly.

        :param operator_expansions: raw operator expansion coefficients (a single operator's coefficient list, a list of such lists, or a name-keyed dict of them), used if `operator_terms` isn't given
        :type operator_expansions: object | None
        :param operator_terms: already-expanded per-mode-basis operator terms (a single list, a list of lists, or a name-keyed dict), used directly if given
        :type operator_terms: object | None
        :param order: the expansion order to expand `operator_expansions` to; inferred from the coefficient list length if not given
        :type order: int | None
        :return: `(keys, operator_terms)` -- the resolved operator names/indices and their expanded per-mode-basis terms
        :rtype: tuple
        """
        # if dipole_expansion is None:
        if order is None:
            if self.expansion_order is not None:
                order = self.expansion_order.get('dipole', None)

        if operator_terms is None:
            if operator_expansions is None:
                return None, None

            if hasattr(operator_expansions, 'items'):
                keys = list(operator_expansions.keys())
                operator_expansions = list(operator_expansions.values())
            else:
                if nput.is_numeric_array_like(operator_expansions[0]):
                    operator_expansions = [operator_expansions]
                keys = None

            if order is not None:
                order = len(operator_expansions[0]) - 1

            operator_terms = [
                self.ham.prep_operator_terms(o, order=order)[1:]
                for o in operator_expansions
            ]
            if keys is not None:
                operator_terms = {
                    k:o
                    for k,o in zip(keys, operator_terms)
                }

        if hasattr(operator_terms, 'items'):
            keys = list(operator_terms.keys())
            operator_terms = list(operator_terms.values())
        else:
            if nput.is_numeric_array_like(operator_terms[0]):
                operator_terms = [operator_terms]
            keys = np.arange(len(operator_terms))

        return keys, operator_terms

    matrix_formatting_options = dict(
        linewidth=1e8, threshold=1e8, suppress=True, precision=3
    )
    def format_matrix(self, ham):
        """
        **LLM Docstring**

        Format a matrix as a plain-text string using this class's standard print options (fixed precision, no truncation, suppressed scientific notation), stripping the outer bracket characters for a cleaner look.

        :param ham: the matrix to format
        :type ham: np.ndarray | object
        :return: the formatted matrix string
        :rtype: str
        """
        ham = np.asanyarray(ham)
        with np.printoptions(**self.matrix_formatting_options):
            return str(ham).replace("[", " ").replace("]", " ")

    def modify_hamiltonian(self, hamiltonian_corrections):
        """
        **LLM Docstring**

        Build a new `AnalyticVPTRunner` whose underlying evaluator has extra Hamiltonian corrections applied, via `PerturbationTheoryEvaluator.modify_hamiltonian`, preserving this runner's order/expansion-order/dipole-expansion/logger settings.

        :param hamiltonian_corrections: the Hamiltonian corrections to apply (e.g. local-mode coupling terms)
        :type hamiltonian_corrections: object
        :return: the new runner with the modified Hamiltonian
        :rtype: AnalyticVPTRunner
        """
        return type(self)(
            self.eval.modify_hamiltonian(hamiltonian_corrections),
            order=self.order,
            expansion_order=self.expansion_order,
            dipole_expansion = self.dipole_expansion,
            logger=self.logger,
            block_recurrence=self.eval.block_recurrence
        )

    @classmethod
    def _prep_deg_pair_msg(cls, pairs, max_pairs=1000, fmt="{l} <-> {r}"):
        """
        **LLM Docstring**

        Format a list of degenerate state pairs as `"left <-> right"` log lines, truncating the middle of very long lists (showing only the first and last halves, separated by an ellipsis) to keep the log readable.

        :param pairs: the `(left, right)` state pairs to format
        :type pairs: list[tuple]
        :param max_pairs: the maximum number of pairs to display before truncating
        :type max_pairs: int
        :param fmt: the format string used for each pair, given `l`/`r` keyword values
        :type fmt: str
        :return: the formatted log lines
        :rtype: list[str]
        """
        if len(pairs) > max_pairs:
            w = max_pairs // 2
            return [
                fmt.format(
                    l=StateMaker.parse_state(l),
                    r=StateMaker.parse_state(r),
                )
                for l, r in pairs[:w]
            ] + [str(...)] + [
                fmt.format(
                    l=StateMaker.parse_state(l),
                    r=StateMaker.parse_state(r),
                )
                for l, r in pairs[-w:]
            ]
        return [
            fmt.format(
                l=StateMaker.parse_state(l),
                r=StateMaker.parse_state(r),
            )
            for l, r in pairs
        ]

    hamiltonian_correction_modification_type = 'degenerate'
    @_timed_evaluation('Analytic VPT run (total)')
    def run_VPT(self,
                states,
                calculate_intensities=True,
                operator_expansions=None,
                operator_terms=None,
                operator_type=None,
                order=None,
                verbose=False,
                degeneracy_specs=None,
                handle_degeneracies=True,
                zero_cutoff=None,
                transition_moment_terms=None,
                hamiltonian_corrections=None,
                clear_caches=True,
                hamiltonian_correction_type=None,
                only_degenerate_terms=True,
                state_specific_degeneracies=True,
                force_return_on_crash=True,
                compile=None,
                operator_action_expansion=False,
                evaluation_mode=None
                ):
        """Run with the configured compilation policy, or an explicit per-call override."""
        previous=self.eval.compile_expressions
        if compile is not None:self.eval.compile_expressions=compile is not False
        from .Evaluators import compiled_evaluation_context
        evaluation_options = dict(self.eval.evaluation_options)
        if evaluation_mode is not None:
            evaluation_options['evaluation_mode'] = evaluation_mode
        try:
            with compiled_evaluation_context(
                    self.eval.expression_store if self.eval.compile_expressions else None,
                    self.eval.compilation_options, evaluation_options, self.eval.parallelizer):
                return self._run_VPT(
                    states=states,
                    calculate_intensities=calculate_intensities,
                    operator_expansions=operator_expansions,
                    operator_terms=operator_terms,
                    operator_type=operator_type,
                    order=order,
                    verbose=verbose,
                    degeneracy_specs=degeneracy_specs,
                    handle_degeneracies=handle_degeneracies,
                    zero_cutoff=zero_cutoff,
                    transition_moment_terms=transition_moment_terms,
                    operator_action_expansion=operator_action_expansion,
                    hamiltonian_corrections=hamiltonian_corrections,
                    clear_caches=clear_caches,
                    hamiltonian_correction_type=hamiltonian_correction_type,
                    only_degenerate_terms=only_degenerate_terms,
                    state_specific_degeneracies=state_specific_degeneracies,
                    force_return_on_crash=force_return_on_crash,

                )
        finally:self.eval.compile_expressions=previous

    def _run_VPT(self,
                states,
                calculate_intensities=True,
                operator_expansions=None,
                operator_terms=None,
                operator_type=None,
                order=None,
                verbose=False,
                degeneracy_specs=None,
                handle_degeneracies=True,
                zero_cutoff=None,
                transition_moment_terms=None,
                hamiltonian_corrections=None,
                clear_caches=True,
                hamiltonian_correction_type=None,
                only_degenerate_terms=True,
                state_specific_degeneracies=True,
                force_return_on_crash=True,
                operator_action_expansion=False
                ):
        """
        **LLM Docstring**

        Top-level entry point for running a full analytic VPT calculation on a set of target states: optionally injects local-mode coupling terms (and/or applies other Hamiltonian corrections, either up front via `modify_hamiltonian` or as post-hoc corrections during the solve), resolves the degenerate-state structure, computes energies/wavefunction corrections/transition moments/operator values (with strong-coupling-based degenerate-state extension if requested), and assembles the results into formatted output tables and spectra.

        :param states: the target states (and, optionally, initial states) to compute
        :type states: object
        :param calculate_intensities: whether to compute transition moments/IR intensities
        :type calculate_intensities: bool
        :param operator_expansions: extra operator expansions to additionally evaluate corrections for
        :type operator_expansions: object | None
        :param operator_terms: pre-expanded operator terms to additionally evaluate corrections for
        :type operator_terms: object | None
        :param operator_type: the operator symmetry/rank type, forwarded to the correction evaluator
        :type operator_type: str | int | None
        :param order: the perturbation-theory order to compute to
        :type order: int | None
        :param verbose: whether to log detailed evaluation progress
        :type verbose: bool
        :param degeneracy_specs: the degeneracy specification(s) to apply
        :type degeneracy_specs: object | None
        :param handle_degeneracies: whether to apply degenerate-perturbation-theory handling at all
        :type handle_degeneracies: bool
        :param zero_cutoff: the magnitude below which a term is treated as exactly zero
        :type zero_cutoff: float | None
        :param transition_moment_terms: restrict the transition-moment evaluation to specific term contributions
        :type transition_moment_terms: object | None
        :param hamiltonian_corrections: extra Hamiltonian corrections to apply, either up front (`'primary'`) or as post-hoc adjustments (`'degenerate'`), per `hamiltonian_correction_type`
        :type hamiltonian_corrections: object | None
        :param clear_caches: whether to clear the global analytic-solver caches before running
        :type clear_caches: bool
        :param hamiltonian_correction_type: `'primary'` to fold `hamiltonian_corrections` into the Hamiltonian itself before solving, or `'degenerate'`/other to apply them only within degenerate blocks; defaults to `self.hamiltonian_correction_modification_type`
        :type hamiltonian_correction_type: str | None
        :param only_degenerate_terms: whether the reexpressed Hamiltonian should include only strictly degenerate-coupling terms
        :type only_degenerate_terms: bool
        :param state_specific_degeneracies: use each state's actual merged block neighbors (default True); False selects the legacy global relations
        :type state_specific_degeneracies: bool
        :param force_return_on_crash: whether to catch exceptions during the run and still return whatever partial results were computed, rather than propagating the error
        :type force_return_on_crash: bool
        :return: the computed VPT results (energies, wavefunction data, spectra, and formatted tables)
        :rtype: object
        """
        if hamiltonian_correction_type is None:
            hamiltonian_correction_type = self.hamiltonian_correction_modification_type
        if self.local_mode_couplings:
            if hamiltonian_corrections is not None:
                hamiltonian_corrections = list(hamiltonian_corrections)
                if len(hamiltonian_corrections) < len(self.eval.expansions):
                    nd = len(self.eval.expansions) - len(hamiltonian_corrections)
                    hamiltonian_corrections = hamiltonian_corrections + [[] for _ in range(nd)]
            else:
                hamiltonian_corrections = [[] for _ in range(len(self.eval.expansions))]
            couplings = []
            v0, g0 = self.local_mode_couplings
            if v0 is not None:
                couplings.append([("x", "x"), v0/2])
            if g0 is not None:
                couplings.append([("p", "p"), g0/2])
            hamiltonian_corrections[self.local_mode_coupling_order] = (
                list(hamiltonian_corrections[self.local_mode_coupling_order]) + couplings
            )

        if hamiltonian_correction_type == 'primary':
            self = self.modify_hamiltonian(hamiltonian_corrections)
            hamiltonian_corrections = None


        with self.logger.block(tag="Running VPT"):

            states = self.prep_states(states, degeneracy_specs=degeneracy_specs)
            basis = states.flat_space.state_space
            if states.flat_space.degenerate_pairs is not None:
                with self.logger.block(tag="Using degenerate pairs:"):
                    self.logger.log_print(
                        states.flat_space.degenerate_pairs,
                        message_prepper=lambda a:self._prep_deg_pair_msg(a)
                    )

            try:
                zpe_pos = basis.find([[0] * basis.ndim])
            except IndexError:
                zpe_pos = 0 # do this better in the future...
            else:
                zpe_pos = zpe_pos[0]

            corrs = AnalyticPerturbationTheoryCorrections(basis, states.state_list_pairs, logger=self.logger)
            try:
                with self.logger.block(tag="Calculating frequency corrections"):
                    with _timed_vpt_step(self.logger, 'Energy corrections', self.eval):
                        energy_corrections = self.get_energy_corrections(
                            states,
                            order=order,
                            verbose=verbose,
                            zero_cutoff=zero_cutoff,
                            state_specific_degeneracies=state_specific_degeneracies
                        )
                    corrs.energy_corrections = energy_corrections

                    if order is None:
                        order = len(energy_corrections)

                    # def format_num(e):
                    #     return "{.3f}".format(e) if e != 0 else "-"

                    if states.flat_space.degenerate_pairs is not None:
                        tag = ["Deperturbed"]
                    else:
                        tag = []
                    self.logger.log_print(
                        tag + ["{energy_table}"],
                        preformatter=lambda **kw: dict(
                            kw,
                            energy_table=self.format_energies_table(
                                states.flat_space,
                                corrs.deperturbed_energies,
                                energy_corrections,
                                zpe_pos
                            )
                        )
                    )


                h2w = UnitsData.convert("Hartrees", "Wavenumbers")
                if handle_degeneracies and states.flat_space.degenerate_states is not None:
                    corrs.degenerate_states = states.flat_space.degenerate_states
                    with self.logger.block(tag="Handling degeneracies"):
                        with self.logger.block(tag="Calculating effective Hamiltonians..."):
                            with _timed_vpt_step(self.logger, 'Effective Hamiltonian corrections', self.eval):
                                _, degenerate_corrs = self.get_reexpressed_hamiltonian(
                                    states,
                                    order=order,
                                    verbose=verbose,
                                    only_degenerate_terms=only_degenerate_terms,
                                    hamiltonian_corrections=hamiltonian_corrections,
                                    zero_cutoff=zero_cutoff,
                                    state_specific_degeneracies=state_specific_degeneracies
                                )
                        corrs.only_degenerate_terms = only_degenerate_terms
                        corrs.degenerate_hamiltonian_corrections = degenerate_corrs

                        zpe = corrs.deperturbed_energies[zpe_pos]
                        for block_num, (group, ham, tf) in enumerate(zip(
                                corrs.degenerate_states,
                                corrs.degenerate_hamiltonians,
                                corrs.degenerate_coefficients
                        )):
                            with self.logger.block(tag="Degenerate Block {n}", n=block_num+1):
                                self.logger.log_print("{s}",
                                                      s=group,
                                                      preformatter=lambda **kw: dict(
                                                          kw,
                                                          s="\n".join(
                                                              VPTStateMaker.parse_state(k)
                                                              for k in kw['s']
                                                          )
                                                      ))
                                with self.logger.block(tag="Effective Hamiltonian"):
                                    self.logger.log_print(
                                        "{ham}",
                                        ham=ham,
                                        preformatter=lambda **kw: dict(
                                            kw,
                                            ham=self.format_matrix((kw['ham'] - zpe * np.eye(len(ham))) * h2w)
                                        ))
                                with self.logger.block(tag='contributions'):
                                    self.logger.log_print(
                                        "{contribs}",
                                        contribs=tf,
                                        preformatter=lambda **kw: dict(
                                            kw,
                                            contribs=self.format_matrix(np.round(100 * (kw['contribs'] ** 2)))
                                        )
                                    )

                        self.logger.log_print(
                            ["Degenerate", "{energy_table}"],
                            preformatter=lambda **kw: dict(
                                kw,
                                energy_table=self.format_degenerate_energies_table(
                                    states.flat_space, corrs.energies, corrs.deperturbed_energies, zpe_pos
                                )
                            )
                        )

                if calculate_intensities:
                    with _timed_vpt_step(self.logger, 'Transition-moment corrections', self.eval):
                        transition_moments_corrs = self.get_transition_moment_corrections(
                            states,
                            order=order,
                            verbose=verbose,
                            zero_cutoff=zero_cutoff,
                            terms=transition_moment_terms,
                            state_specific_degeneracies=state_specific_degeneracies,
                            operator_action_expansion=operator_action_expansion
                        )
                    corrs.transition_moment_corrections = transition_moments_corrs

                    with self.logger.block(tag="Transition Moments:"):
                        self.logger.log_print(
                            ["{tmom_table}"],
                            preformatter=lambda **kw: dict(
                                kw,
                                tmom_table=self.format_transition_moment_table(
                                    states, corrs.transition_moments, corrs.transition_moment_corrections
                                )
                            )
                        )

                    if handle_degeneracies and states.flat_space.degenerate_states is not None:
                        self.logger.log_print(
                            ["{spec_table}"],
                            preformatter=lambda **kw: dict(
                                kw,
                                spec_table=self.format_spectrum_table(
                                    states, corrs.harmonic_spectra, corrs.spectra,
                                    deperturbed_spectra=corrs.deperturbed_spectra
                                )
                            )
                        )
                    else:
                        self.logger.log_print(
                            ["{spec_table}"],
                            preformatter=lambda **kw: dict(
                                kw,
                                spec_table=self.format_spectrum_table(
                                    states, corrs.harmonic_spectra, corrs.spectra
                                )
                            )
                        )

                keys, operators = self.prep_operators(operator_expansions, operator_terms, order)
                if operators is not None:
                    # keys, operators = self.prep_operators(operators)
                    with _timed_vpt_step(self.logger, 'Additional operator corrections', self.eval):
                        operator_corrections = self.get_operator_corrections(
                            operators,
                            states,
                            order=order,
                            verbose=verbose,
                            zero_cutoff=zero_cutoff,
                            check_single=False,
                            operator_type=operator_type,
                            state_specific_degeneracies=state_specific_degeneracies,
                            operator_action_expansion=operator_action_expansion
                        )
                    corrs.operator_corrections = operator_corrections
                    corrs.operator_keys = keys

                    with self.logger.block(tag="Operator Corrections:"):
                        self.logger.log_print(
                            ["{op_table}"],
                            preformatter=lambda **kw: dict(
                                kw,
                                op_table=self.format_operators_table(
                                    states,
                                    corrs.operator_keys,
                                    corrs.operator_values,
                                    corrs.operator_corrections
                                )
                            )
                        )

                if clear_caches:
                    self.clear_caches()
            except:
                if not force_return_on_crash:
                    raise
                else:
                    with self.logger.block(tag="Fatal error ocurred:"):
                        tb.print_exc()

            return corrs

    @classmethod
    def run_simple(cls,
                   system,
                   states,
                   # corrected_fundamental_frequencies=None,
                   calculate_intensities=True,
                   # plot_spectrum=False,
                   operator_expansions=None,
                   operator_terms=None,
                   operator_type=None,
                   verbose=False,
                   return_runner=False,
                   degeneracy_specs=None,
                   degeneracy_states=None,
                   handle_degeneracies=True,
                   zero_cutoff=None,
                   clear_caches=True,
                   hamiltonian_correction_type=None,
                   hamiltonian_corrections=None,
                   only_degenerate_terms=True,
                   state_specific_degeneracies=True,
                   force_return_on_crash=True,
                   *,
                   expressions_file=None,
                   expressions_folder=None,
                   ir_file=None,
                   compiled_file=None,
                   storage_backend=None,
                   evaluation_folder=None,
                   compile=True,
                   compilation_options=None,
                   evaluation_options=None,
                   evaluation_mode=None,
                   block_recurrence=True,
                   operator_action_expansion=False,
                   parallelizer=None,
                   **opts
                   ):
        """
        **LLM Docstring**

        Convenience one-shot entry point: builds an `AnalyticVPTRunner` for the given system (via `construct`) and immediately runs the full VPT calculation on it (via `run_VPT`).

        By default, final expressions compile in bounded reusable memory. Pass compile=False
        to disable compilation. compiled_file creates or reuses one self-contained
        library of fully prepared expressions; ir_file optionally retains their
        simplified mathematical source in a separate library. storage_backend is
        'portable' (JSON/NumPy interchange) or 'pickle' (trusted Python), defaulting
        to portable for new files. Existing entries load without symbolic rebuilding
        or structural compilation, including when transferred to another system.
        File-backed runs consume saved full-expression programs for either
        controller evaluation policy, without runtime symbolic projection.
        evaluation_folder independently enables numerical checkpoint/resume;
        omitting it leaves no persistent evaluation results. Energy,
        transition-moment and additional operator requests keep their normal
        result format and native resonance handling. No separate precompile call
        is required. expressions_file can still cache intermediate expressions.

        :param system: the molecule or system specification to run VPT on
        :type system: str | list | Molecule | VPTSystem
        :param states: the target states (and, optionally, initial states) to compute
        :type states: object
        :param calculate_intensities: whether to compute transition moments/IR intensities
        :type calculate_intensities: bool
        :param operator_expansions: extra operator expansions to additionally evaluate corrections for
        :type operator_expansions: object | None
        :param operator_terms: pre-expanded operator terms to additionally evaluate corrections for
        :type operator_terms: object | None
        :param operator_type: the operator symmetry/rank type
        :type operator_type: str | int | None
        :param verbose: whether to log detailed evaluation progress
        :type verbose: bool
        :param return_runner: whether to also return the constructed runner alongside the results
        :type return_runner: bool
        :param degeneracy_specs: the degeneracy specification(s) to apply
        :type degeneracy_specs: object | None
        :param handle_degeneracies: whether to apply degenerate-perturbation-theory handling at all
        :type handle_degeneracies: bool
        :param zero_cutoff: the magnitude below which a term is treated as exactly zero
        :type zero_cutoff: float | None
        :param clear_caches: whether to clear the global analytic-solver caches before running
        :type clear_caches: bool
        :param hamiltonian_correction_type: how to apply `hamiltonian_corrections`, forwarded to `run_VPT`
        :type hamiltonian_correction_type: str | None
        :param hamiltonian_corrections: extra Hamiltonian corrections to apply
        :type hamiltonian_corrections: object | None
        :param only_degenerate_terms: whether the reexpressed Hamiltonian should include only strictly degenerate-coupling terms
        :type only_degenerate_terms: bool
        :param state_specific_degeneracies: use each state's actual merged block neighbors (default True); False selects the legacy global relations
        :type state_specific_degeneracies: bool
        :param force_return_on_crash: whether to catch exceptions during the run and still return partial results
        :type force_return_on_crash: bool
        :param expressions_file: legacy intermediate-expression checkpoint, independent of expressions_folder
        Conditional resonance membership is inferred from degeneracy_specs
        through the existing state-space preparation and discovery pipeline;
        no separate resonance_condition is accepted.

        :param evaluation_mode: "direct" evaluates the original energy/operator expressions; "actions" evaluates exact occupation coefficients with runtime resonance domains. None selects "actions" for more than six active modes and "direct" otherwise, once during construction. The compile flag independently selects the numerical backend. With no explicit degeneracy_handling, actions selects filtered and direct selects projected. Explicit projected and conditional block evaluators require "direct".
        :param operator_action_expansion: legacy operator-only opt in to exact occupation-coefficient evaluation of transition moments and additional operators in the native filtered branch. Resonance domains bind at evaluation time.
        :param block_recurrence: include shared symbolic F[k] feedback and block normalization in filtered handling of resolved resonances (default True); False retains the legacy filtered recurrence for comparisons. In conditional handling, select the block recurrence (True) or ordered transformation (False). Projected handling is unchanged. F corrections stay in the DAG and resonance-change domains bind only at evaluation time.
        :param compile: Compile final expressions by default; False selects the uncompiled evaluator.
        :param expressions_folder: legacy directory cache for compiled symbolic shards
        :param ir_file: optional single-file mathematical IR library; requires compiled_file
        :param compiled_file: single-file prepared expression library, built or reused automatically
        :param storage_backend: 'portable' or 'pickle'; existing storage is preserved unless explicitly selected
        :param evaluation_folder: separate directory for resumable numerical tasks
        :param compilation_options: bounded compilation settings forwarded to the analytic evaluator
        :param evaluation_options: compiled task/batch sizes, resume, numerical and shared-memory settings
        :param parallelizer: existing McUtils parallelizer used for numerical workers
        :param opts: extra options forwarded to `construct`
        :return: the computed VPT results, or `(runner, results)` if `return_runner` is set
        :rtype: object | tuple
        """
        if degeneracy_states is not None:
            raise ValueError("expect `degeneracy_specs`, not `degeneracy_states`")

        compilation_options = dict(compilation_options or {})
        evaluation_options = dict(evaluation_options or {})
        for name, value in dict(ir_file=ir_file, compiled_file=compiled_file,
                                storage_backend=storage_backend).items():
            if value is not None: compilation_options[name] = value
        if evaluation_folder is not None:
            evaluation_options['evaluation_folder'] = evaluation_folder
        if compile is False and any(compilation_options.get(key) is not None
                                    for key in ('ir_file', 'compiled_file', 'storage_backend')):
            raise ValueError('expression artifact files require compile=True')

        runner, states = cls.construct(
            system, states, degeneracy_specs=degeneracy_specs,
            expressions_file=expressions_file,
            expressions_folder=expressions_folder,
                compile=compile,
            compilation_options=compilation_options,
            evaluation_options=evaluation_options, evaluation_mode=evaluation_mode, block_recurrence=block_recurrence,
            parallelizer=parallelizer,
            **opts
        )

        res = runner.run_VPT(states,
                             order=runner.order,
                             calculate_intensities=calculate_intensities,
                             operator_expansions=operator_expansions,
                             operator_terms=operator_terms,
                             operator_type=operator_type,
                             verbose=verbose, degeneracy_specs=degeneracy_specs,
                             handle_degeneracies=handle_degeneracies,
                             zero_cutoff=zero_cutoff,
                             clear_caches=clear_caches,
                             hamiltonian_correction_type=hamiltonian_correction_type,
                             hamiltonian_corrections=hamiltonian_corrections,
                             only_degenerate_terms=only_degenerate_terms,
                             state_specific_degeneracies=state_specific_degeneracies,
                             force_return_on_crash=force_return_on_crash,
                             operator_action_expansion=operator_action_expansion
                             )

        if return_runner:
            return runner, res
        else:
            return res
