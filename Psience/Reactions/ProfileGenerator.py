import abc
import copy
import functools
import inspect
import os
from collections.abc import Mapping

import numpy as np

from McUtils.Coordinerds import CoordinateSet
from McUtils.Zachary import CoordinateInterpolator
import McUtils.Numputils as nput
import McUtils.Devutils as dev
from McUtils.Data import UnitsData
from McUtils.Scaffolding import Checkpointer

from ..Molecools import Molecule
from ..Molecools.CoordinateSystems import MolecularEmbedding
from ..Molecools.Evaluator import EnergyEvaluator

__all__ = [
    "ProfileGenerator",
    "IRCProfileGenerator",
    "QRCProfileGenerator",
    "RelaxedScanProfileGenerator",
    "CompositeProfileGenerator"
]

class ProfileGenerator:
    def __init__(self,
                 reactant_complex:Molecule
                 ):
        self.reactants = reactant_complex

    @abc.abstractmethod
    def generate(self, **opts):
        #TODO: have systems automatically support saving their evaluated energies
        #      so we don't have to recalculate them
        ...

    def evaluate_profile_energies(self, profile:'list[Molecule]', **opts):
        raise NotImplementedError(f"{type(self).__name__} doesn't support profile energy evaluation")
    def evaluate_profile_distances(self, profile:'list[Molecule]', **opts):
        raise NotImplementedError(f"{type(self).__name__} doesn't support profile energy evaluation")

    @staticmethod
    def _cartesian_energy_evaluator(molecule, evaluator=None):
        """Resolve a physical Cartesian evaluator without changing a shared one."""
        evaluator = molecule.modify(internals=None).get_energy_evaluator(evaluator)
        if isinstance(evaluator, EnergyEvaluator):
            evaluator = copy.copy(evaluator)
            evaluator.use_internals = False
            evaluator.reembed_cartesians = False
        return evaluator

    @classmethod
    def from_profile(cls, reactants, products=None, *, base_images=None, **options):
        """Construct a stage in the frame and endpoint geometries of its input.

        ``generate(base_images=..., return_info=True)`` is the stage handoff.
        A single-image input retains the supplied product, allowing another
        saddle refinement. Specialized generators may override this factory.
        """
        if base_images is not None:
            if not base_images:
                raise ValueError("a stage input must contain at least one image")
            reactants = base_images[0]
            if len(base_images) > 1:
                products = base_images[-1]
        args = (reactants,) if products is None else (reactants, products)
        return cls(*args, **options)

    profile_registry = {}
    @classmethod
    def register(cls, name, profile=None):
        if profile is not None:
            cls.profile_registry[name] = profile
            return profile
        else:
            def register(profile):
                return cls.register(name, profile)
            return register
    @classmethod
    def get_profile_generators(cls):
        return cls.profile_registry | {
            'interpolate': InterpolatingProfileGenerator,
            'neb': NudgedElasticBand,
            'string': GrowingString,
            'growing-string': GrowingString,
            'irc': IRCProfileGenerator,
            'gs2': IRCProfileGenerator,
            'qrc': QRCProfileGenerator,
            'relaxed-scan': RelaxedScanProfileGenerator,
            'composite': CompositeProfileGenerator,
            'ase-neb': ASENEBGenerator,
            'ase-dimer': ASEDimerGenerator,
        } | CompositeProfileGenerator.get_pipelines()
    _profile_dispatch = dev.uninitialized
    @classmethod
    def profile_generator_dispatch(cls):
        cls._profile_dispatch = dev.handle_uninitialized(
            cls._profile_dispatch,
            dev.OptionsMethodDispatch,
            args=(cls.get_profile_generators,),
            # kwargs=dict(default_method='interpolate')
        )
        return cls._profile_dispatch

    @classmethod
    def resolve(cls, reactants, *args, profile_generator=dev.default, **kwargs) -> 'ProfileGenerator':
        new_cls, opts = cls.profile_generator_dispatch().resolve(profile_generator)
        if new_cls is None:
            raise ValueError(f"couldn't resolve profile generator {profile_generator}")
        return new_cls(
            reactants,
            *args,
            **dict(opts, **kwargs)
        )



# class PyGSMProfileGenerator(ProfileGenerator):
#
#     def __init__(self,
#                  reactant_complex:Molecule,
#                  constraints=None
#                  ):
#         super().__init__(reactant_complex)

# class OptimizingProfileGenerator(ProfileGenerator):
#
#     def generate(self, initial_search_dir, **opts):
#         ...

class IRCProfileGenerator(ProfileGenerator):
    """Apply mass-weighted gradient following to a molecular transition state.

    Use ``ProfileGenerator.resolve(ts, profile_generator='irc')`` directly, or
    ``reaction.get_profile_generator('irc', transition_state=ts)`` from endpoint
    complexes. A single ``ts_guesses`` entry is also accepted. The transition
    state is supplied explicitly when both endpoint complexes are present.

    Masses use AMU and coordinates use Bohr, so path steps are in
    ``sqrt(AMU) * Bohr``. ``mass_weighted=False`` instead follows the Cartesian
    steepest-descent path. Automatic mode orientation is arbitrary with respect
    to reactant/product labels. Supply a Cartesian ``initial_direction`` to
    orient the forward branch. Endpoint complexes are not pinned or optimized.
    GS2 is the default; ``method='gradient-following'`` selects Euler--Heun.
    Step-finder and runner settings can be supplied separately, matching the
    existing reaction optimizer interface.

    Convergence comes from the energy evaluator (``get_convergence_check``):
    the endpoint test is the evaluator's check (or ``convergence_check``),
    applied to the mass-weighted state converted to Cartesian atomic units,
    and the GS2 corrector uses ``check.residual_check`` of it, with its floor
    at the check's ``grad_max`` threshold (``correction_quantity='grad_rms'``
    to use the RMS threshold) and ``correction_relative_tolerance`` (1e-3)
    times the gradient norm at the start of each step. A legacy ``tol``
    instead gives the old mass-weighted max-gradient test, with
    ``correction_tolerance = min(1e-8, tol / 10)``.

    When the IRC starts from the saddle along its Hessian's imaginary mode, GS2
    is given that mass-weighted, projected Hessian as ``initial_hessian``. The
    corrector carries it along each branch, updating it from the gradients it
    evaluates, and uses it to start and precondition every corrector solve,
    which keeps the corrector's cost independent of the stiffness of the
    surface. ``step_finder_options=dict(initial_hessian=None)`` turns this off;
    ``hessian_update`` selects the update (``'bofill'``; ``None`` holds the
    Hessian fixed).
    """
    profile_type = 'irc'
    default_method = 'gs2'
    step_finder_methods = {
        'gs2': 'gs2', 'gonzalez-schlegel': 'gs2',
        'spherical-gradient-following': 'gs2',
        'gradient-following': 'gradient-following'
    }

    @classmethod
    def from_profile(cls, reactants, products=None, *, base_images=None, **options):
        if base_images is not None:
            if len(base_images) != 1:
                raise ValueError("an IRC/QRC stage requires one refined TS image")
            options.setdefault('transition_state', base_images[0])
        args = (reactants,) if products is None else (reactants, products)
        return cls(*args, **options)

    def __init__(self, reactant_complex, product_complex=None, *,
                 transition_state=None, ts_guesses=None, energy_evaluator=None,
                 mass_weighted=True, remove_translation_rotations=True,
                 direction='both', initial_direction=None, step_size=.05,
                 initial_step=.01, method=None, step_finder_options=None,
                 optimizer_settings=None, internals=None):
        super().__init__(reactant_complex)
        if internals is not None:
            raise ValueError("IRC profiles currently use Cartesian coordinates; omit internals")
        if ts_guesses is not None:
            if transition_state is not None or len(ts_guesses) != 1:
                raise ValueError("supply one transition_state or a single ts_guesses entry")
            transition_state = ts_guesses[0]
        if transition_state is None:
            if product_complex is not None:
                raise ValueError("an IRC profile from reaction endpoints requires transition_state")
            transition_state = reactant_complex
        self.transition_state = transition_state
        self._energy_evaluator = energy_evaluator
        self.mass_weighted = mass_weighted
        self.remove_translation_rotations = remove_translation_rotations
        self.direction = direction
        self.initial_direction = initial_direction
        self.step_size = step_size
        self.initial_step = initial_step
        self.method = self.default_method if method is None else method
        self.step_finder_options = {} if step_finder_options is None else dict(step_finder_options)
        self.optimizer_settings = {} if optimizer_settings is None else dict(optimizer_settings)

    @property
    def energy_evaluator(self):
        return self._cartesian_energy_evaluator(self.transition_state, self._energy_evaluator)

    def _derivative(self, energy_evaluator, order):
        def evaluate(coords, mask):
            points = coords.reshape(coords.shape[:-1] + (-1, 3))
            points = points * UnitsData.convert('BohrRadius', energy_evaluator.distance_units)
            # EnergyEvaluator.evaluate accepts its input distance units, and
            # returns Hartree/Bohr derivatives regardless of those input units.
            value = np.asarray(energy_evaluator.evaluate(points, order=[order])[0])
            return value.reshape(coords.shape[:-1] + (coords.shape[-1],) * order)
        return evaluate

    def _value_and_gradient(self, energy_evaluator):
        """Like `_derivative` for orders 0 and 1 together, from one evaluator call"""
        def evaluate(coords, mask):
            points = coords.reshape(coords.shape[:-1] + (-1, 3))
            points = points * UnitsData.convert('BohrRadius', energy_evaluator.distance_units)
            value, gradient = energy_evaluator.evaluate(points, order=[0, 1])[:2]
            return (np.asarray(value).reshape(coords.shape[:-1]),
                    np.asarray(gradient).reshape(coords.shape))
        return evaluate

    def _masses(self, molecule):
        if self.mass_weighted:
            # atomic_masses normalizes the Molecule's supported mass conventions
            # to electron masses; convert explicitly to the IRC's AMU convention.
            return np.asarray(molecule.atomic_masses) * UnitsData.convert('AtomicUnitOfMass', 'AtomicMassUnits')
        return np.ones(len(molecule.coords))

    def generate(self, transition_state=None, direction=None,
                 initial_direction=None, energy_evaluator=None,
                 method=None, step_finder_options=None, optimizer_settings=None,
                 return_info=False, base_images=None, **opt_opts):
        if base_images is not None:
            if len(base_images) != 1 or transition_state is not None:
                raise ValueError("supply one TS base image or transition_state")
            transition_state = base_images[0]
        ts = self.transition_state if transition_state is None else transition_state
        energy_evaluator = self._cartesian_energy_evaluator(ts,
            self._energy_evaluator if energy_evaluator is None else energy_evaluator
        )
        if direction is None:
            direction = self.direction
        if direction not in ('both', 'forward', 'reverse', 'backward'):
            raise ValueError("direction must be 'both', 'forward', or 'reverse'")
        if initial_direction is None:
            initial_direction = self.initial_direction
        if initial_direction is not None:
            initial_direction = np.asarray(initial_direction, dtype=float).reshape(-1)
        options = dict(initial_step=self.initial_step)
        options.update(self.optimizer_settings)
        if optimizer_settings is not None:
            options.update(optimizer_settings)
        options.update(opt_opts)
        method = options.pop('method', self.method if method is None else method)
        try:
            method = self.step_finder_methods[method]
        except (KeyError, TypeError):
            raise ValueError(f"unknown {self.profile_type.upper()} method {method!r}") from None
        start_from_saddle = options.pop('start_from_saddle', True)
        if not start_from_saddle and direction != 'forward':
            raise ValueError("a nonstationary start requires direction='forward'")
        if not start_from_saddle and initial_direction is not None:
            raise ValueError("initial_direction requires a transition-state start")
        if np.asarray(ts.coords).ndim != 2 or np.asarray(ts.coords).shape[-1] != 3:
            raise ValueError("IRC profiles require a single Cartesian transition-state geometry")
        coords = np.asarray(ts.coords, dtype=float).reshape(-1)
        if not np.all(np.isfinite(coords)):
            raise ValueError("the initial geometry must contain finite coordinates")
        masses = self._masses(ts)
        if not np.all(np.isfinite(masses)) or np.any(masses <= 0):
            raise ValueError("masses must be finite and positive")
        root_mass = np.sqrt(np.repeat(masses, 3))
        projector = options.pop('orthogonal_projection_generator', None)
        if projector is None and self.remove_translation_rotations:
            def projector(coords):
                return nput.translation_rotation_projector(
                    coords.reshape(coords.shape[:-1] + (-1, 3)),
                    masses=masses, mass_weighted=True
                )
        cartesian_potential = self._derivative(energy_evaluator, 0)
        cartesian_gradient = self._derivative(energy_evaluator, 1)

        def potential(q, mask):
            values = cartesian_potential(q / root_mass, mask)
            if not np.all(np.isfinite(values)):
                raise ValueError("nonfinite energy during IRC generation")
            return values

        def gradient(q, mask):
            points = q / root_mass
            values = cartesian_gradient(points, mask) / root_mass
            if projector is not None:
                values = (values[:, np.newaxis, :] @ projector(points)).reshape(values.shape)
            if not np.all(np.isfinite(values)):
                raise ValueError("nonfinite gradient during IRC generation")
            return values

        cartesian_value_and_gradient = self._value_and_gradient(energy_evaluator)

        def potential_and_gradient(q, mask):
            # one evaluator call where the step finders need both at the same points
            points = q / root_mass
            values, grads = cartesian_value_and_gradient(points, mask)
            grads = grads / root_mass
            if projector is not None:
                grads = (grads[:, np.newaxis, :] @ projector(points)).reshape(grads.shape)
            if not np.all(np.isfinite(values)):
                raise ValueError("nonfinite energy during IRC generation")
            if not np.all(np.isfinite(grads)):
                raise ValueError("nonfinite gradient during IRC generation")
            return values, grads

        initial_step = options.pop('initial_step')
        saddle_tolerance = options.pop('saddle_tolerance', 1e-4)
        eigenvalue_tolerance = options.pop('eigenvalue_tolerance', 1e-8)
        legacy_tol = options.pop('tol', None)
        convergence_check = options.pop('convergence_check', None)
        correction_quantity = options.pop('correction_quantity', 'grad_max')
        correction_relative_tolerance = options.pop('correction_relative_tolerance', 1e-3)
        use_max_for_error = options.get('use_max_for_error', True)

        def mass_weighted_to_atomic_units(state):
            # q = sqrt(m) x with x in Bohr: gradients scale by sqrt(m), steps by 1/sqrt(m)
            state = dict(state)
            for key in ('gradient', 'residual', 'initial_gradient'):
                if state.get(key) is not None:
                    state[key] = np.asarray(state[key]) * root_mass
            if state.get('step') is not None:
                state['step'] = np.asarray(state['step']) / root_mass
            return state

        if legacy_tol is not None:
            check = energy_evaluator.get_convergence_check(convergence_check, tol=legacy_tol,
                                                           use_max_for_error=use_max_for_error)
            stationary_tolerance = (legacy_tol if use_max_for_error else legacy_tol / np.sqrt(len(coords)))
            correction_defaults = dict(correction_tolerance=min(1e-8, legacy_tol / 10))

            def seed_is_stationary(seed_gradient):
                seed_error = (np.max(np.abs(seed_gradient)) if use_max_for_error
                              else np.linalg.norm(seed_gradient))
                return seed_error < legacy_tol
        else:
            check = energy_evaluator.get_convergence_check(convergence_check,
                                                           state_transform=mass_weighted_to_atomic_units)
            gradient_threshold = check.gradient_threshold('grad_max')
            if gradient_threshold is None:
                gradient_threshold = check.gradient_threshold('grad_rms')
            # GS2/Euler--Heun stop following at a stationary point; bound the
            # mass-weighted components so the Cartesian threshold holds
            stationary_tolerance = (1e-8 if gradient_threshold is None
                                    else gradient_threshold / np.max(root_mass))
            correction_defaults = {}
            if self.profile_type == 'irc' and method == 'gs2':
                correction_defaults = dict(correction_check=check.residual_check(
                    rel=correction_relative_tolerance, quantity=correction_quantity
                ))

            def seed_is_stationary(seed_gradient):
                if gradient_threshold is None:
                    return False
                cartesian = mass_weighted_to_atomic_units(dict(gradient=seed_gradient))['gradient']
                return np.max(np.abs(cartesian)) < gradient_threshold
        options['convergence_check'] = check
        options.setdefault('max_iterations', 500)
        options.setdefault('prevent_oscillations', False)
        if not isinstance(options['max_iterations'], (int, np.integer)) or options['max_iterations'] < 1:
            raise ValueError("max_iterations must be a positive integer")
        for name, value in [('initial_step', initial_step),
                            ('saddle_tolerance', saddle_tolerance),
                            ('eigenvalue_tolerance', eigenvalue_tolerance)]:
            if not np.isfinite(value) or value <= 0:
                raise ValueError(f"{name} must be finite and positive")
        finder_options = dict(self.step_finder_options)
        if step_finder_options is not None:
            finder_options.update(step_finder_options)
        if self.profile_type == 'irc':
            finder_options.setdefault('step_size', self.step_size)
            keys = ['step_size', 'min_step', 'max_backtracks']
            if method == 'gs2':
                keys += ['correction_tolerance', 'correction_check', 'max_correction_iterations',
                         'correction_method', 'correction_options', 'accept_noise_limited',
                         'noise_backtracks', 'noise_improvement', 'noise_margin', 'stall_window',
                         'initial_hessian', 'hessian_update']
            else:
                keys += ['integration_tolerance']
            finder_options.update({key: options.pop(key) for key in keys if key in options})
            if method == 'gs2' and not ('correction_tolerance' in finder_options or 'correction_check' in finder_options):
                finder_options.update(correction_defaults)
            finder_options['gradient_tolerance'] = stationary_tolerance
            if legacy_tol is None and 'gradient_check' not in finder_options:
                # stop stepping only where all of the endpoint check's gradient criteria pass,
                # so a branch can't idle at a point the check rejects
                try:
                    finder_options['gradient_check'] = check.gradient_check()
                except ValueError:
                    pass
        elif 'step_size' in options:
            raise ValueError("QRC uses ordinary minimizer settings; step_size applies to IRC methods")
        else:
            # Use an ordinary local-optimization displacement limit. An
            # uncapped secant step can jump to another basin across the TS.
            options.setdefault('max_displacement_norm', .2)
        q0 = coords[np.newaxis] * root_mass
        start_energy = potential(q0, None)
        mode = None
        hessian = None
        if start_from_saddle:
            if np.max(np.abs(gradient(q0, None))) > saddle_tolerance:
                raise ValueError("IRC saddle start is not stationary within saddle_tolerance")
            if initial_direction is None:
                hessian = self._derivative(energy_evaluator, 2)(coords[np.newaxis], None)[0]
                hessian = hessian / root_mass[:, np.newaxis] / root_mass[np.newaxis, :]
                if projector is not None:
                    p = np.asarray(projector(coords[np.newaxis])).reshape(-1, len(coords), len(coords))[0]
                    hessian = p @ hessian @ p
                if not np.all(np.isfinite(hessian)):
                    raise ValueError("nonfinite initial Hessian")
                eigenvalues, eigenvectors = np.linalg.eigh((hessian + hessian.T) / 2)
                if np.count_nonzero(eigenvalues < -eigenvalue_tolerance) != 1:
                    raise ValueError("IRC requires exactly one negative Hessian eigenvalue")
                mode = eigenvectors[:, 0]
                if mode[np.argmax(np.abs(mode))] < 0:
                    mode = -mode
            else:
                if initial_direction.shape != coords.shape:
                    raise ValueError("initial_direction must match the Cartesian geometry")
                mode = initial_direction * root_mass
                if projector is not None:
                    mode = (mode[np.newaxis, np.newaxis] @ projector(coords[np.newaxis])).reshape(-1)
            norm = np.linalg.norm(mode)
            if not np.all(np.isfinite(mode)) or norm <= np.finfo(float).eps:
                raise ValueError("initial_direction must have a nonzero allowed component")
            mode = mode / norm
        if self.profile_type == 'irc' and method == 'gs2' and hessian is not None:
            # precondition the corrector with the saddle Hessian (mass-weighted, projected)
            finder_options.setdefault('initial_hessian', (hessian + hessian.T) / 2)
        branches = {}
        statuses = {}
        signs = [('reverse', -1), ('forward', 1)] if direction == 'both' else [
            ('forward', 1) if direction == 'forward' else ('reverse', -1)
        ]
        for label, sign in signs:
            start = q0 if mode is None else q0 + sign * initial_step * mode
            if mode is not None and np.any(potential(start, None) >= start_energy):
                raise ValueError("initial IRC displacement must lower the energy; reduce initial_step or refine the saddle/direction")
            if mode is not None:
                if seed_is_stationary(gradient(start, None)):
                    raise ValueError("the displaced seed is still within the stopping tolerance; increase initial_step or tighten tol")
            spec = dict(finder_options, method=method, func=potential, jacobian=gradient,
                        func_and_jacobian=potential_and_gradient)
            (endpoint, optimizer_converged, (_, iterations), report), trajectory = nput.iterative_step_minimize(
                start, spec, return_trajectory=True, return_convergence_report=True, **options
            )
            points = [q0[0]]
            if mode is not None:
                points.append(start[0])
            points.extend(positions[0] for mask, positions in trajectory)
            if not np.array_equal(points[-1], endpoint[0]):
                points.append(endpoint[0])
            branches[label] = np.asarray(points) / root_mass
            # The general optimizer's cap can occur after its last update;
            # describe the actual endpoint in the molecular profile metadata.
            endpoint_gradient = gradient(endpoint, None)
            error = (np.max(np.abs(endpoint_gradient)) if use_max_for_error
                     else np.linalg.norm(endpoint_gradient))
            if legacy_tol is not None:
                branch_converged = bool(error < legacy_tol)
            else:
                branch_converged = bool(optimizer_converged and report.converged[0])
            statuses[label] = dict(converged=branch_converged,
                                   optimizer_converged=optimizer_converged,
                                   error=float(error), iterations=int(iterations[0]),
                                   convergence_report=report)
        if direction == 'both':
            path = np.concatenate([branches['reverse'][::-1], branches['forward'][1:]])
            ts_index = len(branches['reverse']) - 1
        else:
            path = next(iter(branches.values()))
            ts_index = 0
        images = [ts.modify(coords=point.reshape(-1, 3)) for point in path]
        converged = all(status['converged'] for status in statuses.values())
        if return_info:
            distances = self.evaluate_profile_distances(images, normalize=False)
            if direction in ('reverse', 'backward'):
                distances = -distances
            return images, dict(
                converged=converged, branches=statuses,
                profile_type=self.profile_type, method=method,
                transition_state_index=ts_index,
                distances=distances - distances[ts_index]
            )
        if not converged:
            import warnings
            warnings.warn(f"{self.profile_type.upper()} profile reached its iteration limit before all endpoints converged; use return_info=True for branch status", RuntimeWarning, stacklevel=2)
        return images

    def evaluate_profile_energies(self, profile, energy_evaluator=None):
        if len(profile) == 0:
            return np.array([])
        energy_evaluator = self._cartesian_energy_evaluator(self.transition_state,
            self._energy_evaluator if energy_evaluator is None else energy_evaluator
        )
        coords = np.array([np.asarray(image.coords).reshape(-1) for image in profile])
        return self._derivative(energy_evaluator, 0)(coords, None)

    def evaluate_profile_distances(self, profile, normalize=True):
        if len(profile) == 0:
            return np.array([])
        coords = np.array([np.asarray(image.coords).reshape(-1) for image in profile])
        masses = np.repeat(self._masses(profile[0]), 3)
        lengths = np.linalg.norm(np.diff(coords, axis=0) * np.sqrt(masses), axis=-1)
        distances = np.concatenate([[0.], np.cumsum(lengths)])
        if normalize and distances[-1] > 0:
            distances /= distances[-1]
        return distances


class QRCProfileGenerator(IRCProfileGenerator):
    """Displace a saddle in both directions and relax with an existing minimizer.

    Reuses IRC initialization, evaluators, and molecule/branch assembly.
    Quasi-Newton is the default. Returned intermediate images are optimization
    iterates; their distances do not constitute an integrated IRC coordinate.
    ``step_finder_options`` configures the ordinary minimizer and
    ``optimizer_settings`` configures ``iterative_step_minimize``.
    """
    profile_type = 'qrc'
    default_method = 'quasi-newton'
    step_finder_methods = {
        'quasi-newton': 'quasi-newton',
        'conjugate-gradient': 'conjugate-gradient',
        'gradient-descent': 'gradient-descent'
    }


class RelaxedScanProfileGenerator(ProfileGenerator):
    """Adapt Molecule.relaxed_scan to the profile-generator protocol.

    Scan values and coordinates retain that method's units and semantics.
    A scan is run from the first input image, without re-embedding by default.
    ``optimizer_settings`` is passed to the existing constrained relaxations.
    ``retry_options`` is an ordered sequence of optimizer overrides for
    unconverged scan points. Exhausted retries remain unconverged in the
    returned point diagnostics.
    """
    def __init__(self, reactant_complex, product_complex=None, *, scan_values=None,
                 scan_coordinates=None, energy_evaluator=None, internals=None,
                 optimizer_settings=None, **scan_options):
        super().__init__(reactant_complex)
        self.products = product_complex
        self.scan_values = scan_values
        self.scan_coordinates = scan_coordinates
        self._energy_evaluator = energy_evaluator
        self.internals = internals
        self.optimizer_settings = dict(optimizer_settings or {})
        self.scan_options = dict(scan_options)

    def generate(self, scan_values=None, scan_coordinates=None, energy_evaluator=None,
                 base_images=None, optimizer_settings=None, return_info=False,
                 **scan_options):
        molecule = self.reactants if base_images is None else base_images[0]
        if self.internals is not None:
            molecule = molecule.modify(internals=self.internals)
        values = self.scan_values if scan_values is None else scan_values
        coordinates = self.scan_coordinates if scan_coordinates is None else scan_coordinates
        if values is None or coordinates is None:
            raise ValueError("a relaxed scan requires scan_values and scan_coordinates")
        settings = dict(self.scan_options, **self.optimizer_settings)
        settings.update(optimizer_settings or {})
        settings.update(scan_options)
        settings.setdefault('reembed', False)
        evaluator = self._energy_evaluator if energy_evaluator is None else energy_evaluator
        converged, coords, metadata = molecule.relaxed_scan(
            values, coordinates, evaluator=evaluator, **settings
        )
        images = [molecule.modify(coords=point) for point in coords]
        if (not images or len(converged) != len(images)
                or any(np.asarray(image.coords).shape != np.asarray(molecule.coords).shape
                       or not np.all(np.isfinite(np.asarray(image.coords))) for image in images)):
            raise ValueError("relaxed scan returned an invalid geometry/convergence sequence")
        info = dict(converged=bool(np.all(converged)), point_converged=tuple(converged),
                    metadata=metadata, profile_type='relaxed-scan')
        if not return_info and not info['converged']:
            import warnings
            warnings.warn("relaxed scan contains unconverged points", RuntimeWarning, stacklevel=2)
        return (images, info) if return_info else images

    def evaluate_profile_energies(self, profile, energy_evaluator=None):
        evaluator = self._energy_evaluator if energy_evaluator is None else energy_evaluator
        return np.asarray([image.calculate_energy(evaluator=evaluator) for image in profile])

    def evaluate_profile_distances(self, profile, normalize=True):
        if not profile:
            return np.array([])
        points = np.asarray([image.coords for image in profile]).reshape(len(profile), -1)
        distances = np.concatenate([[0.], np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=-1))])
        if normalize and distances[-1] > 0:
            distances /= distances[-1]
        return distances


class CompositeProfileGenerator(ProfileGenerator):
    """Run a registered linear pipeline, retaining each stage's diagnostics.

    Stage definitions contain ``name``, ``profile_generator``, constructor
    ``options``, and ``generate_options``. ``inherit`` selects named option sets
    or earlier stage configurations. Nested dictionaries merge recursively;
    lists and scalar values are replaced. ``inherit_defaults=False`` opts out
    of shared defaults. Per-stage runtime overrides take highest precedence.

    Generators consume ``base_images`` and may return ``(images, info)`` when
    ``return_info=True``. An info mapping or result object supplies ``converged``.
    Legacy generators returning only images need ``require_convergence=False``;
    their status remains unknown. Required failures stop the pipeline. By
    default a RuntimeError carries ``result=(partial_images, pipeline_info)``;
    ``strict=False`` returns that partial result instead.

    With ``checkpoint='profile.nptar'``, each returned stage is saved before
    checking whether convergence is required. Use ``resume_from='irc'`` to
    reuse the verified preceding stages and rerun IRC and subsequent stages.
    The caller supplies any new settings and decides whether to accept a saved
    partial result; resuming does not change the stages' convergence flags.
    """
    pipeline_registry = {}
    _stage_fields = {'name', 'profile_generator', 'options', 'generate_options',
                     'inherit', 'inherit_defaults', 'require_convergence'}
    _option_fields = {'options', 'generate_options', 'require_convergence', 'inherit'}

    @classmethod
    def _copy_options(cls, value):
        # Copy configuration containers, preserving evaluators, Molecules,
        # arrays, and callables as leaves rather than deep-copying backend state.
        if isinstance(value, Mapping):
            return {key: cls._copy_options(item) for key, item in value.items()}
        if isinstance(value, list):
            return [cls._copy_options(item) for item in value]
        if isinstance(value, tuple):
            return tuple(cls._copy_options(item) for item in value)
        return value

    @classmethod
    def _merge_options(cls, *layers):
        def collision(left, right, key):
            a, b = left[key], right[key]
            if key in {'energy_evaluator', 'profile_generator'}:
                # Backend specifications are complete selections, not ordinary
                # optimizer dictionaries: never leak cheap-backend options
                # into a different higher-quality evaluator.
                return b
            if isinstance(a, Mapping) and isinstance(b, Mapping):
                return dev.merge_dicts(a, b, collision_handler=collision)
            return b
        merged = {}
        for layer in layers:
            if layer is not None:
                if not isinstance(layer, Mapping):
                    raise TypeError("option layers must be mappings")
                merged = dev.merge_dicts(merged, layer, collision_handler=collision)
        return cls._copy_options(merged)

    @classmethod
    def register_pipeline(cls, name, stages=None, *, extends=None, defaults=None,
                          option_sets=None, stage_options=None):
        if not isinstance(name, str) or not name:
            raise ValueError("a pipeline requires a nonempty name")
        name = name.lower()
        if name not in cls.pipeline_registry and name in ProfileGenerator.get_profile_generators():
            raise ValueError(f"profile generator {name!r} is already registered")
        definition = {key: value for key, value in dict(
            stages=stages, extends=extends, defaults=defaults,
            option_sets=option_sets, stage_options=stage_options
        ).items() if value is not None}
        previous = cls.pipeline_registry.get(name)
        cls.pipeline_registry[name] = cls._copy_options(definition)
        try:
            cls._check_pipeline(name, ())
        except Exception:
            if previous is None:
                del cls.pipeline_registry[name]
            else:
                cls.pipeline_registry[name] = previous
            raise
        return cls._copy_options(definition)

    @classmethod
    def get_pipelines(cls):
        return {name: functools.partial(cls, pipeline=name) for name in cls.pipeline_registry}

    @classmethod
    def _definition(cls, name, trail=()):
        name = name.lower()
        if name in trail:
            raise ValueError(f"cyclic pipeline inheritance: {trail + (name,)}")
        if name not in cls.pipeline_registry:
            raise ValueError(f"unknown pipeline {name!r}")
        definition = cls.pipeline_registry[name]
        parent = definition.get('extends')
        return cls._merge_options(
            {} if parent is None else cls._definition(parent, trail + (name,)), definition
        )

    @classmethod
    def _check_pipeline(cls, name, trail):
        if name in trail:
            raise ValueError(f"cyclic nested pipeline: {trail + (name,)}")
        for stage in cls._compile_stages(cls._definition(name)):
            method, _ = ProfileGenerator.profile_generator_dispatch().prep_method_spec(stage['profile_generator'])
            if isinstance(method, str) and method.lower() in cls.pipeline_registry:
                cls._check_pipeline(method.lower(), trail + (name,))

    @classmethod
    def _compile_stages(cls, configuration):
        stages = configuration.get('stages')
        if not stages or isinstance(stages, (str, Mapping)):
            raise ValueError("a composite requires an ordered, nonempty stage sequence")
        normalized = []
        for stage in stages:
            if isinstance(stage, str):
                stage = dict(name=stage, profile_generator=stage)
            if not isinstance(stage, Mapping) or not isinstance(stage.get('name'), str) or not stage['name']:
                raise ValueError("each stage requires a nonempty name")
            if set(stage) - cls._stage_fields:
                raise ValueError(f"unknown stage fields: {set(stage) - cls._stage_fields}")
            normalized.append(dict(stage))
        names = [stage['name'] for stage in normalized]
        if len(set(names)) != len(names):
            raise ValueError("stage names must be unique")
        sets = configuration.get('option_sets', {})
        overrides = configuration.get('stage_options', {})
        defaults = configuration.get('defaults', {})
        if set(defaults) - (cls._option_fields - {'inherit'}):
            raise ValueError("defaults contain unknown option-layer fields")
        if set(sets) & set(names):
            raise ValueError("option-set names must differ from stage names")
        if set(overrides) - set(names):
            raise ValueError(f"overrides name unknown stages: {set(overrides) - set(names)}")
        resolved_sets, resolved_stages = {}, {}

        def references(value):
            if value is None:
                return ()
            return (value,) if isinstance(value, str) else tuple(value)

        def resolve_set(name, trail=()):
            if name in trail:
                raise ValueError(f"cyclic option inheritance: {trail + (name,)}")
            if name not in sets:
                raise ValueError(f"unknown option set {name!r}")
            if name not in resolved_sets:
                layer = sets[name]
                if set(layer) - cls._option_fields:
                    raise ValueError(f"unknown option-set fields in {name!r}")
                resolved_sets[name] = cls._merge_options(
                    *(resolve_set(parent, trail + (name,)) for parent in references(layer.get('inherit'))),
                    {key: value for key, value in layer.items() if key != 'inherit'}
                )
            return resolved_sets[name]

        output = []
        for stage in normalized:
            override = overrides.get(stage['name'], {})
            if 'name' in override and override['name'] != stage['name']:
                raise ValueError("stage overrides cannot rename stages")
            stage = cls._merge_options(stage, override)
            if set(stage) - cls._stage_fields:
                raise ValueError(f"unknown stage fields in {stage['name']!r}")
            if not isinstance(stage.get('inherit_defaults', True), (bool, np.bool_)):
                raise ValueError("inherit_defaults must be boolean")
            inherited = []
            for reference in references(stage.get('inherit')):
                if reference in sets:
                    inherited.append(resolve_set(reference))
                elif reference in resolved_stages:
                    inherited.append(resolved_stages[reference])
                else:
                    raise ValueError(f"unknown or forward stage option inheritance {reference!r}")
            payload = cls._merge_options(
                defaults if stage.get('inherit_defaults', True) else {}, *inherited,
                {key: stage[key] for key in ('options', 'generate_options', 'require_convergence') if key in stage}
            )
            payload.setdefault('options', {})
            payload.setdefault('generate_options', {})
            payload.setdefault('require_convergence', True)
            if not isinstance(payload['options'], Mapping) or not isinstance(payload['generate_options'], Mapping):
                raise TypeError("stage options and generate_options must be mappings")
            if not isinstance(payload['require_convergence'], (bool, np.bool_)):
                raise ValueError("require_convergence must be boolean")
            if {'return_info', 'return_result', 'return_preopt'} & set(payload['generate_options']):
                raise ValueError("composites control their stages' diagnostic return options")
            resolved_stages[stage['name']] = payload
            output.append(dict(payload, name=stage['name'],
                               profile_generator=stage.get('profile_generator', stage['name'])))
        return output

    def __init__(self, reactant_complex, product_complex=None, *, pipeline=None,
                 stages=None, defaults=None, option_sets=None, stage_options=None,
                 energy_evaluator=None, internals=None):
        super().__init__(reactant_complex)
        if internals is not None:
            raise ValueError("configure internals on individual pipeline stages")
        self.products = product_complex
        self.pipeline = None if pipeline is None else pipeline.lower()
        configuration = {} if pipeline is None else self._definition(self.pipeline)
        if stages is not None:
            configuration['stages'] = self._copy_options(stages)
        self.configuration = self._merge_options(configuration, dict(
            defaults=defaults or {}, option_sets=option_sets or {}, stage_options=stage_options or {}
        ))
        if energy_evaluator is not None:
            self.configuration = self._merge_options(self.configuration,
                dict(defaults=dict(options=dict(energy_evaluator=energy_evaluator))))
        self._compile_stages(self.configuration)
        self.last_result = None

    def _images(self, images):
        images = list(images)
        if not images:
            raise ValueError("a stage returned an empty profile")
        expected_shape = np.asarray(self.reactants.coords).shape
        expected_atoms = tuple(self.reactants.atoms)
        for image in images:
            if (not hasattr(image, 'coords') or tuple(image.atoms) != expected_atoms
                    or np.asarray(image.coords).shape != expected_shape
                    or not np.all(np.isfinite(np.asarray(image.coords)))):
                raise ValueError("stage images must preserve finite coordinates and atom ordering")
        return images

    @staticmethod
    def _convergence(info):
        value = info.get('converged') if isinstance(info, Mapping) else getattr(info, 'converged', None)
        if value is None:
            return None
        if np.asarray(value).dtype.kind != 'b':
            raise ValueError("stage convergence must be boolean")
        return bool(np.all(value))

    @staticmethod
    def _checkpoint_fingerprint(value):
        def molecule_state(molecule, freeze):
            state = molecule.to_state()
            if state['bonds'] is not None:
                state['bonds'] = tuple(tuple(bond) for bond in state['bonds'])
            return freeze((type(molecule).__module__, type(molecule).__qualname__, state))
        return dev.fingerprint(value, pre_handlers=(
            (lambda item: isinstance(item, Molecule), molecule_state),
            (inspect.isclass, lambda cls, freeze: freeze((cls.__module__, cls.__qualname__)))
        ))

    def generate(self, base_images=None, *, defaults=None, option_sets=None,
                 stage_options=None, return_info=False, strict=True, checkpoint=None,
                 resume_from=None, checkpoint_context=None, _pipeline_stack=()):
        """Generate a profile and optionally save or resume at stage boundaries.

        Supply a McUtils checkpointer or a path such as ``profile.nptar`` for
        one mapped reaction and stage plan. A fresh run starts at the first
        stage. ``resume_from`` names the first stage to rerun; each preceding
        checkpoint must contain compatible inputs and effective options.
        Use ``checkpoint_context`` to include external dependencies such as a
        model weights digest in the compatibility check. The checkpoint stores
        serializable images and diagnostics, with no live optimizer state.
        """
        if self.pipeline is not None and self.pipeline in _pipeline_stack:
            raise ValueError("cyclic nested composite pipeline")
        stack = _pipeline_stack + (() if self.pipeline is None else (self.pipeline,))
        configuration = self._merge_options(self.configuration, dict(
            defaults=defaults or {}, option_sets=option_sets or {}, stage_options=stage_options or {}
        ))
        stages = self._compile_stages(configuration)
        stage_names = [stage['name'] for stage in stages]
        if resume_from is not None and (checkpoint is None or resume_from not in stage_names):
            raise ValueError("resume_from requires a checkpoint and a valid stage name")
        resume_index = 0 if resume_from is None else stage_names.index(resume_from)
        resolved = []
        for stage in stages:
            factory, options = self.profile_generator_dispatch().resolve(stage['profile_generator'])
            if factory is None:
                raise ValueError(f"unknown profile generator in stage {stage['name']!r}")
            resolved.append((stage, factory, self._merge_options(options, stage['options'])))
        settings_fingerprints = {}
        if checkpoint is not None:
            if isinstance(checkpoint, os.PathLike):
                checkpoint = os.fspath(checkpoint)
            checkpoint = Checkpointer.build_canonical(checkpoint)
            if not isinstance(checkpoint, Checkpointer):
                raise TypeError("checkpoint must be a McUtils checkpointer or checkpoint path")
            implementation = dev.implementation_signature('McUtils', 'Psience')
            for stage, factory, options in resolved:
                generator_type = factory.func if isinstance(factory, functools.partial) else factory
                if isinstance(generator_type, type) and issubclass(generator_type, CompositeProfileGenerator):
                    raise ValueError("checkpointing requires a flat stage plan")
                # A change to convergence policy is checked at handoff time,
                # so it does not invalidate the saved numerical result.
                generator_code = getattr(generator_type, 'generate', generator_type)
                settings_fingerprints[stage['name']] = self._checkpoint_fingerprint((
                    1, implementation, checkpoint_context, stage['profile_generator'],
                    generator_type, generator_code, options, stage['generate_options']
                ))
        images = None if base_images is None else self._images(base_images)
        reactants, products = self.reactants, self.products
        history, failed = [], None

        def finish():
            statuses = [stage['converged'] for stage in history]
            converged = (False if failed is not None or False in statuses else
                         None if None in statuses else True)
            info = dict(pipeline=self.pipeline, stages=tuple(history), failed_stage=failed,
                        completed=failed is None, converged=converged)
            result = (images if images is not None else [], info)
            self.last_result = result
            return result

        for index, (stage, factory, options) in enumerate(resolved):
            if images is not None and len(images) > 1:
                reactants, products = images[0], images[-1]
            call_options = self._copy_options(stage['generate_options'])
            if images is not None:
                call_options.setdefault('base_images', images)
            record = dict(name=stage['name'], profile_generator=stage['profile_generator'],
                          options=self._copy_options(options),
                          generate_options=self._copy_options(stage['generate_options']),
                          generator=None, images=(), result=None, converged=None)
            try:
                replay = index < resume_index
                if checkpoint is not None:
                    key = 'profile-stage:' + stage['name']
                    input_fingerprint = self._checkpoint_fingerprint((reactants, products, images))
                    settings_fingerprint = settings_fingerprints[stage['name']]
                    if replay:
                        saved = checkpoint.get(key)
                        if saved is None:
                            raise ValueError("missing stage checkpoint")
                        if (saved['input_fingerprint'] != input_fingerprint
                                or saved['settings_fingerprint'] != settings_fingerprint):
                            raise ValueError("checkpoint inputs or settings changed; resume from this stage or earlier")
                if isinstance(factory, type) and issubclass(factory, ProfileGenerator):
                    generator = factory.from_profile(reactants, products, base_images=images, **options)
                else:
                    args = (reactants,) if products is None else (reactants, products)
                    generator = factory(*args, **options)
                record['generator'] = generator
                if 'return_info' in inspect.signature(generator.generate).parameters:
                    call_options['return_info'] = True
                if isinstance(generator, CompositeProfileGenerator):
                    call_options['_pipeline_stack'] = stack
                if replay:
                    next_images, info = saved['images'], saved['result']
                else:
                    raw = generator.generate(**call_options)
                    if isinstance(raw, tuple) and len(raw) == 2 and (
                            isinstance(raw[1], Mapping) or hasattr(raw[1], 'converged')):
                        next_images, info = raw
                    elif hasattr(raw, 'images'):
                        next_images, info = raw.images, raw
                    else:
                        next_images, info = raw, None
                record['result'] = info
                next_images = self._images(next_images)
                converged = self._convergence(info)
                if checkpoint is not None:
                    if replay:
                        if converged != saved['converged']:
                            raise ValueError("checkpoint convergence status disagrees with its stage diagnostics")
                    else:
                        checkpoint[key] = dict(input_fingerprint=input_fingerprint,
                            settings_fingerprint=settings_fingerprint, images=next_images,
                            result=info, converged=converged)
                        if checkpoint.is_open and hasattr(checkpoint, 'flush'):
                            checkpoint.flush()
                    record['checkpoint_reused'] = replay
                images = next_images
                record.update(images=tuple(images), converged=converged)
            except Exception as error:
                record.update(error=error, result=getattr(error, 'result', record['result']), converged=False)
                history.append(record)
                failed = stage['name']
                result = finish()
                if strict:
                    failure = RuntimeError(f"pipeline stage {failed!r} failed: {error}")
                    failure.result = result
                    raise failure from error
                break
            history.append(record)
            if stage['require_convergence'] and record['converged'] is not True:
                failed = stage['name']
                result = finish()
                if strict:
                    failure = RuntimeError(f"pipeline stage {failed!r} did not report convergence")
                    failure.result = result
                    raise failure
                break
        else:
            result = finish()
        if return_info:
            return result
        if failed is not None:
            import warnings
            warnings.warn(f"pipeline stopped at stage {failed!r}; use return_info=True for diagnostics", RuntimeWarning, stacklevel=2)
        return result[0]

    def evaluate_profile_energies(self, profile, **options):
        return self._last_generator().evaluate_profile_energies(profile, **options)

    def evaluate_profile_distances(self, profile, **options):
        return self._last_generator().evaluate_profile_distances(profile, **options)

    def _last_generator(self):
        if self.last_result is None:
            raise ValueError("generate a pipeline before evaluating its output")
        for stage in reversed(self.last_result[1]['stages']):
            if stage['images'] and stage['generator'] is not None:
                return stage['generator']
        raise ValueError("no pipeline stage produced a profile")


class InterpolatingProfileGenerator(ProfileGenerator):
    def __init__(self,
                 reactant_complex: Molecule,
                 product_complex: Molecule,
                 coordinate_interpolator=None,
                 ts_guesses:list[Molecule]=None,
                 internals=None,
                 num_images=10,
                 initial_image_positions=None,
                 max_displacement_step=None
                 ):
        super().__init__(reactant_complex)
        self.products = product_complex
        self.intermediates = ts_guesses
        if (
                internals is not None
                and not hasattr(internals, 'converter_options')
                and not callable(internals)
        ):
            spec = self.products.prep_internal_spec(internals)
            base_internals = self.products.modify(internals=spec).internal_coordinates
            internals = self.wrap_conversion(spec, base_internals)
        self.interpolator = self.get_interpolator(coordinate_interpolator,
                                                  coordinate_system=internals,
                                                  max_displacement_step=max_displacement_step
                                                  )
        self.num_images = num_images
        self.initial_image_positions = initial_image_positions
        self._interpolation_options = dict(coordinate_system=internals,
                                           max_displacement_step=max_displacement_step)

    def prep_cart_coordinate_system(self, cart_sys, base_internals):
        for k in [
            'origins',
            'axes',
            'masses'
        ]:
            if k in base_internals.converter_options:
                cart_sys.converter_options[k] = base_internals.converter_options[k]
        return cart_sys
    def prep_int_coordinate_system(self, ints, new_coords, base_internals):
        for k in [
            'reference_internals',
            'redundant_transformation',
            'reference_coordinates',
            'origins',
            'axes',
            'masses'
        ]:
            if k in ints.converter_options and k not in ints.system.converter_options:
                ints.system.converter_options[k] = ints.converter_options[k]
        return ints
    def wrap_conversion(self, spec, base_internals):
        def convert(coords):
            self.prep_cart_coordinate_system(coords.system, base_internals)
            ints, _ = MolecularEmbedding.convert_to_internals(
                coords, self.products.atomic_masses, spec
            )
            self.prep_int_coordinate_system(ints, coords, base_internals)
            return ints
        convert.system = base_internals.system
        return convert

    def get_interpolator(self,
                         coordinate_interpolator,
                         coordinate_system=None,
                         max_displacement_step=None,
                         trajectory=None,
                         reembed=True
                         ):
        if coordinate_interpolator is None:
            if max_displacement_step is None:
                if hasattr(coordinate_system, 'system'):
                    sys = coordinate_system.system
                else:
                    sys = coordinate_system
                if sys is None:
                    max_displacement_step = 1.0
                elif hasattr(sys, 'name'):
                    system_name = sys.name or ''
                    if 'ZMatrix' in system_name:
                        max_displacement_step = .5
                    elif 'Cartesian' in system_name:
                        max_displacement_step = 1.0
                    else:
                        max_displacement_step = .5
                else:
                    max_displacement_step = 1.0
            if trajectory is None:
                trajectory = (
                    [self.reactants.coords]
                    + [t.coords for t in (self.intermediates if self.intermediates is not None else [])]
                    + [self.products.coords]
                )
            return CoordinateInterpolator(
                CoordinateSet(
                    trajectory,
                    self.products.coords.system
                ),
                coordinate_system=coordinate_system,
                reembed=reembed,
                embedding_options={'masses':self.reactants.atomic_masses},
                max_displacement_step=max_displacement_step
            )
        else:
            return coordinate_interpolator

    def generate(self, num_images=None, initial_image_positions=None,
                 base_images=None, return_info=False):
        if initial_image_positions is None:
            initial_image_positions = self.initial_image_positions
        if initial_image_positions is None:
            if num_images is None:
                num_images = self.num_images
            initial_image_positions = np.linspace(0, 1, num_images)
        interpolator = self.interpolator
        if base_images is not None:
            interpolator = self.get_interpolator(
                None, trajectory=[image.coords for image in base_images],
                reembed=False,
                **self._interpolation_options
            )
        crds = interpolator(initial_image_positions)
        images = [
            (self.reactants if p < .8 else self.products).modify(coords=c)
            for p,c in zip(initial_image_positions, crds)
        ]
        return (images, dict(converged=True, profile_type='interpolate')) if return_info else images

class NudgedElasticBand(InterpolatingProfileGenerator):
    def __init__(self,
                 reactant_complex: Molecule,
                 product_complex: Molecule,
                 *,
                 energy_evaluator: EnergyEvaluator,
                 coordinate_interpolator=None,
                 num_images=10,
                 initial_image_positions=None,
                 spring_constant=.01,
                 internals=None,
                 max_displacement_step=None,
                 interpolation_gradient_scaling=None,
                 climb=False
                 ):
        self.interpolation_gradient_scaling = interpolation_gradient_scaling
        self._energy_evaluator = energy_evaluator
        super().__init__(
            reactant_complex,
            product_complex,
            coordinate_interpolator=coordinate_interpolator,
            num_images=num_images,
            initial_image_positions=initial_image_positions,
            internals=internals,
            max_displacement_step=max_displacement_step
        )
        self.spring_constant = spring_constant
        self.internals = internals
        self.climb = climb
    @property
    def energy_evaluator(self):
        return self.reactants.get_energy_evaluator(self._energy_evaluator)
    def _potential(self, energy_evaluator):
        def _func(coords, mask):
            coords = coords.reshape(coords.shape[:-1] + (-1, 3))
            coords = coords * UnitsData.convert("BohrRadius", energy_evaluator.distance_units)
            return energy_evaluator.evaluate(coords, order=0)[0]
        return _func
    def _jacobian(self, energy_evaluator, remove_translation_rotations=True):
        def _jac(coords, mask):
            coords = coords.reshape(coords.shape[:-1] + (-1, 3))
            coords = coords * UnitsData.convert("BohrRadius", energy_evaluator.distance_units)
            grad = energy_evaluator.evaluate(coords, order=[1])
            if remove_translation_rotations:
                grad = nput.remove_translation_rotations(grad,
                                                         coords,
                                                         masses=self.reactants.masses,
                                                         mass_weighted=False)
            return grad[0]
        return _jac

    # def prep_cart_coordinate_system(self, cart_sys, base_internals):
    #     super().prep_cart_coordinate_system(cart_sys, base_internals)
    #     if self.interpolation_gradient_scaling is not None:
    #         cart_sys.converter_options['gradient_function'] = self._jacobian(self.energy_evaluator)
    #         cart_sys.converter_options['gradient_scaling'] = self.interpolation_gradient_scaling
    #     return cart_sys
    def prep_int_coordinate_system(self, ints, new_coords, base_internals):
        super().prep_int_coordinate_system(ints, new_coords, base_internals)
        if self.interpolation_gradient_scaling is not None:
            ints.system.converter_options['gradient_function'] = self._jacobian(self.energy_evaluator)
            ints.system.converter_options['gradient_scaling'] = self.interpolation_gradient_scaling
        return ints

    def evaluate_profile_distances(self, profile:'list[Molecule]', normalize=True):
        step_finder = self.get_step_finder()
        dists = [
            step_finder.get_dist(
                p1.coords.flatten()[np.newaxis],
                p2.coords.flatten()[np.newaxis]
            )[0]
            for p1,p2 in zip(profile, profile[1:])
        ]
        d = np.cumsum([0] + dists)
        if normalize:
            d = d / d[-1]
        return d

    def evaluate_profile_energies(self, profile:'list[Molecule]', energy_evaluator=None):
        if energy_evaluator is None:
            energy_evaluator = self.energy_evaluator

        base_pot = self._potential(energy_evaluator)
        return [
            base_pot(i.coords.reshape(1, -1), None)[0]
            for i in profile
        ]

    def get_step_finder(self, spring_constant=None, energy_evaluator=None, climb=False):
        if spring_constant is None:
            spring_constant = self.spring_constant
        if energy_evaluator is None:
            energy_evaluator = self.energy_evaluator
        return nput.NudgedElasticBandStepFinder(
            self._potential(energy_evaluator),
            self._jacobian(energy_evaluator),
            spring_constants=spring_constant
        )

    def generate(self, num_images=None, spring_constant=None, energy_evaluator=None, return_preopt=False,
                 embedding_options=None, base_images=None, climb=None,
                 optimizer_settings=None, climbing_node_identifier=None,
                 return_info=False, **opt_opts):
        if return_info and return_preopt:
            raise ValueError("return_info and return_preopt are mutually exclusive")
        if base_images is None:
            base_images = super().generate(num_images=num_images)
        if climb is None:
            climb = self.climb
        step_finder = self.get_step_finder(spring_constant=spring_constant, energy_evaluator=energy_evaluator)

        if optimizer_settings is not None:
            opt_opts = optimizer_settings | opt_opts

        if embedding_options is None:
            embedding_options = {'masses':self.reactants.masses}
        image_coords = [b.coords.flatten() for b in base_images]
        if climb and climbing_node_identifier is None:
            climbing_node_identifier = 'first'
            opt_opts['function'] = step_finder.image_potential
        (res, nimg), converged, (errors, iterations) = nput.iterative_chain_minimize(
            image_coords,
            step_finder,
            embedding_options=embedding_options,
            climb=climb,
            climbing_node_identifier=climbing_node_identifier,
            **opt_opts
        )

        new_img = [i.modify(coords=c.reshape(-1, 3)) for i,c in zip(base_images, res)]
        if return_info:
            return new_img, dict(converged=bool(converged), errors=errors,
                                 iterations=iterations, image_numbers=nimg, profile_type='neb')
        if return_preopt:
            return base_images, new_img
        else:
            return new_img

class GrowingString(NudgedElasticBand):
    """Relax an interpolated path normal to itself and redistribute its images."""

    def get_step_finder(self, energy_evaluator=None, step_size=.001, **opts):
        if energy_evaluator is None:
            energy_evaluator = self.energy_evaluator
        return nput.StringMethodStepFinder(
            self._potential(energy_evaluator),
            self._jacobian(energy_evaluator),
            step_size=step_size, **opts
        )

    def generate(self, num_images=None, energy_evaluator=None, return_preopt=False,
                 embedding_options=None, base_images=None, step_size=.001,
                 reparametrizer=None, optimizer_settings=None, return_info=False,
                 **opt_opts):
        if return_info and return_preopt:
            raise ValueError("return_info and return_preopt are mutually exclusive")
        if base_images is None:
            base_images = InterpolatingProfileGenerator.generate(self, num_images=num_images)
        if len(base_images) < 3:
            raise ValueError("a string requires at least three images")
        if energy_evaluator is None:
            energy_evaluator = self.energy_evaluator
        if optimizer_settings is not None:
            opt_opts = optimizer_settings | opt_opts
        if embedding_options is None:
            embedding_options = {'masses': self.reactants.masses}

        image_coords = np.array([b.coords.flatten() for b in base_images])
        (res, counts), converged, (errors, iterations) = nput.string_method_minimize(
            image_coords[0], image_coords[-1],
            self._potential(energy_evaluator), self._jacobian(energy_evaluator),
            initial_images=image_coords, step_size=step_size,
            reparametrizer=reparametrizer,
            embedding_options=embedding_options, **opt_opts
        )
        new_images = [
            image.modify(coords=coords.reshape(-1, 3))
            for image, coords in zip(base_images, res)
        ]
        if return_info:
            return new_images, dict(converged=bool(converged), errors=errors,
                                    iterations=iterations, image_numbers=counts, profile_type='string')
        if return_preopt:
            return base_images, new_images
        return new_images

class ASEProfileGenerator(InterpolatingProfileGenerator):
    default_method: str
    default_optimizer_method: str
    default_optimizer: str
    def __init__(self,
                 reactant_complex: Molecule,
                 product_complex: Molecule,
                 *,
                 energy_evaluator: EnergyEvaluator,
                 coordinate_interpolator='ase',
                 num_images=10,
                 initial_image_positions=None,
                 internals=None,
                 max_displacement_step=None,
                 interpolation_gradient_scaling=None,
                 intermediates=None,
                 method=None,
                 optimizer_method=None,
                 optimizer=None,
                 **opts
                 ):
        self.interpolation_gradient_scaling = interpolation_gradient_scaling
        self._energy_evaluator = energy_evaluator
        if dev.str_is(coordinate_interpolator, 'ase'):
            if intermediates is not None:
                pre_traj = [reactant_complex] + list(intermediates) + [product_complex]
            else:
                pre_traj = [reactant_complex, product_complex]
            coordinate_interpolator = self.ASECoordinateInterpolator(pre_traj)
        super().__init__(
            reactant_complex,
            product_complex,
            coordinate_interpolator=coordinate_interpolator,
            num_images=num_images,
            initial_image_positions=initial_image_positions,
            internals=internals
        )
        self.opts = opts
        self.max_step = max_displacement_step
        self.num_images = num_images
        self.initial_image_positions = initial_image_positions
        if method is None:
            method = self.default_method
        self.method = method
        if optimizer_method is None:
            optimizer_method = self.default_optimizer_method
        self.optimizer_method = optimizer_method
        if optimizer is None:
            optimizer = self.default_optimizer
        self.optimizer = optimizer

    class ASECoordinateInterpolator:
        def __init__(self, initial_path):
            self.path = initial_path

    def prep_images(self,
                    num_images=None,
                    energy_evaluator=None,
                    base_images=None,
                    gradient_modification_function=None
                    ):

        if base_images is None:
            base_images = super().generate(num_images=num_images)
        elif num_images is not None:
            base_images = super().generate(num_images=num_images,
                                           initial_image_positions=[b.coords for b in base_images])

        if energy_evaluator is None:
            energy_evaluator = self._energy_evaluator
        if energy_evaluator is not None:
            base_images = [
                b.modify(energy_evaluator=energy_evaluator)
                for b in base_images
            ]

        base_images: list[Molecule]
        images = [
            img.to_ase(calculator_options=dict(gradient_modification_function=gradient_modification_function))
            for img in base_images
        ]

        return images

    def evaluate_profile_distances(self, profile:'list[Molecule]', normalize=True):
        dists = [
            p1.get_rmsd(p2)
            for p1, p2 in zip(profile[:-1], profile[1:])
        ]
        d = np.cumsum([0] + dists)
        if normalize:
            d = d / d[-1]
        return d

    def evaluate_profile_energies(self, profile:'list[Molecule]', energy_evaluator=None):
        if energy_evaluator is None:
            energy_evaluator = self._energy_evaluator

        return [
            p.modify(energy_evaluator=energy_evaluator).calculate_energy()
            for p in profile
        ]

    def generate(self,
                 num_images=None,
                 energy_evaluator=None,
                 base_images=None,
                 *,
                 method=None,
                 method_options=None,
                 optimizer_method=None,
                 optimizer=None,
                 maxstep=None,
                 tol=None,
                 max_iterations=None,
                 max_displacement=None,
                 gradient_modification_function=None,
                 optimizer_settings=None,
                 **opt_opts):
        if maxstep is None and max_displacement is not None:
            maxstep = max_displacement
        images = self.prep_images(
            num_images=num_images,
            energy_evaluator=energy_evaluator,
            gradient_modification_function=gradient_modification_function,
            base_images=base_images
        )


        if method is None:
            method = self.method
        if optimizer_method is None:
            optimizer_method = self.optimizer_method
        if optimizer is None:
            optimizer = self.optimizer

        if isinstance(method, str):
            method = {
                "method":method,
            }
        if method_options is not None:
            method = method | method_options
        method = self.opts | method

        if maxstep is None:
            maxstep = self.max_step

        if optimizer_settings is not None:
            optimizer_settings = optimizer_settings.copy()
            f = optimizer_settings.pop('fmax', None)
            if f is not None and 'fmax' not in opt_opts:
                opt_opts['fmax'] = f
            t = optimizer_settings.pop('tol', None)
            if tol is None:
                tol = t


        if tol is not None:
            opt_opts['fmax'] = tol

        if maxstep is not None:
            opt_opts["maxstep"] = maxstep

        if max_iterations is not None:
            opt_opts["steps"] = max_iterations

        _, images, _ = images[0].optimize_trajectory(images,
                                                     method,
                                                     optimizer=optimizer,
                                                     optimizer_method=optimizer_method,
                                                     return_coords=False,
                                                     optimizer_settings=optimizer_settings,
                                                     **opt_opts
                                                     )
        if energy_evaluator is None:
            energy_evaluator = self._energy_evaluator
        images = [Molecule.from_ase(i, energy_evaluator=energy_evaluator) for i in images]

        return images

class ASENEBGenerator(ASEProfileGenerator):
    default_method = 'neb'
    default_optimizer_method = 'improvedtangent'
    default_optimizer = 'FIRE'
    def __init__(self,
                 reactant_complex: Molecule,
                 product_complex: Molecule,
                 *,
                 energy_evaluator: EnergyEvaluator,
                 spring_constant=.01,
                 **opts
    ):
        super().__init__(
            reactant_complex,
            product_complex,
            energy_evaluator=energy_evaluator,
            **opts
        )
        self.spring_constant = spring_constant


    def generate(self,
                 num_images=None,
                 k=None,
                 spring_constant=None,
                 energy_evaluator=None,
                 return_preopt=False,
                 base_images=None,
                 method=None,
                 optimizer_method=None,
                 optimizer=None,
                 **opt_opts):
        if spring_constant is None:
            spring_constant = self.spring_constant
        if k is None:
            k = spring_constant * UnitsData.convert("Hartrees", "ElectronVolts")
        return super().generate(
            num_images=num_images,
            energy_evaluator=energy_evaluator,
            base_images=base_images,
            method=method,
            method_options={'k':k},
            optimizer_method=optimizer_method,
            optimizer=optimizer,
            **opt_opts
        )

class ASEDimerGenerator(ASEProfileGenerator):
    default_method = 'dimer'
    default_optimizer_method = None
    default_optimizer = 'minmode'
    def __init__(self,
                 reactant_complex: Molecule,
                 product_complex: Molecule,
                 *,
                 climb=True, # ignored
                 **opts
                 ):
        if not climb:
            raise ValueError(f"{type(self).__name__} only supports `climb=True`")
        super().__init__(
            reactant_complex,
            product_complex,
            **opts
        )

class PysisyphusProfileGenerator(InterpolatingProfileGenerator):
    default_coord_type = "dlc"
    default_method: str

    def __init__(self,
                 reactant_complex: Molecule,
                 product_complex: Molecule,
                 *,
                 energy_evaluator: EnergyEvaluator,
                 coordinate_interpolator=None,#'pysis',
                 num_images=10,
                 initial_image_positions=None,
                 internals=None,
                 max_displacement_step=None,
                 interpolation_gradient_scaling=None,
                 intermediates=None,
                 coord_type=None,
                 **opts
                 ):
        self.interpolation_gradient_scaling = interpolation_gradient_scaling
        self._energy_evaluator = energy_evaluator
        if dev.str_is(coordinate_interpolator, 'pysis'):
            if intermediates is not None:
                pre_traj = [reactant_complex] + list(intermediates) + [product_complex]
            else:
                pre_traj = [reactant_complex, product_complex]
            coordinate_interpolator = self.PysisCoordinateInterpolator(pre_traj)
        super().__init__(
            reactant_complex,
            product_complex,
            coordinate_interpolator=coordinate_interpolator,
            num_images=num_images,
            initial_image_positions=initial_image_positions,
            internals=internals,
            max_displacement_step=max_displacement_step
        )
        self.num_images = num_images
        self.initial_image_positions = initial_image_positions
        if coord_type is None:
            coord_type = self.default_coord_type
        self.coord_type = coord_type
        self.opts = opts

    class PysisCoordinateInterpolator:
        def __init__(self, initial_path):
            self.path = initial_path
        def __call__(self, traj):
            raise Exception(traj)

    def prep_images(self,
                    num_images=None,
                    energy_evaluator=None,
                    gradient_modification_function=None,
                    base_images=None,
                    coord_type=None,
                    out_dir=None
                    ):
        from McUtils.ExternalPrograms import patch_pysis_logging, prep_pysis_images
        patch_pysis_logging()

        if base_images is None:
            base_images = super().generate(num_images=num_images)
        elif num_images is not None:
            self.interpolator = self.get_interpolator(None,
                                                      trajectory=[b.coords for b in base_images]
                                                      )
            base_images = super().generate(num_images=num_images)

        if coord_type is None:
            coord_type = self.coord_type

        if energy_evaluator is None:
            energy_evaluator = self._energy_evaluator
        if energy_evaluator is not None:
            base_images = [
                b.modify(energy_evaluator=energy_evaluator)
                for b in base_images
            ]

        geoms = prep_pysis_images(
            base_images[0].atoms,
            [m.coords for m in base_images],
            coord_type=coord_type
        )
        for g,m in zip(geoms, base_images):
            eval = m.get_energy_evaluator().to_pysis(
                gradient_modification_function=gradient_modification_function
            )
            g.set_calculator(eval)
            if out_dir is not None:
                g.out_dir = out_dir



        return base_images, geoms

    def evaluate_profile_distances(self, profile: 'list[Molecule]', normalize=True):
        dists = [
            p1.get_rmsd(p2)
            for p1, p2 in zip(profile[:-1], profile[1:])
        ]
        d = np.cumsum([0] + dists)
        if normalize:
            d = d / d[-1]
        return d

    def evaluate_profile_energies(self, profile: 'list[Molecule]', energy_evaluator=None):
        if energy_evaluator is None:
            energy_evaluator = self._energy_evaluator

        return [
            p.modify(energy_evaluator=energy_evaluator).calculate_energy()
            for p in profile
        ]

    def generate(self,
                 num_images=None,
                 energy_evaluator=None,
                 base_images=None,
                 *,
                 gradient_modification_function=None,
                 method=None,
                 optimizer=None,
                 max_iterations=None,
                 tol=None,
                 coord_type=None,
                 optimizer_settings=None,
                 fixed_images=None,
                 out_dir=None,
                 **opt_opts):
        if optimizer_settings is None:
            optimizer_settings = {}

        t = optimizer_settings.pop('tol', None)
        if tol is None:
            tol = t
        if tol is not None:
            opt_opts['tol'] = tol

        t = optimizer_settings.pop('max_iterations', None)
        if max_iterations is None:
            max_iterations = t
        if max_iterations is not None:
            opt_opts['max_cycles'] = max_iterations

        from McUtils.ExternalPrograms import patch_pysis_logging, run_pysisyphus
        patch_pysis_logging()
        with dev.DefaultDirectory(out_dir) as od:
            import pysisyphus.config
            cur_od = pysisyphus.config.OUT_DIR_DEFAULT
            try:
                pysisyphus.config.OUT_DIR_DEFAULT = od

                if method is None:
                    method = self.default_method

                base_images, images = self.prep_images(
                    num_images=num_images,
                    energy_evaluator=energy_evaluator,
                    gradient_modification_function=gradient_modification_function,
                    base_images=base_images,
                    coord_type=coord_type,
                    out_dir=od
                )

                generator, optimizer, _ = run_pysisyphus(
                    energy_evaluator,
                    method,
                    images=images,
                    optimizer=optimizer,
                    optimizer_settings=optimizer_settings,
                    return_logs=False,
                    fixed_images=fixed_images,
                    **(self.opts | opt_opts)
                )
                if hasattr(generator, 'eliminated_nodes'):
                    eliminated_nodes = generator.eliminated_nodes
                else:
                    eliminated_nodes = []
            finally:
                pysisyphus.config.OUT_DIR_DEFAULT = cur_od

            return [
                b.modify(coords=i.cart_coords.reshape(-1, 3),
                         meta=dict(b.metadata.get('meta', {}),
                                   optimized=bool(optimizer.is_converged),
                                   optimization_method=method,
                                   optimization_cycles=int(getattr(optimizer, 'cur_cycle', -1)) + 1))
                    if i is generator else b.modify(coords=i.cart_coords.reshape(-1, 3))
                for n,(b,i) in enumerate(zip(base_images, images))
                if n not in eliminated_nodes
            ]

class PysisNEBGenerator(PysisyphusProfileGenerator):
    def __init__(self,
                 reactant_complex: Molecule,
                 product_complex: Molecule,
                 *,
                 energy_evaluator: EnergyEvaluator,
                 coordinate_interpolator='pysis',
                 num_images=10,
                 initial_image_positions=None,
                 internals=None,
                 max_displacement_step=None,
                 intermediates=None,
                 coord_type=None,
                 spring_constant=.1,
                 **opts
    ):
        super().__init__(
            reactant_complex,
            product_complex,
            energy_evaluator=energy_evaluator,
            coordinate_interpolator=coordinate_interpolator,
            num_images=num_images,
            initial_image_positions=initial_image_positions,
            internals=internals,
            max_displacement_step=max_displacement_step,
            intermediates=intermediates,
            coord_type=coord_type,
            **opts
        )
        self.spring_constant = spring_constant

    def generate(self,
                 num_images=None,
                 k_min=None,
                 spring_constant=None,
                 energy_evaluator=None,
                 return_preopt=False,
                 base_images=None,
                 method='neb',
                 optimizer=None,
                 **opt_opts):
        if spring_constant is None:
            spring_constant = self.spring_constant
        if k_min is None:
            k_min = spring_constant
        return super().generate(
            num_images=num_images,
            k_min=k_min,
            energy_evaluator=energy_evaluator,
            base_images=base_images,
            method=method,
            optimizer=optimizer,
            **opt_opts
        )

@ProfileGenerator.register('pys-gsm')
class PysisGSMGenerator(PysisyphusProfileGenerator):
    default_method = 'gsm'

@ProfileGenerator.register('pys-fsm')
class PysisFSMGenerator(PysisyphusProfileGenerator):
    default_method = 'fsm'

@ProfileGenerator.register('pys-cos')
class PysisCOSGenerator(PysisyphusProfileGenerator):
    default_method = 'cos'

@ProfileGenerator.register('pys-string')
class PysisZTSGenerator(PysisyphusProfileGenerator):
    default_coord_type = "cartesian" # pysis is buggy
    default_method = 'zts'

@ProfileGenerator.register('pys-dimer')
class PysisDimerGenerator(PysisyphusProfileGenerator):
    default_method = 'dimer'

@ProfileGenerator.register('pys-ts')
class PysisTSGenerator(PysisyphusProfileGenerator):
    default_method = 'ts'


# Registered recipes are configuration only; each stage resolves lazily through
# the same profile registry after all Reactions modules have been imported.
for _path_method in ('neb', 'string'):
    for _downhill_method in ('irc', 'qrc'):
        _stages = [
            dict(name=_path_method, profile_generator='reaction-path',
                 options=dict(method=_path_method)),
            dict(name='ts', profile_generator='eigenvector-following',
                 generate_options=dict(image_selector='peaks')),
            dict(name=_downhill_method, profile_generator=_downhill_method)
        ]
        CompositeProfileGenerator.register_pipeline(
            f'{_path_method}-ts-{_downhill_method}', _stages
        )
        CompositeProfileGenerator.register_pipeline(
            f'scan-{_path_method}-ts-{_downhill_method}',
            [dict(name='scan', profile_generator='relaxed-scan')] + _stages
        )
del _path_method, _downhill_method, _stages
