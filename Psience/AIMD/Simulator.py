import collections, functools, os, numpy as np
import abc
from McUtils.Data import AtomData, UnitsData, PotentialData
from McUtils.Zachary import FiniteDifferenceDerivative, RBFDInterpolator
import McUtils.Numputils as nput

from .Coordinates import PropagationCoordinates, _pack_json, _unpack_json

from ..Molecools import Molecule, MolecularZMatrixCoordinateSystem
from ..Molecools.Properties import PropertyManager

__all__ = [
    "AIMDSimulator",
    "RMSDBiasPotential",
    "PairwisePotential",
    "CoarseGrainedMapping",
    "RigidBodyStepPredictor",
    "MDThermostat",
    "MDStepPredictor",
    "BrownianStepPredictor",
    "PropagationCoordinates"
]


# ============================================================
# Thermostats
# ============================================================

class MDThermostat:
    """
    Base class for MD thermostats. Subclasses register themselves under
    `name` so they can be constructed from a plain string or a dict spec.
    """
    name = None
    _registry = {}

    def __init_subclass__(cls, **kwargs):
        super().__init_subclass__(**kwargs)
        if cls.name is not None:
            MDThermostat._registry[cls.name] = cls

    def __init__(self, target_temperature=None, **opts):
        if target_temperature is None:
            raise ValueError(f"{type(self).__name__} requires `target_temperature`")
        if np.ndim(target_temperature) != 0 or not np.isfinite(target_temperature) or target_temperature < 0:
            raise ValueError("target_temperature must be finite and nonnegative")
        self.target_temperature = float(target_temperature)
        self.opts = opts  # unconsumed kwargs kept around for introspection/debugging

    def get_state(self):
        """JSON-able internal state (the random generator, if there is one) saved with a trajectory file so a restart continues the same stream"""
        rng = getattr(self, '_rng', None)
        return {} if rng is None else {'rng': rng.bit_generator.state}

    def set_state(self, state):
        rng = getattr(self, '_rng', None)
        if rng is not None and 'rng' in state:
            rng.bit_generator.state = state['rng']

    def apply_thermostat(self, positions, velocities, sim=None):
        """
        Adjust (positions, velocities) for one integration step.
        `sim` is the parent AIMDSimulator, passed for access to dt, masses,
        instantaneous temperature, etc. Must return (positions, velocities).
        """
        raise NotImplementedError("subclasses must implement `apply_thermostat`")

    @classmethod
    def from_spec(cls, spec, **default_opts):
        """
        Build a thermostat from:
          - None                 -> None
          - MDThermostat instance -> returned as-is
          - str                  -> registry lookup, using `default_opts`
          - dict with 'type' key -> registry lookup, dict overrides `default_opts`
        """
        if spec is None:
            return None
        if isinstance(spec, MDThermostat):
            return spec

        if isinstance(spec, str):
            kind = spec
            opts = dict(default_opts)
        elif isinstance(spec, dict):
            spec = dict(spec)  # don't mutate caller's dict
            if 'type' not in spec:
                raise ValueError("thermostat dict spec must include a 'type' key")
            kind = spec.pop('type')
            opts = dict(default_opts)
            opts.update(spec)  # explicit dict entries win over defaults
        else:
            raise TypeError(f"can't build a thermostat from {spec!r}")

        if kind not in cls._registry:
            raise ValueError(
                f"unknown thermostat type '{kind}'; registered types: {sorted(cls._registry)}"
            )
        return cls._registry[kind](**opts)


class RescaleThermostat(MDThermostat):
    """Crude direct velocity rescaling to the target temperature every step."""
    name = 'rescale'

    def apply_thermostat(self, positions, velocities, sim=None):
        T = sim._temperature(velocities)
        if self.target_temperature > 0 and np.any(T <= 0):
            raise ValueError("cannot rescale zero kinetic energy to a positive temperature; supply initial velocities or use Langevin")
        scale = np.sqrt(np.divide(self.target_temperature, T, out=np.zeros_like(T), where=T > 0))
        scale = np.reshape(scale, scale.shape + (1,) * (velocities.ndim - np.ndim(scale)))
        return positions, velocities * scale


class BerendsenThermostat(MDThermostat):
    """Weak-coupling thermostat. Good for equilibration, not rigorous NVT sampling."""
    name = 'berendsen'

    def __init__(self, target_temperature=None, tau=None, **opts):
        super().__init__(target_temperature=target_temperature, **opts)
        if tau is not None and (np.ndim(tau) != 0 or not np.isfinite(tau) or tau <= 0):
            raise ValueError("tau must be finite and positive")
        self.tau = tau  # falls back to 100*dt if unset, resolved at call time

    def apply_thermostat(self, positions, velocities, sim=None):
        tau = self.tau if self.tau is not None else 100 * sim.dt
        T = sim._temperature(velocities)
        if self.target_temperature > 0 and np.any(T <= 0):
            raise ValueError("cannot rescale zero kinetic energy to a positive temperature; supply initial velocities or use Langevin")
        ratio = np.divide(self.target_temperature, T, out=np.ones_like(T), where=T > 0)
        factor = 1 + (sim.dt / tau) * (ratio - 1)
        if np.any(factor < 0):
            raise ValueError("Berendsen timestep/tau would produce negative kinetic energy")
        lam = np.sqrt(factor)
        lam = np.reshape(lam, lam.shape + (1,) * (velocities.ndim - np.ndim(lam)))
        return positions, velocities * lam


class LangevinThermostat(MDThermostat):
    """Exact Ornstein-Uhlenbeck velocity update (friction in inverse atomic time).

    This removes the Euler thermostat's stationary kinetic-energy bias. The
    force/drift predictor still has its own finite-timestep sampling error.
    """
    name = 'langevin'

    def __init__(self, target_temperature=None, friction=0.01, seed=None, **opts):
        super().__init__(target_temperature=target_temperature, **opts)
        if np.ndim(friction) != 0 or not np.isfinite(friction) or friction < 0:
            raise ValueError("friction must be finite and nonnegative")
        self.friction = float(friction)
        self._rng = np.random.default_rng(seed)

    def apply_thermostat(self, positions, velocities, sim=None):
        gamma = self.friction
        mass = sim._mass
        # Langevin noise uses the thermal energy k_B T, expressed in Hartrees.
        thermal_energy = self.target_temperature * UnitsData.convert(
            "Kelvins", "Hartrees", equivalences=("thermal",)
        )
        decay = np.exp(-gamma * sim.dt)
        sigma = np.sqrt(-np.expm1(-2 * gamma * sim.dt) * thermal_energy / mass)
        rand = self._rng.normal(size=velocities.shape)
        velocities = decay * velocities + sigma * rand
        return positions, velocities

class MDStepPredictor(metaclass=abc.ABCMeta):
    """
    Base class for MD step integrators. Subclasses register themselves under
    `name` so they can be constructed from a plain string or a dict spec,
    exactly like MDThermostat. Positions-only predictors set
    ``has_velocities=False`` and return None for velocities.
    """
    name = None
    has_velocities = True
    history_fields = ()
    _registry = {}

    def __init_subclass__(cls, **kwargs):
        super().__init_subclass__(**kwargs)
        if cls.name is not None:
            MDStepPredictor._registry[cls.name] = cls

    def __init__(self, **opts):
        self.opts = opts

    def get_state(self):
        """Arrays of internal state that the next step depends on (none for one-step methods), saved with a trajectory file"""
        return {}

    def set_state(self, state):
        pass

    def initialize_simulation(self, sim):
        """Initialize predictor-specific constraints and degrees of freedom."""
        pass

    def finalize_step(self, positions, velocities, sim=None):
        """Restore predictor constraints after a thermostat update."""
        return positions, velocities

    @abc.abstractmethod
    def predict_step(self, positions, velocities, forces, sim=None):
        """
        Advance one step. `forces` is the force at the *current* positions
        (possibly None, in which case the predictor should evaluate it via
        `sim.get_forces(positions)`). `sim` is the parent AIMDSimulator, for
        access to `dt`, `_mass`, `get_forces`, `_recenter`, etc.
        Must return (new_positions, new_velocities, new_forces).
        """
        raise NotImplementedError("subclasses must implement `predict_step`")

    @classmethod
    def from_spec(cls, spec, **default_opts):
        """
        Build a step predictor from:
          - None                  -> default ('velocity-verlet')
          - MDStepPredictor instance -> returned as-is
          - str                   -> registry lookup, using `default_opts`
          - dict with 'type' key  -> registry lookup, dict overrides `default_opts`
        """
        if spec is None:
            spec = 'velocity-verlet'
        if isinstance(spec, MDStepPredictor):
            return spec

        if isinstance(spec, str):
            kind = spec
            opts = dict(default_opts)
        elif isinstance(spec, dict):
            spec = dict(spec)
            if 'type' not in spec:
                raise ValueError("step predictor dict spec must include a 'type' key")
            kind = spec.pop('type')
            opts = dict(default_opts)
            opts.update(spec)
        else:
            raise TypeError(f"can't build a step predictor from {spec!r}")

        if kind not in cls._registry:
            raise ValueError(
                f"unknown step predictor type '{kind}'; registered types: {sorted(cls._registry)}"
            )
        return cls._registry[kind](**opts)


class BrownianStepPredictor(MDStepPredictor):
    """Euler-Maruyama propagation with constant isotropic particle diffusion.

    ``diffusion`` is a scalar or one value per particle, in length squared
    per time. ``thermal_energy`` is k_B T in the force callback's energy units.
    Coordinates stay unwrapped; periodic force callbacks handle their own
    minimum-image geometry. Velocities and kinetic energy are undefined.

    With interacting particles this first-order scheme has finite-timestep
    equilibrium bias; decrease the timestep to establish convergence.
    """
    name = 'brownian'
    has_velocities = False

    def __init__(self, diffusion=None, *, thermal_energy, seed=None, **opts):
        super().__init__(**opts)
        self.default_diffusion = None if diffusion is None else np.array(diffusion, dtype=float, copy=True)
        if self.default_diffusion is not None and (self.default_diffusion.ndim > 1 or self.default_diffusion.size == 0
                or not np.all(np.isfinite(self.default_diffusion)) or np.any(self.default_diffusion < 0)):
            raise ValueError('diffusion must be finite nonnegative scalar or particle vector')
        if np.ndim(thermal_energy) != 0 or not np.isfinite(thermal_energy) or thermal_energy <= 0:
            raise ValueError('thermal_energy must be finite and positive')
        self.thermal_energy = float(thermal_energy)
        # Own a PCG64 stream so all state is JSON-serializable, as with the
        # simulator's other stochastic components. Pass a seed/SeedSequence.
        self._rng = np.random.Generator(np.random.PCG64(seed))

    def _diffusion_for(self, positions):
        return positions.diffusion_array

    def initialize_simulation(self, sim):
        if not sim._atomic_structs:
            raise ValueError('brownian currently requires Cartesian particle coordinates')
        if sim._internals is not None:
            raise ValueError('brownian requires a Cartesian force callback, without internals')
        if sim.thermostat is not None:
            raise ValueError('brownian includes its own thermal noise; do not add a velocity thermostat')
        if sim._recenter_positions or sim._remove_rotation:
            raise ValueError('brownian requires recenter=False and remove_rotation=False')
        for chunk in sim.coords.chunks:
            if chunk.diffusion is None:
                if self.default_diffusion is None:
                    raise ValueError('diffusion must be provided on PropagationCoordinates or as a predictor default')
                chunk.set_diffusion(self.default_diffusion)
            self._diffusion_for(chunk)

    def get_state(self):
        state = dict(thermal_energy=np.array(self.thermal_energy), rng=_pack_json(self._rng.bit_generator.state))
        if self.default_diffusion is not None:
            state['diffusion'] = self.default_diffusion.copy()
        return state

    def set_state(self, state):
        if not np.array_equal(state.get('diffusion'), self.default_diffusion):
            raise ValueError('restart requires the same diffusion constants')
        if float(state['thermal_energy']) != self.thermal_energy:
            raise ValueError('restart requires the same thermal_energy')
        self._rng.bit_generator.state = _unpack_json(state['rng'])

    def predict_step(self, positions, velocities, forces, sim=None):
        if forces is None:
            forces = sim.get_forces(positions)
        diffusion = self._diffusion_for(positions)
        dt = sim.dt
        new_positions = (positions.displaced((diffusion*dt/self.thermal_energy)*forces
                         + np.sqrt(2*diffusion*dt)*self._rng.normal(size=positions.shape)))
        return new_positions, None, sim.get_forces(new_positions)


class VelocityVerletStepPredictor(MDStepPredictor):
    """Standard velocity-Verlet -- symplectic, time-reversible, 1 force eval/step."""
    name = 'velocity-verlet'

    def predict_step(self, positions, velocities, forces, sim=None):
        if forces is None:
            forces = sim.get_forces(positions)

        dt, mass = sim.dt, sim._mass
        new_positions = positions.displaced(velocities * dt + forces / (2 * mass) * dt ** 2)
        new_positions = sim._recenter(new_positions)

        new_forces = sim.get_forces(new_positions)
        new_velocities = velocities + dt * (forces + new_forces) / (2 * mass)

        return new_positions, new_velocities, new_forces


class PositionVerletStepPredictor(MDStepPredictor):
    """
    Position-Verlet: velocity-centered dual of velocity-Verlet. Same order of
    accuracy and symplectic properties, different bookkeeping (updates
    velocity at the half-step, position twice per step). Uses two force evaluations per step
    to also return an endpoint force; included mostly for completeness /
    cases where you specifically want position updates centered on the force
    evaluation point.
    """
    name = 'position-verlet'

    def predict_step(self, positions, velocities, forces, sim=None):
        dt, mass = sim.dt, sim._mass
        mid_positions = sim._recenter(positions.displaced(velocities * dt / 2))

        mid_forces = sim.get_forces(mid_positions)
        new_velocities = velocities + mid_forces / mass * dt

        new_positions = sim._recenter(mid_positions.displaced(new_velocities * dt / 2))
        new_forces = sim.get_forces(new_positions)  # the public/cache contract is the endpoint force

        return new_positions, new_velocities, new_forces


class BeemanStepPredictor(MDStepPredictor):
    """
    Beeman's algorithm: uses the previous step's forces in addition to the
    current ones for a more accurate velocity estimate. NOT symplectic --
    energy drifts more than velocity-Verlet over long trajectories -- but
    gives better instantaneous velocities/temperature, which can matter if
    you're feeding those into a sensitive thermostat. Needs to persist the
    prior force between calls, so state lives on the instance.
    """
    name = 'beeman'
    history_fields = ('f_prev',)

    def __init__(self, **opts):
        super().__init__(**opts)
        self._f_prev = None  # f(t - dt); bootstrapped to f(t) on the first call

    def get_state(self):
        return {} if self._f_prev is None else {'f_prev': self._f_prev}

    def set_state(self, state):
        self._f_prev = state.get('f_prev')

    def predict_step(self, positions, velocities, forces, sim=None):
        if forces is None:
            forces = sim.get_forces(positions)
        f_prev = self._f_prev if self._f_prev is not None else forces

        dt, mass = sim.dt, sim._mass
        new_positions = positions.displaced(velocities * dt + (4 * forces - f_prev) * dt ** 2 / (6 * mass))
        new_positions = sim._recenter(new_positions)

        new_forces = sim.get_forces(new_positions)
        new_velocities = velocities + (2 * new_forces + 5 * forces - f_prev) * dt / (6 * mass)

        self._f_prev = forces
        return new_positions, new_velocities, new_forces

class InternalCoordinateStepPredictor(MDStepPredictor):
    """Reserved internal-coordinate integrator; incomplete equations are disabled.

    Internal force callbacks remain supported by ``AIMDSimulator(internals=...)``
    with the Cartesian velocity-Verlet, position-Verlet, or Beeman predictors.
    """
    name = 'internal-verlet'

    def initialize_simulation(self, sim):
        raise NotImplementedError(
            "internal-verlet is not validated: its back transform and curvilinear acceleration are incomplete; "
            "use velocity-verlet with internals=... for internal force callbacks and Cartesian propagation"
        )

    def predict_step(self, positions, velocities, forces, sim=None):
        self.initialize_simulation(sim)

class RMSDBiasPotential:
    """
    Wraps a force function with a CREST-style metadynamics bias: a
    history-dependent Gaussian potential in RMSD-space (after optimal Kabsch
    alignment) built from structures visited earlier in the trajectory. This
    discourages revisiting already-sampled conformations and drives
    exploration -- the same mechanism CREST uses for metadynamics-based
    conformer search.

        V_bias(x) = sum_k height * exp(-alpha * RMSD(x, x_k)^2)
        alpha = 1 / (2 * width**2)

    The RMSD gradient doesn't need to differentiate through the alignment
    rotation itself: because that rotation is chosen to minimize the RMSD,
    its derivative vanishes at the optimum (envelope theorem), so the
    gradient reduces to a simple aligned-displacement term -- no extra
    rotation-derivative bookkeeping required.

    Coordinates are Cartesian, shaped (n_traj, n_atoms, 3). The default RMSD
    is the unweighted per-atom Cartesian RMSD used by CREST. Mass weighting
    is an optional extension; the weights sum to one in both the alignment
    and the energy. Only proper rotations are allowed.

    `forces` and `bias_energy` evaluate the current history without depositing.
    `deposit` explicitly stores structures, and `advance` counts a completed
    step and deposits on the configured stride. Standalone `__call__` retains
    the force-wrapper convention: evaluate, then advance once. AIMDSimulator
    recognizes this wrapper and advances after each completed integration step,
    independently of how often its forces are queried. Pass `bias.forces` to
    the simulator instead to use a frozen history.

    This implements the Cartesian Gaussian bias, rather than CREST's complete
    conformer-search workflow or its optional hill damping. Internal-coordinate
    force callbacks must be converted to Cartesian forces before wrapping.
    """

    def __init__(self,
                 force_function,
                 k=20,
                 height=0.001,
                 width=0.5,
                 stride=1,
                 masses=None,
                 mass_weighted=False,
                 shared_history=False):
        """
        :param force_function: unbiased force function, force_function(coords) -> forces,
            coords shaped (n_traj, n_atoms, 3)
        :param k: max number of most recently deposited structures to retain (rolling window)
        :param height: Gaussian height, energy units matching force_function's output (e.g. Hartree).
            CREST-typical scale is a few kcal/mol; start small and tune upward if the
            trajectory isn't escaping local minima fast enough.
        :param width: Gaussian width in RMSD units (e.g. Bohr, if coords are atomic units)
        :param stride: deposit every `stride` completed AIMD steps (or standalone
            wrapper calls). The initial structure is not automatically deposited;
            call `deposit` explicitly if it should be included.
        :param masses: optional positive (n_atoms,) array for mass-weighted alignment/RMSD
        :param mass_weighted: toggle mass weighting even if masses were supplied
        :param shared_history: if True, pool history across all trajectories in a batch
            (multiple-walkers metadynamics, biases shared across walkers); if False
            (default) each trajectory in the batch keeps its own independent history
        """
        for name, value in [('k', k), ('stride', stride)]:
            if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value <= 0:
                raise ValueError(f"{name} must be a positive integer")
        if not np.isfinite(width) or width <= 0:
            raise ValueError("width must be finite and positive")
        if not np.isfinite(height) or height < 0:
            raise ValueError("height must be finite and nonnegative")
        self.force_function = force_function
        self.k = k
        self.height = height
        self.width = width
        self.alpha = 1 / (2 * width ** 2)
        self.stride = stride
        self.masses = None if masses is None else np.array(masses, dtype=float, copy=True)
        if self.masses is not None and (
                self.masses.ndim != 1 or len(self.masses) == 0
                or not np.all(np.isfinite(self.masses)) or np.any(self.masses <= 0)):
            raise ValueError("masses must be a finite, positive one-dimensional array")
        self.mass_weighted = mass_weighted and (self.masses is not None)
        self._weights = None
        self.shared_history = shared_history

        self._full_history = False
        self._history_pointer = 0
        self._histories = None
        self._call_count = 0
        self._history_version = 0

    def _validate_coords(self, coords):
        coords = np.asarray(coords, dtype=float)
        if coords.ndim != 3 or coords.shape[-1] != 3 or 0 in coords.shape:
            raise ValueError("Cartesian coords must have shape (n_traj, n_atoms, 3) with nonempty axes")
        if not np.all(np.isfinite(coords)):
            raise ValueError("coords must be finite")
        if self.masses is not None and len(self.masses) != coords.shape[-2]:
            raise ValueError("masses must contain one entry per atom")
        if self._histories is not None:
            expected = self._histories.shape[1:]
            actual = coords.shape[1:] if self.shared_history else coords.shape
            if actual != expected:
                raise ValueError("coordinate shape changed; reset the bias before reusing it")
        return coords

    def _init_histories(self, init_coords):
        self._full_history = False
        self._history_pointer = 0
        base_shape = init_coords.shape
        if self.shared_history:
            base_shape = base_shape[1:]
        self._histories = np.zeros((self.k,) + base_shape)

    def get_weights(self, coords):
        n_atoms = coords.shape[-2]
        if self.masses is not None and len(self.masses) != n_atoms:
            raise ValueError("masses must contain one entry per atom")
        if self._weights is None:
            w = self.masses if self.mass_weighted else np.ones(n_atoms)
            self._weights = w / np.sum(w)
        elif len(self._weights) != n_atoms:
            raise ValueError("atom count changed; reset the bias before reusing it")
        return self._weights

    @staticmethod
    def _aligned_displacement(x, h, w):
        # Align the reference INTO the query frame, so the displacement (and
        # hence the force) is already in the original Cartesian frame.
        x = x - np.sum(w[:, np.newaxis] * x, axis=0)
        h = h - np.sum(w[:, np.newaxis] * h, axis=0)
        u, _, vt = np.linalg.svd((w[:, np.newaxis] * h).T @ x)
        if np.linalg.det(u @ vt) < 0:
            u[:, -1] *= -1
        return x - h @ (u @ vt)

    def _bias_terms(self, x, history, w):
        energy = 0.
        force = np.zeros_like(x, dtype=float)
        for h in history:
            diff = self._aligned_displacement(x, h, w)
            rmsd2 = np.sum(w[:, np.newaxis] * diff**2)
            gaussian = self.height * np.exp(-self.alpha * rmsd2)
            energy += gaussian
            # F = -dV/dx. Using the squared RMSD avoids division by zero at
            # a deposited geometry, including planar and linear structures.
            force += 2 * self.alpha * gaussian * w[:, np.newaxis] * diff
        return energy, force

    def _bias_force(self, x, history, w):
        return self._bias_terms(x, history, w)[1]

    def _history(self, walker):
        if self._histories is None:
            return ()
        history = self._histories if self.shared_history else self._histories[:, walker]
        return history if self._full_history else history[:self._history_pointer]

    def bias_energy(self, coords):
        """Bias energies, one per walker; does not deposit or advance time."""
        coords = self._validate_coords(coords)
        w = self.get_weights(coords)
        return np.array([self._bias_terms(x, self._history(i), w)[0]
                         for i, x in enumerate(coords)])

    def forces(self, coords):
        """Physical plus bias forces using the current history, without depositing."""
        coords = self._validate_coords(coords)
        forces = np.array(self.force_function(coords), dtype=float, copy=True)
        if forces.shape != coords.shape or not np.all(np.isfinite(forces)):
            raise ValueError("force_function must return finite forces with the same shape as coords")
        w = self.get_weights(coords)
        for i, x in enumerate(coords):
            forces[i] += self._bias_force(x, self._history(i), w)
        return forces

    def deposit(self, coords):
        """Copy all walkers into the ring buffer without advancing the stride counter.

        Independent mode retains k batches (k structures per walker); shared
        mode retains k structures total, inserting walkers in batch order.
        """
        coords = self._validate_coords(coords)
        self.get_weights(coords)
        if self._histories is None:
            self._init_histories(coords)
        snapshots = coords if self.shared_history else coords[np.newaxis]
        for snapshot in snapshots:
            self._histories[self._history_pointer] = snapshot
            self._history_pointer += 1
            if self._history_pointer >= self.k:
                self._full_history = True
                self._history_pointer = 0
        self._history_version += 1

    def advance(self, coords):
        """Count one completed step, deposit on stride, and return whether history changed."""
        coords = self._validate_coords(coords)
        self._call_count += 1
        if self._call_count % self.stride == 0:
            self.deposit(coords)
            return True
        return False

    def __call__(self, coords):
        forces = self.forces(coords)
        self.advance(coords)
        return forces

    def reset(self):
        """Clear deposited history and call counter (e.g. reusing one instance across runs)."""
        self._histories = None
        self._call_count = 0
        self._history_pointer = 0
        self._full_history = False
        self._weights = None
        self._history_version += 1

class AIMDSimulator:
    """Particle dynamics with a pluggable step predictor.

    ``coords`` is a PropagationCoordinates instance owning aligned particle
    data. Homogeneous batches retain one ordinary coordinate array; compatible
    chunks let independent walkers change particle count or type separately.
    Predictors select algorithms while the structure manages array operations.

    Positions-only predictors allow ``atoms=None`` and have no velocities or
    kinetic observables. Recentering and trajectory embedding default off for
    these runs; their existing inertial defaults remain enabled.
    """
    __props__ = (
        "atomic_structures",
        "internals",
        "velocities",
        "track_kinetic_energy",
        "track_velocities",
        "timestep",
        "sampling_rate",
        "thermostat",
        "target_temperature"
    )
    def __init__(self,
                 atoms,
                 coordinates,
                 force_function,
                 atomic_structures=None,
                 internals=None,
                 velocities=None,
                 track_kinetic_energy=False,
                 track_velocities=False,
                 timestep=.1,
                 sampling_rate=1,
                 step_predictor=None,  # None | str | dict | MDStepPredictor instance
                 thermostat=None,           # None | str | dict | MDThermostat instance
                 target_temperature=None,   # Kelvin; used as default if `thermostat` doesn't set its own
                 remove_rotation=False,
                 recenter=None,  # defaults to True for inertial, False for Brownian
                 trajectory_file=None,      # stream frames to this file (see `flush`, `restart`)
                 flush_every=100            # frames held in memory before they are written
                 ):
        for name, value in [('sampling_rate', sampling_rate), ('flush_every', flush_every)]:
            if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value <= 0:
                raise ValueError(f"{name} must be a positive integer")
        if np.ndim(timestep) != 0 or not np.isfinite(timestep) or timestep <= 0:
            raise ValueError("timestep must be finite and positive")
        self._active_coordinates = None
        self.step_predictor = MDStepPredictor.from_spec(step_predictor)
        self._has_velocities = self.step_predictor.has_velocities
        if isinstance(coordinates, PropagationCoordinates):
            if atoms is not None:
                raise ValueError('atoms/masses belong to the supplied PropagationCoordinates')
            if atomic_structures is not None and bool(atomic_structures) != coordinates.atomic_structures:
                raise ValueError('coordinate representation disagrees with PropagationCoordinates')
            self._coords = coordinates.copy()
        else:
            self._coords = PropagationCoordinates(coordinates, atoms=atoms,
                                                   atomic_structures=atomic_structures)
        self._atomic_structs = self.coords.atomic_structures
        self._recenter_positions = self._has_velocities if recenter is None else bool(recenter)
        for chunk in self.coords.chunks:
            if self._has_velocities:
                if chunk.masses is None:
                    raise ValueError('inertial propagation requires atoms or masses')
                if velocities is not None:
                    if not self.coords.is_homogeneous:
                        raise ValueError('set per-walker velocities on PropagationCoordinates')
                    chunk.velocities = velocities
                elif chunk.velocities is None:
                    chunk.velocities = 0.
            elif velocities is not None or chunk.velocities is not None or track_velocities or track_kinetic_energy:
                raise ValueError('positions-only propagation has no velocities or kinetic energy to initialize/track')
        self.coords.invalidate()
        if internals is not None and not self.coords.is_homogeneous:
            raise ValueError('internal-coordinate forces require a fixed homogeneous particle layout')
        if isinstance(force_function, RMSDBiasPotential) and not self.coords.is_homogeneous:
            raise ValueError('RMSD bias requires a fixed homogeneous particle layout')
        if not self._has_velocities and internals is not None:
            raise ValueError('positions-only propagation currently requires Cartesian forces, without internals')
        if isinstance(force_function, RMSDBiasPotential) and internals is not None:
            raise ValueError("RMSDBiasPotential requires a Cartesian force callback (internals=None)")
        if internals is not None:
            if not isinstance(internals, MolecularZMatrixCoordinateSystem):
                base_mol = Molecule(
                    ['H']*len(self.masses),
                    coords=self.coords,
                    masses=self.masses,
                    internals=internals
                )
                internals = [base_mol.coords.system, base_mol.internal_coordinates.system]
            else:
                internals = [internals.molecule.coords.system, internals]
        self._internals = internals
        self.force_function = force_function
        self._prev_bias_version = (
            force_function._history_version if isinstance(force_function, RMSDBiasPotential) else None
        )

        self.trajectory = collections.deque()
        self.trajectory.append(self.coords.snapshot(include_velocities=track_velocities))
        if track_kinetic_energy:
            self.kinetic_energies = collections.deque()
            self.kinetic_energies.append(
                self.coords.kinetic_energy()
            )
        else:
            self.kinetic_energies = None
        if track_velocities:
            self.velocity_deque = collections.deque()
            self.velocity_deque.append(self.velocities)
        else:
            self.velocity_deque = None
        self.steps = 0
        self.dt = timestep
        self.sampling_rate = sampling_rate

        self.thermostat = MDThermostat.from_spec(thermostat, target_temperature=target_temperature)
        self.target_temperature = (
            self.thermostat.target_temperature if self.thermostat is not None else target_temperature
        )
        self._remove_rotation = bool(remove_rotation)
        if self._remove_rotation and not self._atomic_structs:
            raise ValueError("remove_rotation requires Cartesian atomic structures")
        for chunk in self.coords.chunks:
            if self._has_velocities:
                chunk.n_dof = ((3*chunk.n_particles-(3 if self._recenter_positions else 0))
                               if chunk.atomic_structures else chunk.n_particles)
            chunk.velocities = chunk.project_velocities(chunk.velocities,
                recenter=self._recenter_positions, remove_rotation=self._remove_rotation)
        self.step_predictor.initialize_simulation(self)
        self._coords = self.coords.coalesced()
        if self.thermostat is not None and any(np.any(np.asarray(c.n_dof) <= 0) for c in self.coords.chunks):
            raise ValueError('a thermostat requires at least one unconstrained degree of freedom')
        self.trajectory[0] = self.coords.snapshot(include_velocities=track_velocities)
        if self.velocity_deque is not None:
            self.velocity_deque[0] = self.velocities
        if self.kinetic_energies is not None:
            self.kinetic_energies[0] = self.coords.kinetic_energy()
        self._legacy_layout = None
        self._ckpt = None
        self.trajectory_file = None
        self._flush_every = flush_every
        self._chunks = 0
        self._flushed_frames = 0
        if trajectory_file is not None:
            self._open_trajectory_file(trajectory_file)

    @property
    def _coordinate_target(self):
        return self._coords if self._active_coordinates is None else self._active_coordinates

    @property
    def coords(self):
        return self._coords

    @coords.setter
    def coords(self, value):
        if not isinstance(value, PropagationCoordinates):
            value = self._coords.with_coordinates(value)
            value.invalidate()
        if not self._coords.same_particle_layout(value):
            owner = getattr(getattr(self, 'force_function', None), '__self__', None)
            if (getattr(self, '_internals', None) is not None
                    or isinstance(getattr(self, 'step_predictor', None), RigidBodyStepPredictor)
                    or isinstance(getattr(self, 'force_function', None), RMSDBiasPotential)
                    or (isinstance(owner, PairwisePotential) and (owner.pairs is not None or owner.exclusions is not None)
                        and not self._coords.same_particle_layout(value, include_metadata=False))):
                raise ValueError('particle edits require rebuilding the fixed internal, rigid, bias or indexed-pair topology')
        self._coords = value
        self._atomic_structs = value.atomic_structures

    # Compatibility accessors; storage and broadcasting live in the structure.
    masses = property(lambda self: self._coordinate_target.masses)
    _mass = property(lambda self: self._coordinate_target.mass)
    velocities = property(lambda self: self._coordinate_target.velocities,
                          lambda self, v: setattr(self._coordinate_target, 'velocities', v))
    _prev_forces = property(lambda self: self._coordinate_target.forces,
                           lambda self, v: setattr(self._coordinate_target, 'forces', v))
    _n_dof = property(lambda self: self._coordinate_target.n_dof,
                     lambda self, v: setattr(self._coordinate_target, 'n_dof', v))

    #region trajectory files
    def _open_trajectory_file(self, path, resume=False, chunks=0, frames=0):
        from McUtils.Scaffolding import IndexedNumPyCheckpointer
        path = os.fspath(path)
        ckpt = IndexedNumPyCheckpointer(path)
        if not resume and os.path.exists(path):
            with ckpt:
                if len(list(ckpt.keys())) > 0:
                    raise ValueError(
                        "{} already holds a trajectory; continue it with `AIMDSimulator.restart` or remove it first".format(path)
                    )
        self._ckpt = ckpt
        self.trajectory_file = path
        self._chunks = chunks
        self._flushed_frames = frames

    @property
    def num_frames(self):
        """Frames recorded so far, in the file and in memory"""
        return self._flushed_frames + len(self.trajectory)

    def flush(self):
        """
        Writes the frames held in memory, and the state a restart needs, to the trajectory file in one
        append (a crash leaves the file as of the previous flush). Does nothing without a trajectory file.
        """
        if self._ckpt is None:
            return
        pending = len(self.trajectory)
        with self._ckpt as ck:
            if pending:
                prefix = 'frames/{:06d}/'.format(self._chunks)
                frames = PropagationCoordinates.stack(list(self.trajectory))
                for name, value in frames.to_checkpoint().items():
                    ck[prefix+'coordinates/'+name] = value
                if self.kinetic_energies is not None:
                    ck[prefix+'kinetic_energies'] = np.array(self.kinetic_energies)
                self._chunks += 1
                self._flushed_frames += pending
                self.trajectory.clear()
                if self.kinetic_energies is not None:
                    self.kinetic_energies.clear()
                if self.velocity_deque is not None:
                    self.velocity_deque.clear()
            ck['config'] = _pack_json(dict(
                format=3,
                masses=(None if not self.coords.is_homogeneous or self.coords.masses is None
                        else self.coords.masses.tolist()),
                legacy_layout=self._legacy_layout,
                has_velocities=self._has_velocities,
                atomic_structures=bool(self._atomic_structs),
                timestep=self.dt,
                sampling_rate=self.sampling_rate,
                track_kinetic_energy=self.kinetic_energies is not None,
                track_velocities=self.velocity_deque is not None,
                target_temperature=self.target_temperature,
                remove_rotation=bool(self._remove_rotation),
                recenter=bool(self._recenter_positions),
                thermostat=None if self.thermostat is None else self.thermostat.name,
                step_predictor=self.step_predictor.name
            ))
            for name, value in self.coords.to_checkpoint().items():
                ck['state/coordinates/'+name] = value
            predictor_state = {k: v for k, v in self.step_predictor.get_state().items()
                               if k not in self.step_predictor.history_fields}
            for name, value in predictor_state.items():
                ck['state/predictor/'+name] = np.asarray(value)
            if isinstance(self.force_function, RMSDBiasPotential) and self.force_function._histories is not None:
                ck['state/bias/history'] = self.force_function._histories
            ck['state/meta'] = _pack_json(dict(
                forces_valid=self._prev_forces is not None,
                predictor_keys=list(predictor_state),
                bias=None if not isinstance(self.force_function, RMSDBiasPotential) else dict(
                    k=self.force_function.k, height=self.force_function.height, width=self.force_function.width,
                    stride=self.force_function.stride, mass_weighted=self.force_function.mass_weighted,
                    masses=None if self.force_function.masses is None else self.force_function.masses.tolist(),
                    shared_history=self.force_function.shared_history,
                    pointer=self.force_function._history_pointer, full=self.force_function._full_history,
                    calls=self.force_function._call_count, version=self.force_function._history_version,
                    has_history=self.force_function._histories is not None),
                steps=self.steps,
                chunks=self._chunks,
                frames=self._flushed_frames,
                thermostat=None if self.thermostat is None else self.thermostat.get_state()
            ))

    def close(self):
        """Flushes (if there is a trajectory file)"""
        self.flush()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.flush()

    @classmethod
    def restart(cls, file, force_function, flush_every=100, **overrides):
        """
        Continues a simulation from the last flush of a trajectory file: same coordinates, velocities, step
        count, forces, and thermostat/predictor state, so with the same thermostat seed the remaining steps
        reproduce an uninterrupted run. The force function (and a thermostat, step predictor, `internals`
        that the original run used) can't be stored, so pass them again as keyword arguments.

        :param file: the trajectory file the original run streamed to
        :param force_function: the force callback
        :param overrides: constructor arguments to change
        """
        from McUtils.Scaffolding import IndexedNumPyCheckpointer
        ckpt = IndexedNumPyCheckpointer(os.fspath(file))
        with ckpt:
            keys = set(ckpt.keys())
            if 'state/meta' not in keys:
                raise ValueError("{} has no saved simulation state (was the simulator flushed?)".format(file))
            config = _unpack_json(ckpt['config'])
            meta = _unpack_json(ckpt['state/meta'])
            version = config.get('format', 1)
            if version not in (1, 2, 3):
                raise ValueError('unsupported trajectory checkpoint format')
            coordinate_state = None
            if version == 3:
                coordinate_state = PropagationCoordinates.from_checkpoint({
                    k[len('state/coordinates/'):]: np.array(ckpt[k]) for k in keys
                    if k.startswith('state/coordinates/')})
                coords, velocities, forces = coordinate_state, None, None
            else:
                coords = np.array(ckpt['state/coords'])
                velocities = np.array(ckpt['state/velocities']) if config.get('has_velocities', True) else None
                forces = np.array(ckpt['state/forces']) if meta.get('forces_valid', 'state/forces' in keys) else None
            bias_state = meta.get('bias')
            bias_history = np.array(ckpt['state/bias/history']) if bias_state is not None and bias_state['has_history'] else None
            predictor_state = {k.rsplit('/', 1)[-1]: np.array(ckpt[k]) for k in keys if k.startswith('state/predictor/')
                               and ('predictor_keys' not in meta or k.rsplit('/', 1)[-1] in meta['predictor_keys'])}
        opts = dict(
            atoms=None if coordinate_state is not None else config['masses'],
            coordinates=coords,
            force_function=force_function,
            atomic_structures=config['atomic_structures'],
            velocities=velocities,
            track_kinetic_energy=config['track_kinetic_energy'],
            track_velocities=config['track_velocities'],
            timestep=config['timestep'],
            sampling_rate=config['sampling_rate'],
            target_temperature=config['target_temperature'],
            remove_rotation=config['remove_rotation'],
            recenter=config.get('recenter', True)
        )
        opts.update(overrides)
        sim = cls(**opts)
        saved_thermostat = config['thermostat']
        if (saved_thermostat is None) != (sim.thermostat is None) or (
                saved_thermostat is not None and sim.thermostat.name != saved_thermostat):
            raise ValueError("the run used thermostat {!r}; pass the same one to `restart`".format(saved_thermostat))
        if sim.step_predictor.name != config['step_predictor']:
            raise ValueError("the run used step predictor {!r}; pass the same one to `restart`".format(config['step_predictor']))
        sim.trajectory.clear()  # the file already has these frames
        if sim.kinetic_energies is not None:
            sim.kinetic_energies.clear()
        if sim.velocity_deque is not None:
            sim.velocity_deque.clear()
        if bias_state is not None:
            if not isinstance(force_function, RMSDBiasPotential):
                raise ValueError("restart requires the same RMSDBiasPotential")
            for name in ('k', 'height', 'width', 'stride', 'mass_weighted', 'shared_history', 'masses'):
                if not np.array_equal(getattr(force_function, name), bias_state[name]):
                    raise ValueError(f"restart requires the same bias {name}")
            force_function.reset()
            if bias_history is not None:
                force_function.get_weights(coords)
            force_function._histories = bias_history
            force_function._history_pointer = bias_state['pointer']
            force_function._full_history = bias_state['full']
            force_function._call_count = bias_state['calls']
            force_function._history_version = bias_state['version']
            sim._prev_bias_version = force_function._history_version
        elif isinstance(force_function, RMSDBiasPotential):
            raise ValueError("the saved simulation did not record a bias state; resume with the original unbiased callback")
        sim.steps = meta['steps']
        if coordinate_state is not None:
            sim._coords = coordinate_state.copy()
        else:
            sim._prev_forces = forces
            history = {k: predictor_state[k] for k in sim.step_predictor.history_fields if k in predictor_state}
            if history:
                sim.coords.set_history(history)
        sim._legacy_layout = config.get('legacy_layout')
        if version < 3:
            sim._legacy_layout = dict(masses=config['masses'],
                                      atomic_structures=config['atomic_structures'])
            if config['step_predictor'] == 'brownian' and 'diffusion' in predictor_state:
                sim._legacy_layout['diffusion'] = predictor_state['diffusion'].tolist()
        if sim.thermostat is not None:
            sim.thermostat.set_state(meta['thermostat'] or {})
        sim.step_predictor.set_state({k: v for k, v in predictor_state.items()
                                      if k not in sim.step_predictor.history_fields})
        sim._flush_every = flush_every
        sim._open_trajectory_file(file, resume=True, chunks=meta['chunks'], frames=meta['frames'])
        return sim

    def _read_frames(self, name, pending):
        """Read aligned trajectory frames, preserving changing particle layouts."""
        frames, values = [], []
        if self._ckpt is not None and self._chunks > 0:
            with self._ckpt as ck:
                keys = set(ck.keys())
                config = _unpack_json(ck['config'])
                legacy = self._legacy_layout or config.get('legacy_layout') or config
                for i in range(self._chunks):
                    prefix = 'frames/{:06d}/'.format(i)
                    if name == 'kinetic_energies':
                        values.append(np.array(ck[prefix+name]))
                    elif prefix+'coordinates/layout' in keys:
                        data = {k[len(prefix+'coordinates/'):]: np.array(ck[k]) for k in keys
                                if k.startswith(prefix+'coordinates/')}
                        frames.extend(PropagationCoordinates.from_checkpoint(data).frames())
                    else:
                        data = {'coords': np.array(ck[prefix+'coords'])}
                        if prefix+'velocities' in keys:
                            data['velocities'] = np.array(ck[prefix+'velocities'])
                        frames.extend(PropagationCoordinates.from_checkpoint(data, legacy_layout=legacy).frames())
        if name == 'kinetic_energies':
            if pending:
                values.append(np.array(pending))
            return np.concatenate(values) if values else np.array([])
        if name == 'coords':
            frames.extend(pending)
        # Velocity data are already aligned in the coordinate snapshots; do
        # not infer particle layouts from a separate ragged list of arrays.
        elif name == 'velocities':
            frames.extend(self.trajectory)
        if not frames:
            raise ValueError('no trajectory frames were recorded')
        result = PropagationCoordinates.stack(frames)
        return result if name == 'coords' else result.velocities
    #endregion

    def _temperature(self, vels):
        boltzmann = UnitsData.convert('Kelvins', 'Hartrees', equivalences=('thermal',))
        return self._coordinate_target.temperature(vels, boltzmann)

    @classmethod
    def mode_energies_to_velocities(cls, modes, masses, energy_splits, inverse=None):

        masses = np.asanyarray(masses)
        e_part = np.asanyarray(energy_splits)
        smol = e_part.ndim == 1
        if smol: e_part = e_part[np.newaxis]

        # if not np.allclose(np.linalg.norm(modes, axis=0), np.ones(modes.shape[1])):  # i.e. came out of a generalized eigenvalue run
        #     modes = modes.reshape(-1, 3, modes.shape[1]) * np.sqrt(masses[:, np.newaxis, np.newaxis])
        #     modes = modes.reshape(-1, modes.shape[-1])

        if inverse is None:
            if not np.allclose(np.linalg.norm(modes, axis=0), np.ones(modes.shape[1])):
                raise ValueError("modes aren't normalized -> non-unitary transformation")
            inverse = modes.T

        tripmass = np.repeat(masses, 3).flatten()
        g = inverse.T @ np.diag(tripmass) @ inverse

        gv, Q = np.linalg.eigh(g)
        sorting = np.argsort(np.argmax(Q ** 2, axis=0))
        gv = gv[sorting]  # maximum similarity to OG vectors
        Q = Q[:, sorting]

        axes = (Q.T @ modes).reshape(modes.shape[0], -1, 3)
        v_part = np.sign(e_part) * np.sqrt(2 * np.abs(e_part)) # / gv[np.newaxis])
        vels = np.sum(
            axes[np.newaxis] *
                v_part[:, :, np.newaxis, np.newaxis],
            axis=1
        )

        return vels

    #TODO: add internal coordinate propagation following the Krimm paper using the B-matrix
    #      or not...maybe I just need a faster Jacobian?
    def get_forces(self, coords):
        if not isinstance(coords, PropagationCoordinates):
            shape = np.shape(coords)
            state = self._coordinate_target.at_coordinates(coords)
            return np.asarray(self.get_forces(state)).reshape(shape)
        callback = self.force_function.forces if isinstance(self.force_function, RMSDBiasPotential) else self.force_function
        return coords.evaluate_forces(callback, internals=self._internals,
            with_state=isinstance(getattr(callback, '__self__', None), PairwisePotential))

    def _recenter(self, coords):
        if not isinstance(coords, PropagationCoordinates):
            coords = self._coordinate_target.with_coordinates(coords)
        return coords.recentered() if self._recenter_positions else coords

    def _project_velocities(self, coords, velocities):
        if not isinstance(coords, PropagationCoordinates):
            coords = self._coordinate_target.with_coordinates(coords)
        return coords.project_velocities(velocities, recenter=self._recenter_positions,
                                        remove_rotation=self._remove_rotation)

    def step(self):
        bias = self.force_function if isinstance(self.force_function, RMSDBiasPotential) else None
        if bias is not None and self._prev_bias_version != bias._history_version:
            self.coords.invalidate()
            if self.step_predictor.history_fields:
                self.step_predictor.set_state({})

        def advance(chunk):
            self._active_coordinates = chunk
            try:
                if self.step_predictor.history_fields:
                    self.step_predictor.set_state(chunk.get_history())
                coords, velocities, forces = self.step_predictor.predict_step(
                    chunk, chunk.velocities, chunk.forces, sim=self)
                if not isinstance(coords, PropagationCoordinates):
                    coords = chunk.with_coordinates(coords)
                predicted = coords
                velocities = self._project_velocities(coords, velocities)
                self._active_coordinates = coords
                if self.thermostat is not None:
                    if np.any(np.asarray(coords.n_dof) <= 0):
                        raise ValueError('a thermostat requires positive degrees of freedom in every walker')
                    coords, velocities = self.thermostat.apply_thermostat(coords, velocities, sim=self)
                    if not isinstance(coords, PropagationCoordinates):
                        coords = predicted.with_coordinates(coords)
                    self._active_coordinates = coords
                coords, velocities = self.step_predictor.finalize_step(coords, velocities, sim=self)
                if not isinstance(coords, PropagationCoordinates):
                    coords = predicted.with_coordinates(coords)
                self._active_coordinates = coords
                velocities = self._project_velocities(coords, velocities)
                if coords is not predicted and (not predicted.same_particle_layout(coords) or not predicted.same_positions(coords)):
                    forces = self.get_forces(coords)
                    if self.step_predictor.history_fields:
                        self.step_predictor.set_state({})
                coords.velocities, coords.forces = velocities, forces
                if self.step_predictor.history_fields:
                    coords.set_history(self.step_predictor.get_state())
                return coords
            finally:
                self._active_coordinates = None

        self._coords = self.coords.map_chunks(advance)
        self.steps += 1
        if bias is not None:
            if not self.coords.is_homogeneous:
                raise ValueError('RMSD bias requires a fixed homogeneous particle layout')
            if bias.advance(self.coords.coords):
                self.coords.invalidate()
                if self.step_predictor.history_fields:
                    self.step_predictor.set_state({})
            self._prev_bias_version = bias._history_version
        return self.coords, self.velocities, self.coords.forces

    def _ke(self, _mass, v):
        return self._coordinate_target.kinetic_energy(v, mass=_mass)

    def propagate(self, num_steps=1):
        for _ in range(num_steps):
            self.step()
            if self.steps % self.sampling_rate == 0:
                snapshot = self.coords.snapshot(include_velocities=self.velocity_deque is not None)
                self.trajectory.append(snapshot)
                if self.kinetic_energies is not None:
                    self.kinetic_energies.append(self.coords.kinetic_energy())
                if self.velocity_deque is not None:
                    self.velocity_deque.append(snapshot.velocities)
                if self._ckpt is not None and len(self.trajectory) >= self._flush_every:
                    self.flush()
        return self.trajectory

    def build_interpolation(self, energy_function, interpolation_order=2,
                            equilibration_steps=None,
                            interpolator_class=None, eckart_embed=True, reference=None, **interpolator_options):

        traj = self._read_frames('coords', self.trajectory)
        if equilibration_steps is not None:
            traj = traj[equilibration_steps:]
        traj = traj.reshape((-1,) + traj.shape[-2:])

        vals = [energy_function(traj)]
        # Interpolate the physical PES: a trajectory-dependent bias cannot
        # supply derivatives of a single static energy function, and analysis
        # must not deposit new hills or mix histories across flattened walkers.
        physical_force_function = (
            self.force_function.force_function
            if isinstance(self.force_function, RMSDBiasPotential) else self.get_forces
        )

        # if clustering_criterion > ...:
        #     ...

        # TODO: add clustering radius + energy cutoff within disks

        if interpolation_order > 0:
            vals.append(-physical_force_function(traj))
        if interpolation_order > 1:
            cshape = (-1,) + traj.shape[-2:]
            npts = np.prod(traj.shape[-2:], dtype=int)
            grad = lambda x:-physical_force_function(x.reshape(cshape)).reshape(x.shape)
            hess_fun = FiniteDifferenceDerivative(grad, function_shape=(npts, npts))
            hess = np.moveaxis(
                hess_fun.derivatives(traj.reshape(-1, npts)).derivative_tensor([1])[0],
                1, 0
            )
            vals.append(hess)
        if interpolation_order > 2:
            raise ValueError("can only do order 2 interps for now because I am laaazy")

        if eckart_embed:
            if isinstance(reference, Molecule):
                ref = reference
            elif reference is None:
                ref_pos = np.argmin(vals[0])
                ref = Molecule(
                    ["H"] * len(self.masses),
                    traj[ref_pos],
                    masses=self.masses,
                )
            else:
                ref = Molecule(
                    ["H"] * len(self.masses),
                    reference,
                    masses=self.masses,
                )
            ref = ref.get_embedded_molecule(load_properties=False)

            # all_crds = []
            # all_ders = [[] for _ in range(interpolation_order)]

            rots, _, (pax_traj, _, pax_rots) = ref.get_embedding_data(traj)
            traj = pax_traj @ np.swapaxes(rots, -2, -1)

            if interpolation_order > 0:
                npts = np.prod(traj.shape[-2:], dtype=int)
                cshape = traj.shape[-2:]

                # new_derivs = [vals[1] @ pax_rots @ np.swapaxes(rots, -2, -1)]
                # raise Exception(new_derivs[0])
                new_derivs = PropertyManager._transform_derivatives(
                    [v.reshape((-1,) + (npts,)*(i+1)) for i,v in enumerate(vals[1:])],
                    rots @ pax_rots
                )
                vals = [vals[0]] + [v.reshape((-1,) + cshape*(i+1)) for i,v in enumerate(new_derivs)]


            # for crd_ders in zip(traj, *vals[1:]): #TODO: speed this up...
            #     c = crd_ders[0]
            #     mol = Molecule(
            #         ["H"] * len(self.masses),
            #         c,
            #         masses=self.masses,
            #         potential_derivatives=crd_ders[1:]
            #     ).get_embedded_molecule(ref, load_properties=False)
            #     all_crds.append(mol.coords)
            #     pes = mol.potential_derivatives
            #     for i, p in enumerate(pes):
            #         all_ders[i].append(p)

            # traj = np.array(all_crds)

        if interpolator_class is None:
            interpolator_class = RBFDInterpolator

        return interpolator_class(traj, *vals, **interpolator_options)

    def extract_trajectory(self, flatten=True, embed=None, extract_velocities=None):
        base = self._read_frames('coords', self.trajectory)
        if flatten:
            base = base.reshape_batch((-1,))
        if embed is None:
            embed = self._has_velocities and base.is_homogeneous and base.atomic_structures
        ref_struct = None
        if isinstance(embed, (np.ndarray, list, tuple)):
            ref_struct, embed = np.asarray(embed), True
        if extract_velocities is None:
            extract_velocities = self.velocity_deque is not None
        if extract_velocities and (self.velocity_deque is None or base.velocities is None):
            raise ValueError('velocity frames were not recorded')
        velocities = base.velocities if extract_velocities else None
        if embed:
            if not base.is_homogeneous or not base.atomic_structures or base.masses is None:
                raise ValueError('embedding requires a homogeneous Cartesian trajectory with physical masses')
            array = base.coords
            if ref_struct is None:
                candidates = array.reshape((-1,)+array.shape[-2:])
                if self.kinetic_energies is not None:
                    energy = self._read_frames('kinetic_energies', self.kinetic_energies).reshape(-1)
                    ref_struct = candidates[np.argmax(energy)]
                else:
                    ref_struct = candidates[0]
            mol = Molecule(['H']*base.n_particles, ref_struct, masses=base.masses)
            if extract_velocities:
                embedding = mol.get_embedding_data(array)
                coords = np.tensordot(nput.vec_tensordot(
                    embedding.coord_data.coords, embedding.rotations, shared=1, axes=[-1, 2]),
                    embedding.reference_data.axes, axes=[-1, 1])
                velocities = np.tensordot(nput.vec_tensordot(
                    np.reshape(velocities, coords.shape), embedding.rotations, shared=1, axes=[-1, 2]),
                    embedding.reference_data.axes, axes=[-1, 1]).reshape(array.shape)
                coords = coords.reshape(array.shape)
            else:
                coords = mol.embed_coords(array)
        else:
            coords = base
        return (coords, velocities) if extract_velocities else coords



class PairwisePotential:
    """Radial pair interactions on ``(..., n, dimension)`` coordinates.

    ``fun(r, **parameters)`` and its radial derivative are vectorized over
    pairs. A PotentialData name (e.g. ``'LennardJonesPotential'``) uses that
    record's analytic first derivative. Type parameters are mixed only by
    explicit rules; unordered pair overrides take precedence. An explicit
    pair list can select bonds, and exclusions remove nonbonded pairs.

    A finite cutoff uses McUtils' sparse BVH/Verlet search. ``switch_start``
    enables a C2 quintic energy switch, including its force contribution.
    Omitting it makes the cutoff hard. A box specifies fixed orthorhombic
    minimum-image boundaries and requires a finite cutoff.

    For compatibility, ``eval``/``__call__`` return the full incident pair
    energy at each particle. ``energy`` counts each pair once. ``forces``
    returns Cartesian forces, ready for AIMDSimulator. All units are supplied
    by the caller; use Bohr, Hartree and electron masses with atomic-time MD.
    """
    def __init__(self, fun, deriv=None, *, parameters=None, particle_types=None,
                 type_parameters=None, pair_parameters=None, mixing_rules=None,
                 pairs=None, exclusions=None, cutoff=None, switch_start=None,
                 skin=0., box=None):
        if isinstance(fun, str):
            fun = PotentialData[fun]
            if deriv is None:
                def deriv(r, **params):
                    return fun(r, deriv_order=1, **params)[1]
        self.fun = fun
        if deriv is None:
            deriv = fun.deriv() if hasattr(fun, 'deriv') else self.numerical_deriv(fun)
        if not callable(fun) or not callable(deriv):
            raise TypeError('potential and radial derivative must be callable')
        self.deriv = deriv
        self.parameters = {} if parameters is None else dict(parameters)
        self.particle_types = None if particle_types is None else tuple(particle_types)
        self.type_parameters = {} if type_parameters is None else {k: dict(v) for k, v in type_parameters.items()}
        self.mixing_rules = {} if mixing_rules is None else dict(mixing_rules)
        self.pair_parameters = {}
        for pair, values in ({} if pair_parameters is None else pair_parameters).items():
            if len(pair) != 2:
                raise ValueError('type-pair parameters require two labels')
            key = frozenset(pair)
            if key in self.pair_parameters:
                raise ValueError('duplicate unordered type-pair parameters')
            self.pair_parameters[key] = dict(values)
        if self.particle_types is not None:
            labels = list(dict.fromkeys(self.particle_types))
            self._labels = labels
            codes = {label: i for i, label in enumerate(labels)}
            self._type_codes = np.array([codes[label] for label in self.particle_types], dtype=int)
        self.pairs = self._index_pairs(pairs, 'pairs')
        self.exclusions = self._index_pairs(exclusions, 'exclusions')
        self.cutoff = None if cutoff is None else float(cutoff)
        if self.cutoff is not None and (not np.isfinite(self.cutoff) or self.cutoff <= 0):
            raise ValueError('cutoff must be finite and positive')
        self.switch_start = None if switch_start is None else float(switch_start)
        if self.switch_start is not None and (self.cutoff is None or not np.isfinite(self.switch_start)
                                              or not 0 <= self.switch_start < self.cutoff):
            raise ValueError('switch_start must satisfy 0 <= switch_start < cutoff')
        self.skin = float(skin)
        if not np.isfinite(self.skin) or self.skin < 0:
            raise ValueError('skin must be finite and nonnegative')
        self.box = None if box is None else np.array(box, dtype=float, copy=True)
        if box is not None and cutoff is None:
            raise ValueError('periodic interactions require a finite minimum-image cutoff')
        self._neighbors = []
        self._neighbor_config = None
        self._all_pairs = None

    @staticmethod
    def _index_pairs(pairs, name):
        if pairs is None:
            return None
        pairs = np.asarray(pairs)
        if pairs.size == 0:
            return np.empty((0, 2), dtype=int)
        if pairs.ndim != 2 or pairs.shape[1] != 2 or not np.issubdtype(pairs.dtype, np.integer):
            raise ValueError(name + ' must be an integer (n, 2) array')
        pairs = np.sort(pairs, axis=1)
        if np.any(pairs < 0) or np.any(pairs[:, 0] == pairs[:, 1]) or len(np.unique(pairs, axis=0)) != len(pairs):
            raise ValueError(name + ' must contain unique nonnegative pairs of distinct indices')
        return pairs.copy()

    @classmethod
    def numerical_deriv(cls, fun, step_size=.01):
        @functools.wraps(fun)
        def deriv(dists, **parameters):
            return (fun(dists + step_size, **parameters) - fun(dists - step_size, **parameters)) / (2 * step_size)
        return deriv

    def _parameters_for(self, a, b):
        result = dict(self.parameters)
        override = self.pair_parameters.get(frozenset((a, b)), {})
        left, right = self.type_parameters.get(a, {}), self.type_parameters.get(b, {})
        for name in (left.keys() | right.keys()) - override.keys():
            x, y = left.get(name, result.get(name)), right.get(name, result.get(name))
            if x is None or y is None:
                raise ValueError('missing type parameter {!r} for {!r}, {!r}'.format(name, a, b))
            if a == b:
                value = x
            else:
                rule = self.mixing_rules.get(name)
                if rule == 'arithmetic':
                    value = (x + y) / 2
                elif rule == 'geometric':
                    if x < 0 or y < 0:
                        raise ValueError('geometric mixing requires nonnegative parameters')
                    value = np.sqrt(x) * np.sqrt(y)
                elif callable(rule):
                    value = rule(x, y)
                else:
                    raise ValueError('an explicit mixing rule or pair override is required for ' + name)
            result[name] = value
        result.update(override)
        return result

    def _parameter_groups(self, pairs, particle_types=None):
        types = self.particle_types if particle_types is None else tuple(particle_types)
        if types is None:
            if self.type_parameters or self.pair_parameters:
                raise ValueError('type parameters require particle_types on the potential or coordinate structure')
            yield np.arange(len(pairs)), self.parameters
        else:
            if particle_types is None:
                labels, type_codes = self._labels, self._type_codes
            else:
                labels = list(dict.fromkeys(types))
                lookup = {label: i for i, label in enumerate(labels)}
                type_codes = np.array([lookup[label] for label in types])
            codes = np.sort(type_codes[pairs], axis=1)
            unique, inverse = np.unique(codes, axis=0, return_inverse=True)
            for group, (a, b) in enumerate(unique):
                yield np.flatnonzero(inverse == group), self._parameters_for(labels[a], labels[b])

    def _geometry(self, coords, walker, nwalkers):
        n = len(coords)
        for pairs in (self.pairs, self.exclusions):
            if pairs is not None and pairs.size and pairs.max() >= n:
                raise ValueError('pair index exceeds the number of particles')
        if self.cutoff is not None and self.pairs is None:
            config = (nwalkers, n, coords.shape[1], self.cutoff, self.skin,
                      None if self.box is None else tuple(np.ravel(self.box)))
            if self._neighbor_config != config:
                self._neighbors = [nput.NeighborList(self.cutoff, skin=self.skin, box=self.box) for _ in range(nwalkers)]
                self._neighbor_config = config
            pairs, diffs, distances = self._neighbors[walker].geometry(coords)
        else:
            if self.pairs is not None:
                pairs = self.pairs
            else:
                if self._all_pairs is None or self._all_pairs[0] != n:
                    self._all_pairs = n, np.stack(np.triu_indices(n, 1), axis=-1)
                pairs = self._all_pairs[1]
            diffs = coords[pairs[:, 0]] - coords[pairs[:, 1]]
            if self.box is not None:
                box = np.asarray(self.box, dtype=float)
                if box.ndim == 0:
                    box = np.full(coords.shape[1], float(box))
                if box.shape != (coords.shape[1],) or not np.all(np.isfinite(box)) or np.any(box <= 0):
                    raise ValueError('box must be positive orthorhombic lengths')
                if self.cutoff > box.min() / 2:
                    raise ValueError('minimum-image cutoff must not exceed half the shortest box length')
                diffs -= box * np.rint(diffs / box)
            distances = np.linalg.norm(diffs, axis=-1)
            if self.cutoff is not None:
                keep = distances < self.cutoff
                pairs, diffs, distances = pairs[keep], diffs[keep], distances[keep]
        if self.exclusions is not None and len(self.exclusions) and len(pairs):
            excluded = self.exclusions[:, 0].astype(np.int64) * n + self.exclusions[:, 1]
            keep = ~np.isin(pairs[:, 0].astype(np.int64) * n + pairs[:, 1], excluded)
            pairs, diffs, distances = pairs[keep], diffs[keep], distances[keep]
        if np.any(distances == 0):
            raise ValueError('interacting particles must not coincide')
        return pairs, diffs, distances

    @staticmethod
    def _values(values, shape):
        values = np.broadcast_to(np.asarray(values, dtype=float), shape)
        if not np.all(np.isfinite(values)):
            raise ValueError('pair energies and derivatives must be finite')
        return values

    def _evaluate(self, coords, with_forces=False):
        particle_types = None
        if isinstance(coords, PropagationCoordinates):
            particle_types = coords.particle_types
            if particle_types is None and self.particle_types is None:
                particle_types = coords.atoms
            coords = coords.coords
        coords = np.asarray(coords, dtype=float)
        if coords.ndim < 2 or coords.shape[-1] == 0 or not np.all(np.isfinite(coords)):
            raise ValueError('coordinates must have finite (..., n, dimension) shape')
        n, dimension = coords.shape[-2:]
        types = self.particle_types if particle_types is None else particle_types
        if types is not None and len(types) != n:
            raise ValueError('particle_types must have one label per particle')
        batch = coords.shape[:-2]
        nwalkers = int(np.prod(batch)) if batch else 1
        flat = coords.reshape((nwalkers, n, dimension))
        energies = np.zeros((nwalkers, n))
        forces = np.zeros_like(flat) if with_forces else None
        for walker, current in enumerate(flat):
            pairs, diffs, distances = self._geometry(current, walker, nwalkers)
            if not len(pairs):
                continue
            for indices, parameters in self._parameter_groups(pairs, particle_types):
                r = distances[indices]
                values = self._values(self.fun(r, **parameters), r.shape)
                derivative = self._values(self.deriv(r, **parameters), r.shape) if with_forces else None
                if self.switch_start is not None:
                    width = self.cutoff - self.switch_start
                    t = np.clip((r - self.switch_start) / width, 0., 1.)
                    switch = 1 - 10*t**3 + 15*t**4 - 6*t**5
                    ds = (-30*t**2 + 60*t**3 - 30*t**4) / width
                    if with_forces:
                        derivative = derivative * switch + values * ds
                    values = values * switch
                i, j = pairs[indices].T
                np.add.at(energies[walker], i, values)
                np.add.at(energies[walker], j, values)
                if with_forces:
                    pair_force = -derivative[:, None] * diffs[indices] / r[:, None]
                    np.add.at(forces[walker], i, pair_force)
                    np.add.at(forces[walker], j, -pair_force)
        return energies.reshape(batch + (n,)), None if forces is None else forces.reshape(coords.shape)

    def eval(self, coords):
        if isinstance(coords, PropagationCoordinates) and not coords.is_homogeneous:
            return coords.map_values(self.eval)
        return self._evaluate(coords)[0]

    def energy(self, coords):
        if isinstance(coords, PropagationCoordinates) and not coords.is_homogeneous:
            return coords.map_values(self.energy)
        return np.sum(self.eval(coords), axis=-1) / 2

    def forces(self, coords):
        if isinstance(coords, PropagationCoordinates) and not coords.is_homogeneous:
            return coords.map_values(self.forces)
        return self._evaluate(coords, with_forces=True)[1]

    def energy_and_forces(self, coords):
        if isinstance(coords, PropagationCoordinates) and not coords.is_homogeneous:
            return self.energy(coords), self.forces(coords)
        energies, forces = self._evaluate(coords, with_forces=True)
        return np.sum(energies, axis=-1) / 2, forces

    def evaluate(self, coords, order=None):
        if order is None:
            return self.energy(coords)
        if order == 0:
            return [self.energy(coords)]
        if order == 1:
            energy, forces = self.energy_and_forces(coords)
            if isinstance(forces, tuple):
                return [energy, tuple(-f for f in forces)]
            return [energy, -forces]
        raise NotImplementedError('Cartesian pair-potential derivatives support orders 0 and 1')

    def __call__(self, coords):
        return self.eval(coords)


class CoarseGrainedMapping:
    """One coupled system of point beads and rigid reference fragments.

    groups partition the source atoms. rigid is a bool or one Boolean per group.
    A bead group collapses to one site with summed mass. A rigid group retains
    its reference interaction sites and rotational inertia. Numeric masses use
    electron masses; coordinates use unwrapped Bohr coordinates with AIMD.
    Generic frame fitting, wrench/velocity mechanics and rotation live in
    McUtils.Numputils; this class owns the molecular grouping and site layout.
    """
    def __init__(self, groups, masses, *, reference_coordinates=None, rigid=None):
        self.atom_masses = np.array(masses, dtype=float, copy=True)
        if (self.atom_masses.ndim != 1 or not len(self.atom_masses)
                or not np.all(np.isfinite(self.atom_masses)) or np.any(self.atom_masses <= 0)):
            raise ValueError('atom masses must be a nonempty positive finite vector')
        parsed = []
        for group in groups:
            indices = np.asarray(group)
            if indices.ndim != 1 or not len(indices) or not np.issubdtype(indices.dtype, np.integer):
                raise ValueError('each group must be a nonempty sequence of integer atom indices')
            parsed.append(indices.copy())
        if not parsed or not np.array_equal(np.sort(np.concatenate(parsed)), np.arange(len(self.atom_masses))):
            raise ValueError('groups must partition all atoms exactly once')
        self.groups = tuple(parsed)
        self.masses = np.array([self.atom_masses[g].sum() for g in self.groups])
        self.rigid_groups = self._rigidity(rigid, reference_coordinates is not None)
        self._atom_groups = np.empty(len(self.atom_masses), dtype=int)
        kept = np.zeros(len(self.atom_masses), dtype=bool)
        for bead, group in enumerate(self.groups):
            self._atom_groups[group] = bead
            kept[group if self.rigid_groups[bead] else [group.min()]] = True
        self._retained_indices = np.flatnonzero(kept)
        source_to_site = np.full(len(kept), -1, dtype=int)
        source_to_site[kept] = np.arange(kept.sum())
        self.site_groups = tuple(source_to_site[g] if self.rigid_groups[b]
                                 else np.array([source_to_site[g.min()]]) for b, g in enumerate(self.groups))
        self.site_masses = np.zeros(kept.sum())
        self.site_sources = self._retained_indices.copy()  # -1 marks a collapsed bead.
        self._site_groups = np.empty(kept.sum(), dtype=int)
        for bead, (group, sites) in enumerate(zip(self.groups, self.site_groups)):
            self.site_masses[sites] = self.atom_masses[group] if self.rigid_groups[bead] else self.masses[bead]
            self._site_groups[sites] = bead
            if not self.rigid_groups[bead]:
                self.site_sources[sites] = -1
        self.reference_coordinates = None
        self.body_coordinates = np.zeros((len(self.atom_masses), 3))
        self.moments = np.zeros((len(self.groups), 3))
        if reference_coordinates is not None:
            reference = np.asarray(reference_coordinates, dtype=float)
            if reference.shape != (len(self.atom_masses), 3) or not np.all(np.isfinite(reference)):
                raise ValueError('reference_coordinates must describe one finite source configuration')
            self.reference_coordinates = reference.copy()
            for bead, group in enumerate(self.groups):
                if self.rigid_groups[bead]:
                    self.moments[bead], frame = nput.rigid_body_frame(reference[group], self.atom_masses[group])
                    self.body_coordinates[group] = frame.coords
        self.rotational_dofs = np.count_nonzero(self.moments, axis=-1)

    def _rigidity(self, rigid, default):
        flags = np.asarray(default if rigid is None else rigid)
        if flags.dtype != np.dtype(bool):
            raise ValueError('rigid must be a bool or one Boolean flag per group')
        if flags.ndim == 0:
            return np.full(len(self.groups), bool(flags), dtype=bool)
        if flags.shape != (len(self.groups),):
            raise ValueError('rigid must have one Boolean flag per group')
        return flags.copy()

    @classmethod
    def from_molecule(cls, molecule, groups=None, *, rigid=False):
        """Use fragments or explicit groups; rigid can select groups individually."""
        flags = np.asarray(rigid)
        if flags.dtype != np.dtype(bool):
            raise ValueError('rigid must be a bool or one Boolean flag per group')
        return cls(molecule.fragment_indices if groups is None else groups, molecule.atomic_masses,
                   reference_coordinates=molecule.coords if np.any(flags) else None, rigid=flags)

    def _atomic_array(self, values):
        values = np.asarray(values, dtype=float)
        if (values.ndim < 2 or values.shape[-1] != 3
                or values.shape[-2] not in (len(self.atom_masses), len(self.site_masses))
                or not np.all(np.isfinite(values))):
            raise ValueError('arrays must have finite (..., source atoms or simulation sites, 3) shape')
        return values

    def _layout(self, values):
        if values.shape[-2] == len(self.atom_masses):
            return self.groups, self.atom_masses
        return self.site_groups, self.site_masses

    def _paired_arrays(self, coordinates, values):
        coordinates, values = self._atomic_array(coordinates), self._atomic_array(values)
        if coordinates.shape[-2:] != values.shape[-2:]:
            raise ValueError('coordinates and vectors must use the same site representation')
        return np.broadcast_arrays(coordinates, values)

    def _bead_array(self, values, name):
        values = np.asarray(values, dtype=float)
        if values.ndim < 2 or values.shape[-2:] != (len(self.groups), 3) or not np.all(np.isfinite(values)):
            raise ValueError(name + ' must have finite (..., ngroups, 3) shape')
        return values

    def _require_reference(self):
        if np.any(self.rigid_groups) and self.reference_coordinates is None:
            raise ValueError('rigid groups require reference_coordinates or from_molecule(..., rigid=...)')

    def to_simulation(self, values):
        """Reduce source positions/velocities to retained rigid sites and point beads.

        Simulation sites follow retained source-index order. site_groups maps
        each user group to those indices; site_sources is -1 for a collapsed bead.
        Already-reduced arrays are accepted. This linear map is not a force map.
        """
        values = self._atomic_array(values)
        if values.shape[-2] != len(self.atom_masses):
            return values.copy()
        result = values[..., self._retained_indices, :].copy()
        for bead, group in enumerate(self.groups):
            if not self.rigid_groups[bead]:
                result[..., self.site_groups[bead][0], :] = nput.center_of_mass(values[..., group, :], self.atom_masses[group])
        return result

    def map_positions(self, coordinates):
        """Centers in group order, from source coordinates or simulation sites."""
        coordinates = self._atomic_array(coordinates)
        groups, masses = self._layout(coordinates)
        if all(len(g) == 1 for g in groups):
            return coordinates[..., [g[0] for g in groups], :]
        return np.stack([nput.center_of_mass(coordinates[..., g, :], masses[g]) for g in groups], axis=-2)

    def map_velocities(self, velocities):
        return self.map_positions(velocities)

    def map_forces(self, forces):
        forces = self._atomic_array(forces)
        groups, _ = self._layout(forces)
        return np.stack([forces[..., g, :].sum(axis=-2) for g in groups], axis=-2)

    def pullback_forces(self, bead_forces, *, representation='source'):
        """COM-Jacobian transpose; choose source atoms or reduced simulation sites."""
        forces = self._bead_array(bead_forces, 'forces')
        if representation == 'source':
            group_ids, masses = self._atom_groups, self.atom_masses
        elif representation == 'simulation':
            group_ids, masses = self._site_groups, self.site_masses
        else:
            raise ValueError('representation must be source or simulation')
        return forces[..., group_ids, :]*(masses/self.masses[group_ids])[:, None]

    def map_orientations(self, coordinates, *, check=True):
        """Body-to-lab rotations in group order; point beads have identity orientation."""
        self._require_reference()
        coordinates = self._atomic_array(coordinates)
        groups, masses = self._layout(coordinates)
        rotations = []
        for bead, (source, current) in enumerate(zip(self.groups, groups)):
            if self.rigid_groups[bead]:
                rotation = nput.rigid_body_orientations(self.body_coordinates[source], coordinates[..., current, :],
                                                       masses[current], moments=self.moments[bead], check=check)
            else:
                rotation = np.broadcast_to(np.eye(3), coordinates.shape[:-2]+(3, 3))
            rotations.append(rotation)
        return np.stack(rotations, axis=-3)

    def reconstruct_positions(self, centers, orientations):
        """Reconstruct simulation sites: fixed shapes for rigid groups, one site per bead."""
        self._require_reference()
        centers = self._bead_array(centers, 'centers')
        rotations = np.asarray(orientations, dtype=float)
        if rotations.ndim < 3 or rotations.shape[-3:] != (len(self.groups), 3, 3):
            raise ValueError('orientations must have (..., ngroups, 3, 3) shape')
        shape = np.broadcast_shapes(centers.shape[:-2], rotations.shape[:-3])
        result = np.zeros(shape+(len(self.site_masses), 3))
        for bead, (group, sites) in enumerate(zip(self.groups, self.site_groups)):
            body = self.body_coordinates[group] if self.rigid_groups[bead] else np.zeros((1, 3))
            result[..., sites, :] = nput.rigid_body_coordinates(body, centers[..., bead, :], rotations[..., bead, :, :])
        return result

    def map_wrenches(self, coordinates, forces):
        coordinates, forces = self._paired_arrays(coordinates, forces)
        groups, masses = self._layout(coordinates)
        net, torques = [], []
        for bead, group in enumerate(groups):
            if self.rigid_groups[bead]:
                force, torque = nput.rigid_body_wrench(coordinates[..., group, :], forces[..., group, :], masses[group])
            else:
                force = forces[..., group, :].sum(axis=-2)
                torque = np.zeros_like(force)
            net.append(force)
            torques.append(torque)
        return np.stack(net, axis=-2), np.stack(torques, axis=-2)

    def map_angular_velocities(self, coordinates, velocities=None, *, angular_momenta=None):
        """Lab angular velocities of rigid groups; beads have no rotational state."""
        coordinates = self._atomic_array(coordinates)
        if (velocities is None) == (angular_momenta is None):
            raise ValueError('provide exactly one of velocities or angular_momenta')
        if velocities is not None:
            coordinates, velocities = self._paired_arrays(coordinates, velocities)
            shape = coordinates.shape[:-2]
        else:
            angular_momenta = self._bead_array(angular_momenta, 'angular momenta')
            shape = np.broadcast_shapes(coordinates.shape[:-2], angular_momenta.shape[:-2])
        groups, masses = self._layout(coordinates)
        result = []
        for bead, group in enumerate(groups):
            if self.rigid_groups[bead]:
                value = nput.rigid_body_angular_velocity(
                    coordinates[..., group, :], None if velocities is None else velocities[..., group, :], masses[group],
                    angular_momentum=None if angular_momenta is None else angular_momenta[..., bead, :])
            else:
                value = np.zeros(shape+(3,))
            result.append(value)
        return np.stack(result, axis=-2)

    def reconstruct_velocities(self, coordinates, linear_velocities, angular_velocities):
        coordinates = self._atomic_array(coordinates)
        linear, angular = self._bead_array(linear_velocities, 'linear velocities'), self._bead_array(angular_velocities, 'angular velocities')
        shape = np.broadcast_shapes(coordinates.shape[:-2], linear.shape[:-2], angular.shape[:-2])
        groups, masses = self._layout(coordinates)
        result = np.zeros(shape+coordinates.shape[-2:])
        for bead, group in enumerate(groups):
            if self.rigid_groups[bead]:
                result[..., group, :] = nput.rigid_body_velocities(coordinates[..., group, :], linear[..., bead, :],
                                                                 angular[..., bead, :], masses[group])
            else:
                result[..., group, :] = linear[..., bead, None, :]
        return result

    def project_velocities(self, coordinates, velocities):
        coordinates, velocities = self._paired_arrays(coordinates, velocities)
        groups, masses = self._layout(coordinates)
        result = np.empty_like(velocities)
        for bead, group in enumerate(groups):
            if self.rigid_groups[bead]:
                result[..., group, :] = nput.rigid_body_velocity_projection(coordinates[..., group, :], velocities[..., group, :], masses[group])
            else:
                result[..., group, :] = nput.center_of_mass(velocities[..., group, :], masses[group])[..., None, :]
        return result

    def pullback_wrenches(self, coordinates, forces, torques):
        self.map_orientations(coordinates)
        coordinates = self._atomic_array(coordinates)
        forces, torques = self._bead_array(forces, 'forces'), self._bead_array(torques, 'torques')
        groups, masses = self._layout(coordinates)
        shape = np.broadcast_shapes(coordinates.shape[:-2], forces.shape[:-2], torques.shape[:-2])
        result = np.zeros(shape+coordinates.shape[-2:])
        for bead, group in enumerate(groups):
            if self.rigid_groups[bead]:
                result[..., group, :] = nput.rigid_body_force_distribution(coordinates[..., group, :], forces[..., bead, :],
                                                                          torques[..., bead, :], masses[group])
            else:
                if np.any(np.linalg.norm(torques[..., bead, :], axis=-1) > 1.e-10):
                    raise ValueError('torque acts about an unobservable point-bead axis')
                result[..., group, :] = forces[..., bead, None, :]*(masses[group]/self.masses[bead])[:, None]
        return result

    def setup_AIMD(self, coordinates, force_function=None, *, velocities=0., rigid=None,
                   angular_velocities=None, body_force_function=None, site_force_function=None, **options):
        """Simulate beads and rigid fragments together with one force evaluation.

        Center-force callbacks see all groups in group order. Body callbacks
        receive centers and orientations and return lab forces/torques; bead
        torques must vanish. Site callbacks see reduced simulation sites.
        Stored frames use those sites, not discarded microscopic bead atoms.
        """
        if sum(f is not None for f in (force_function, body_force_function, site_force_function)) != 1:
            raise ValueError('provide exactly one bead, body-wrench, or site force callback')
        coordinates = self._atomic_array(coordinates)
        flags = self.rigid_groups if rigid is None else self._rigidity(rigid, False)
        mapping = self
        if not np.array_equal(flags, self.rigid_groups) or (np.any(flags) and self.reference_coordinates is None):
            reference = self.reference_coordinates
            if np.any(flags) and reference is None:
                if coordinates.shape[-2] != len(self.atom_masses):
                    raise ValueError('source coordinates are needed to define the rigid reference')
                reference = coordinates.reshape((-1, len(self.atom_masses), 3))[0]
            mapping = type(self)(self.groups, self.atom_masses, reference_coordinates=reference, rigid=flags)
        active_rigid = bool(np.any(mapping.rigid_groups))
        if active_rigid and options.get('internals') is not None:
            raise ValueError('rigid-body dynamics requires Cartesian coordinates (internals=None)')
        sites = mapping.to_simulation(coordinates)
        mapping.map_orientations(sites)
        if np.isscalar(velocities):
            site_velocities = np.full_like(sites, velocities)
        else:
            site_velocities = mapping.to_simulation(velocities)
        if angular_velocities is not None:
            if not active_rigid:
                raise ValueError('angular velocities require at least one rigid group')
            site_velocities = mapping.reconstruct_velocities(sites, mapping.map_velocities(site_velocities), angular_velocities)
        direct_bead_callback = (not active_rigid and force_function is not None
                                and np.array_equal(mapping._site_groups, np.arange(len(mapping.groups))))
        if isinstance(force_function, RMSDBiasPotential) and not direct_bead_callback:
            raise ValueError('use site_force_function for rigid or reordered RMSDBiasPotential scheduling')
        if site_force_function is not None:
            callback = site_force_function
        elif direct_bead_callback:
            callback = force_function
        else:
            def callback(current_sites):
                centers = mapping.map_positions(current_sites)
                if body_force_function is not None:
                    forces, torques = body_force_function(centers, mapping.map_orientations(current_sites))
                    return mapping.pullback_wrenches(current_sites, forces, torques)
                return mapping.pullback_forces(force_function(centers), representation='simulation')
        if active_rigid:
            if 'step_predictor' in options:
                raise ValueError('mixed/rigid setup selects the rigid-body step predictor')
            options['step_predictor'] = RigidBodyStepPredictor(mapping)
        return AIMDSimulator(mapping.site_masses, sites, callback, velocities=site_velocities, **options)


class RigidBodyStepPredictor(MDStepPredictor):
    """Adapter for coupled rigid fragments and point beads in AIMDSimulator.

    McUtils.Numputils owns the generic rotation and rigid-body mechanics.
    All group translations and rigid rotations share one force evaluation per
    kick, permitting bead-body interactions and momentum/torque exchange.
    """
    name = 'rigid-body'

    def __init__(self, mapping):
        super().__init__()
        mapping._require_reference()
        self.mapping = mapping

    def initialize_simulation(self, sim):
        if sim._internals is not None or not sim._atomic_structs:
            raise ValueError('rigid-body dynamics requires Cartesian atomic structures')
        if sim._remove_rotation:
            raise ValueError('remove_rotation is not supported for rigid-body dynamics')
        if not np.array_equal(sim.masses, self.mapping.site_masses):
            raise ValueError('coarse mapping site masses must match simulator masses')
        self.mapping.map_orientations(sim.coords)
        original = np.broadcast_to(np.asarray(sim.velocities, dtype=float), sim.coords.shape)
        projected = self.mapping.project_velocities(sim.coords, original)
        if sim._recenter_positions:
            projected -= nput.center_of_mass(projected, sim.masses)[..., None, :]
        # Preserve an already-valid stored velocity exactly on restart.
        scale = max(float(np.max(np.abs(original))), np.finfo(float).tiny)
        sim.velocities = original.copy() if np.max(np.abs(projected-original)) <= 256*np.finfo(float).eps*scale else projected
        dofs = 3*len(self.mapping.groups) + int(self.mapping.rotational_dofs.sum())
        dofs -= 3 if sim._recenter_positions else 0
        if dofs <= 0 and sim.thermostat is not None:
            raise ValueError('a thermostat requires at least one unconstrained degree of freedom')
        sim._n_dof = max(dofs, 1)
        if sim.velocity_deque is not None:
            sim.velocity_deque[0] = sim.velocities
        if sim.kinetic_energies is not None:
            sim.kinetic_energies[0] = sim._ke(sim._mass, sim.velocities)

    def finalize_step(self, positions, velocities, sim=None):
        if sim.thermostat is not None:
            # Gaussian atom kicks must be projected back onto rigid velocities.
            self.mapping.map_orientations(positions)
            velocities = self.mapping.project_velocities(positions, velocities)
            if sim._recenter_positions:
                velocities -= nput.center_of_mass(velocities, sim.masses)[..., None, :]
        return positions, velocities

    def get_state(self):
        membership = np.empty(len(self.mapping.atom_masses), dtype=np.int64)
        for bead, group in enumerate(self.mapping.groups):
            membership[group] = bead
        return dict(rigid_membership=membership,
                    rigid_order=np.concatenate(self.mapping.groups),
                    rigid_flags=self.mapping.rigid_groups,
                    rigid_masses=self.mapping.atom_masses,
                    rigid_reference=self.mapping.reference_coordinates,
                    simulation_masses=self.mapping.site_masses,
                    simulation_sources=self.mapping.site_sources)

    def set_state(self, state):
        expected = self.get_state()
        if set(state) != set(expected) or any(not np.array_equal(state[key], value) for key, value in expected.items()):
            raise ValueError('restart requires the same rigid groups, masses and reference geometry')

    def predict_step(self, positions, velocities, forces, sim=None):
        mapping = self.mapping
        centers = mapping.map_positions(positions)
        rotations = mapping.map_orientations(positions)
        linear = mapping.map_velocities(velocities)
        _, angular = mapping.map_wrenches(positions, mapping.site_masses[:, None] * velocities)
        if forces is None:
            forces = sim.get_forces(positions)
        net_force, torque = mapping.map_wrenches(positions, forces)
        dt = float(sim.dt)
        if not np.isfinite(dt) or dt == 0:
            raise ValueError('rigid-body timestep must be finite and nonzero')
        linear = linear + (dt/2) * net_force / mapping.masses[:, None]
        angular = angular + (dt/2) * torque
        centers = centers + dt*linear
        rotations = nput.rigid_body_free_rotation(rotations, angular, mapping.moments, dt)
        new_positions = sim._recenter(mapping.reconstruct_positions(centers, rotations))
        new_forces = sim.get_forces(new_positions)
        net_force, torque = mapping.map_wrenches(new_positions, new_forces)
        linear = linear + (dt/2) * net_force / mapping.masses[:, None]
        angular = angular + (dt/2) * torque
        omega = mapping.map_angular_velocities(new_positions, angular_momenta=angular)
        new_velocities = mapping.reconstruct_velocities(new_positions, linear, omega)
        return new_positions, new_velocities, new_forces
