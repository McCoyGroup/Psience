"""Aligned particle data and compatible batches for molecular propagation."""
import json
import numpy as np
from McUtils.Data import AtomData, UnitsData
import McUtils.Numputils as nput

__all__ = ['PropagationCoordinates']


def _pack_json(value):
    return np.frombuffer(json.dumps(value).encode('utf-8'), dtype=np.uint8).copy()


def _unpack_json(value):
    return json.loads(np.asarray(value, dtype=np.uint8).tobytes().decode('utf-8'))


class PropagationCoordinates(np.lib.mixins.NDArrayOperatorsMixin):
    """Coordinates and aligned particle data, dense unless layouts differ.

    A homogeneous instance owns one ordinary coordinate array. Heterogeneous
    instances group complete walkers with identical atom/type/mass/diffusion
    layouts into homogeneous ``chunks``. ``walker_indices`` maps each chunk
    back to the original batch order. No padded particles or object arrays are
    exposed to force callbacks. Particle edits return a new validated instance.

    Atom symbols, masses, types and diffusion are shared within a chunk;
    velocities, forces, identities and predictor history follow each walker.
    A homogeneous object converts to ndarray for existing analysis code;
    heterogeneous objects require explicit chunk or walker selection.
    """
    _metadata_names = ('atoms', 'masses', 'particle_types', 'diffusion')

    def __init__(self, coords, *, atoms=None, masses=None, particle_types=None,
                 diffusion=None, velocities=None, atomic_structures=None):
        array = np.array(coords, dtype=float, copy=True)
        if array.ndim == 0 or not np.all(np.isfinite(array)):
            raise ValueError('coordinates must be finite arrays')
        if atoms is not None:
            values = np.asarray(atoms)
            if values.ndim != 1:
                raise ValueError('atoms must be a particle vector')
            if np.issubdtype(values.dtype, np.number):
                if masses is not None:
                    raise ValueError('provide numeric masses once, not as both atoms and masses')
                masses, atoms = values.astype(float), None
            else:
                atoms = tuple(values.tolist())
                if masses is None:
                    masses = [AtomData[a, 'Mass']*UnitsData.convert('AtomicMassUnits', 'ElectronMass') for a in atoms]
        if array.ndim == 1:
            array = array[None]
        if atomic_structures is None:
            atomic_structures = (array.ndim >= 2 and array.shape[-1] == 3
                                 and (masses is None or array.shape[-2] == len(masses)))
        self.atomic_structures = bool(atomic_structures)
        if self.atomic_structures:
            if array.ndim < 2 or array.shape[-1] != 3:
                raise ValueError('Cartesian coordinates need (..., particles, 3) shape')
            if array.ndim == 2:
                array = array[None]
            self.batch_shape, n = array.shape[:-2], array.shape[-2]
        else:
            self.batch_shape, n = array.shape[:-1], array.shape[-1]
        if not self.batch_shape or any(d <= 0 for d in self.batch_shape):
            raise ValueError('at least one walker is required')
        self._array, self._children = array, None
        self._metadata = {}
        for name, value in zip(self._metadata_names, (atoms, masses, particle_types, diffusion)):
            if value is None:
                self._metadata[name] = None
                continue
            dtype = float if name in ('masses', 'diffusion') else None
            value = np.asarray(value, dtype=dtype)
            if name == 'diffusion' and value.ndim == 0:
                value = np.full(n, float(value))
            if value.shape != (n,):
                raise ValueError(f'{name} must have one entry per particle')
            if name in ('masses', 'diffusion') and (
                    not np.all(np.isfinite(value)) or np.any(value <= 0 if name == 'masses' else value < 0)):
                raise ValueError(f'{name} must be finite and {"positive" if name == "masses" else "nonnegative"}')
            self._metadata[name] = value.copy()
        self.walker_indices = np.arange(self.n_walkers)
        self.walker_ids = np.arange(self.n_walkers)
        self._next_particle_ids = np.full(self.n_walkers, n, dtype=np.int64)
        self._fields = {'particle_ids': np.broadcast_to(np.arange(n), self.batch_shape+(n,)).copy()}
        if velocities is not None:
            self.set_field('velocities', velocities)

    @property
    def n_walkers(self):
        return int(np.prod(self.batch_shape))

    @property
    def is_homogeneous(self):
        return self._children is None

    @property
    def chunks(self):
        return (self,) if self.is_homogeneous else self._children

    @property
    def coords(self):
        if not self.is_homogeneous:
            raise ValueError('inhomogeneous coordinates have no single array; use chunks or select_walkers')
        view = self._array.view()
        view.flags.writeable = False
        return view

    @property
    def shape(self):
        return self.coords.shape

    @property
    def ndim(self):
        return self.coords.ndim

    @property
    def dtype(self):
        return self.coords.dtype

    @property
    def n_particles(self):
        return self.shape[-2] if self.atomic_structures else self.shape[-1]

    def __array__(self, dtype=None, copy=None):
        array = self.coords
        return np.array(array, dtype=dtype, copy=True) if copy else np.asarray(array, dtype=dtype)

    def __array_ufunc__(self, ufunc, method, *args, **kwargs):
        args = tuple(np.asarray(a) if isinstance(a, PropagationCoordinates) else a for a in args)
        if 'out' in kwargs:
            kwargs['out'] = tuple(np.asarray(a) if isinstance(a, PropagationCoordinates) else a for a in kwargs['out'])
        return getattr(ufunc, method)(*args, **kwargs)

    def __len__(self):
        return self.batch_shape[0]

    def __getitem__(self, item):
        return self.coords[item]

    def reshape(self, *shape):
        return self.coords.reshape(*shape)

    def mean(self, *args, **kwargs):
        return self.coords.mean(*args, **kwargs)

    def var(self, *args, **kwargs):
        return self.coords.var(*args, **kwargs)

    def _metadata_value(self, name):
        if not self.is_homogeneous:
            raise ValueError(f'inhomogeneous {name}: inspect each compatible chunk')
        value = self._metadata[name]
        if value is None:
            return None
        view = value.view()
        view.flags.writeable = False
        return view

    atoms = property(lambda self: self._metadata_value('atoms'))
    masses = property(lambda self: self._metadata_value('masses'))
    particle_types = property(lambda self: self._metadata_value('particle_types'))
    diffusion = property(lambda self: self._metadata_value('diffusion'))

    @property
    def diffusion_array(self):
        if self.diffusion is None:
            raise ValueError('diffusion must be provided on PropagationCoordinates or as a predictor default')
        tail = (self.n_particles, 1) if self.atomic_structures else (self.n_particles,)
        return self.diffusion.reshape((1,)*len(self.batch_shape)+tail)

    def set_diffusion(self, value):
        if not self.is_homogeneous:
            for chunk in self.chunks:
                chunk.set_diffusion(value)
            return
        value = np.asarray(value, dtype=float)
        if value.ndim != 0 and value.shape != (self.n_particles,):
            raise ValueError('diffusion must have one value per particle')
        value = np.broadcast_to(value, (self.n_particles,))
        if not np.all(np.isfinite(value)) or np.any(value < 0):
            raise ValueError('diffusion must be finite and nonnegative')
        self._metadata['diffusion'] = value.copy()

    @property
    def mass(self):
        if self.masses is None:
            return None
        tail = (self.n_particles, 1) if self.atomic_structures else (self.n_particles,)
        return self.masses.reshape((1,)*len(self.batch_shape)+tail)

    def get_field(self, name):
        if self.is_homogeneous:
            return self._fields.get(name)
        records = self._records()
        values = [r['fields'].get(name) for r in records]
        if all(v is None for v in values):
            return None
        if values[0] is not None and all(v is not None and v.shape == values[0].shape for v in values):
            return np.stack(values).reshape(self.batch_shape+values[0].shape)
        return tuple(values)

    def set_field(self, name, value):
        if not self.is_homogeneous:
            if value is None:
                for chunk in self.chunks:
                    chunk.set_field(name, None)
                return
            if np.isscalar(value) or (isinstance(value, np.ndarray) and value.ndim == 0):
                for chunk in self.chunks:
                    chunk.set_field(name, value)
                return
            records = self._records()
            if len(value) != self.n_walkers:
                raise ValueError(f'{name} needs one value per walker')
            for chunk in self.chunks:
                entries = [value[i] for i in chunk.walker_indices]
                chunk.set_field(name, np.stack(entries))
            return
        if value is None:
            self._fields.pop(name, None)
            return
        shape = self.batch_shape if name == 'n_dof' else (
            self.batch_shape+(self.n_particles,) if name == 'particle_ids' else self.shape)
        dtype = float if name in ('velocities', 'forces') else None
        value = np.broadcast_to(np.asarray(value, dtype=dtype), shape)
        if not np.all(np.isfinite(value)):
            raise ValueError(f'{name} must be finite')
        if name == 'particle_ids' and (not np.issubdtype(value.dtype, np.integer) or np.any(value < 0)):
            raise ValueError('particle_ids must be nonnegative integers')
        self._fields[name] = value.copy()

    velocities = property(lambda self: self.get_field('velocities'), lambda self, v: self.set_field('velocities', v))
    forces = property(lambda self: self.get_field('forces'), lambda self, v: self.set_field('forces', v))
    particle_ids = property(lambda self: self.get_field('particle_ids'))

    @property
    def n_dof(self):
        value = self.get_field('n_dof')
        if value is None and self.is_homogeneous:
            return (3 if self.atomic_structures else 1)*self.n_particles
        if value is not None and self.is_homogeneous and np.all(value == value.flat[0]):
            return value.flat[0].item()
        return value

    @n_dof.setter
    def n_dof(self, value):
        self.set_field('n_dof', value)

    def get_history(self):
        if not self.is_homogeneous:
            raise ValueError('predictor history is chunk-local')
        return {k[8:]: v for k, v in self._fields.items() if k.startswith('history:')}

    def set_history(self, state):
        for chunk in self.chunks:
            chunk._fields = {k: v for k, v in chunk._fields.items() if not k.startswith('history:')}
            for name, value in state.items():
                chunk.set_field('history:'+name, value)

    def invalidate(self):
        for chunk in self.chunks:
            chunk._fields = {k: v for k, v in chunk._fields.items()
                             if k != 'forces' and not k.startswith('history:')}

    def coalesced(self):
        """Recover a single array when formerly distinct chunks now match."""
        return self if self.is_homogeneous else self._from_records(
            self._records(), self.batch_shape, self.atomic_structures)

    def same_particle_layout(self, other, *, include_metadata=True):
        if self.batch_shape != other.batch_shape or self.atomic_structures != other.atomic_structures:
            return False
        if not np.array_equal(self.walker_ids, other.walker_ids):
            return False
        for a, b in zip(self._records(), other._records()):
            if a['coords'].shape != b['coords'].shape or not np.array_equal(a['fields']['particle_ids'], b['fields']['particle_ids']):
                return False
            for name in self._metadata_names if include_metadata else ():
                left, right = a['metadata'][name], b['metadata'][name]
                if (left is None) != (right is None) or (left is not None and not np.array_equal(left, right)):
                    return False
        return True

    def same_positions(self, other):
        if self.batch_shape != other.batch_shape:
            return False
        if self.is_homogeneous and other.is_homogeneous:
            return np.array_equal(self.coords, other.coords)
        return all(np.array_equal(a['coords'], b['coords']) for a, b in zip(self._records(), other._records()))

    def copy(self):
        result = object.__new__(type(self))
        result.__dict__ = dict(self.__dict__)
        result.walker_indices = self.walker_indices.copy()
        result.walker_ids = self.walker_ids.copy()
        result._next_particle_ids = self._next_particle_ids.copy()
        if self.is_homogeneous:
            result._array = self._array.copy()
            result._metadata = {k: None if v is None else v.copy() for k, v in self._metadata.items()}
            result._fields = {k: v.copy() for k, v in self._fields.items()}
        else:
            result._children = tuple(c.copy() for c in self.chunks)
        return result

    def with_coordinates(self, coords):
        if not self.is_homogeneous:
            raise ValueError('replace coordinates within homogeneous chunks')
        array = np.asarray(coords, dtype=float)
        if array.shape != self.shape or not np.all(np.isfinite(array)):
            raise ValueError('replacement coordinates must retain shape and be finite')
        result = object.__new__(type(self))
        result.__dict__ = dict(self.__dict__)
        result._array = array
        result._fields = dict(self._fields)
        result._fields.pop('forces', None)
        return result

    def displaced(self, displacement):
        return self.with_coordinates(self.coords+displacement)

    def at_coordinates(self, coords):
        """Use this particle layout at another batch of evaluation points."""
        if not self.is_homogeneous:
            raise ValueError('select a homogeneous layout before evaluating a new array')
        return type(self)(coords, **self._metadata, atomic_structures=self.atomic_structures)

    def evaluate_forces(self, function, *, internals=None, with_state=False):
        """Evaluate and validate forces, including an internal-force pullback."""
        if not self.is_homogeneous:
            return self.map_values(lambda c: c.evaluate_forces(function, internals=internals, with_state=with_state))
        if internals is not None:
            ccs, ics = internals
            internal = ccs.convert_coords(self.coords, ics)
            if not isinstance(internal, np.ndarray):
                internal = internal[0]
            forces = function(internal)
            jac = ccs(self.coords).jacobian(ics, order=1, all_numerical=True)[0]
            size = int(np.prod(self.shape[-2:]))
            jac = np.moveaxis(np.reshape(jac, (size, self.n_walkers, -1)), 0, 1)
            forces = (jac@np.asarray(forces).reshape((self.n_walkers, -1, 1))).reshape(self.shape)
        else:
            forces = function(self if with_state else self.coords)
        forces = np.asarray(forces, dtype=float)
        if forces.shape != self.shape or not np.all(np.isfinite(forces)):
            raise ValueError('force callback must return finite forces with the coordinate shape')
        return forces

    def recentered(self):
        if not self.atomic_structures or self.n_particles == 0:
            return self
        if self.masses is None:
            raise ValueError('recentering requires physical masses')
        return self.displaced(-nput.center_of_mass(self.coords, self.masses)[..., None, :])

    def project_velocities(self, velocities, *, recenter=False, remove_rotation=False):
        if velocities is None:
            return None
        if 'n_dof' not in self._fields:
            self.n_dof = ((3*self.n_particles-(3 if recenter and self.n_particles else 0))
                           if self.atomic_structures else self.n_particles)
        if not self.atomic_structures or self.n_particles == 0:
            if 'n_dof' not in self._fields:
                self.n_dof = self.n_particles
            return velocities
        if remove_rotation:
            projector, modes = nput.translation_rotation_projector(self.coords, self.masses, return_modes=True)
            com = nput.center_of_mass(velocities, self.masses)[..., None, :]
            projected = (projector@velocities.reshape(self.batch_shape+(-1, 1))).reshape(self.shape)
            if not recenter:
                projected = projected+com
            self.n_dof = 3*self.n_particles-np.linalg.matrix_rank(modes)+(0 if recenter else 3)
        elif recenter:
            projected = velocities-nput.center_of_mass(velocities, self.masses)[..., None, :]
            if 'n_dof' not in self._fields:
                self.n_dof = 3*self.n_particles-3
        else:
            return velocities
        scale = np.max(np.abs(velocities), axis=(-2, -1), keepdims=True)
        close = np.max(np.abs(projected-velocities), axis=(-2, -1), keepdims=True) <= (
            256*np.finfo(float).eps*np.maximum(scale, np.finfo(float).tiny))
        return np.where(close, velocities, projected)

    def kinetic_energy(self, velocities=None, mass=None):
        if not self.is_homogeneous:
            out = np.empty(self.n_walkers)
            for chunk in self.chunks:
                out[chunk.walker_indices] = chunk.kinetic_energy().reshape(-1)
            return out.reshape(self.batch_shape)
        velocities = self.velocities if velocities is None else velocities
        if velocities is None:
            raise ValueError('kinetic energy is undefined without velocities')
        mass = self.mass if mass is None else mass
        axes = (-2, -1) if self.atomic_structures else (-1,)
        return .5*np.sum(mass*velocities**2, axis=axes)

    def temperature(self, velocities, boltzmann):
        energy = self.kinetic_energy(velocities)
        dofs = np.asarray(self.n_dof)
        return np.divide(2*energy, dofs*boltzmann, out=np.zeros_like(energy), where=dofs > 0)

    def _records(self):
        if not self.is_homogeneous:
            records = [None]*self.n_walkers
            for chunk in self.chunks:
                for i, record in zip(chunk.walker_indices, chunk._records()):
                    records[int(i)] = record
            return records
        tail = self.shape[len(self.batch_shape):]
        arrays = {k: v.reshape((self.n_walkers,)+v.shape[len(self.batch_shape):]) for k, v in self._fields.items()}
        return [dict(coords=self._array.reshape((self.n_walkers,)+tail)[i],
                     metadata=self._metadata, fields={k: v[i] for k, v in arrays.items()},
                     walker_id=int(self.walker_ids[i]), next_id=int(self._next_particle_ids[i]))
                for i in range(self.n_walkers)]

    @staticmethod
    def _signature(record):
        meta = tuple((k, None if v is None else tuple(v.tolist())) for k, v in record['metadata'].items())
        fields = tuple(sorted((k, v.shape, v.dtype.str) for k, v in record['fields'].items()))
        return record['coords'].shape, meta, fields

    @classmethod
    def _from_records(cls, records, batch_shape, atomic_structures):
        groups = {}
        for i, record in enumerate(records):
            groups.setdefault(cls._signature(record), []).append(i)
        chunks = []
        for indices in groups.values():
            first = records[indices[0]]
            chunk = object.__new__(cls)
            chunk.atomic_structures, chunk.batch_shape = atomic_structures, (len(indices),)
            chunk._array = np.stack([records[i]['coords'] for i in indices])
            chunk._metadata = {k: None if v is None else v.copy() for k, v in first['metadata'].items()}
            chunk._fields = {k: np.stack([records[i]['fields'][k] for i in indices]) for k in first['fields']}
            chunk._children = None
            chunk.walker_indices = np.array(indices)
            chunk.walker_ids = np.array([records[i]['walker_id'] for i in indices])
            chunk._next_particle_ids = np.array([records[i]['next_id'] for i in indices])
            chunks.append(chunk)
        if len(chunks) == 1:
            result = chunks[0]
            result._array = result._array.reshape(tuple(batch_shape)+result._array.shape[1:])
            result._fields = {k: v.reshape(tuple(batch_shape)+v.shape[1:]) for k, v in result._fields.items()}
            result.batch_shape = tuple(batch_shape)
        else:
            result = object.__new__(cls)
            result.atomic_structures, result.batch_shape = atomic_structures, tuple(batch_shape)
            result._array, result._children = None, tuple(chunks)
            result.walker_indices = np.arange(len(records))
            result.walker_ids = np.array([r['walker_id'] for r in records])
            result._next_particle_ids = np.array([r['next_id'] for r in records])
        return result

    @classmethod
    def from_walkers(cls, walkers):
        if not walkers or any(w.n_walkers != 1 for w in walkers):
            raise ValueError('from_walkers requires nonempty single-walker states')
        if any(w.atomic_structures != walkers[0].atomic_structures for w in walkers):
            raise ValueError('walkers must use the same coordinate representation')
        records = [w._records()[0] for w in walkers]
        for i, record in enumerate(records):
            record['walker_id'] = i
        return cls._from_records(records, (len(records),), walkers[0].atomic_structures)

    def map_chunks(self, function):
        if self.is_homogeneous:
            return function(self)
        records = [None]*self.n_walkers
        for chunk in self.chunks:
            result = function(chunk)
            for i, record in zip(chunk.walker_indices, result._records()):
                records[int(i)] = record
        return self._from_records(records, self.batch_shape, self.atomic_structures)

    def map_values(self, function):
        """Evaluate regular-array results chunkwise and restore walker order."""
        if self.is_homogeneous:
            return function(self)
        values = [None]*self.n_walkers
        for chunk in self.chunks:
            result = np.asarray(function(chunk))
            result = result.reshape((chunk.n_walkers,)+result.shape[len(chunk.batch_shape):])
            for i, value in zip(chunk.walker_indices, result):
                values[int(i)] = value
        if all(v.shape == values[0].shape for v in values):
            return np.stack(values).reshape(self.batch_shape+values[0].shape)
        return tuple(values)

    def select_walkers(self, indices):
        indices = np.atleast_1d(indices)
        if indices.size == 0 or not np.issubdtype(indices.dtype, np.integer) or np.any(indices < 0) or np.any(indices >= self.n_walkers):
            raise ValueError('walker indices must select existing walkers')
        records = self._records()
        return self._from_records([records[i] for i in indices], (len(indices),), self.atomic_structures)

    def reshape_batch(self, shape):
        shape = list(shape)
        if shape.count(-1) == 1:
            shape[shape.index(-1)] = self.n_walkers//int(np.prod([s for s in shape if s != -1]))
        if int(np.prod(shape)) != self.n_walkers:
            raise ValueError('batch reshape must retain all walkers')
        if self.is_homogeneous:
            result = self.copy()
            result._array = result._array.reshape(tuple(shape)+self.shape[len(self.batch_shape):])
            result._fields = {k: v.reshape(tuple(shape)+v.shape[len(self.batch_shape):]) for k, v in self._fields.items()}
            result.batch_shape = tuple(shape)
            return result
        return self._from_records(self._records(), tuple(shape), self.atomic_structures)

    def snapshot(self, include_velocities=False):
        result = self.copy()
        for chunk in result.chunks:
            chunk._fields = {k: v for k, v in chunk._fields.items()
                             if k == 'particle_ids' or (include_velocities and k == 'velocities')}
        return result

    @classmethod
    def stack(cls, frames):
        if not frames or any(f.batch_shape != frames[0].batch_shape for f in frames):
            raise ValueError('trajectory frames must retain walker batch shape')
        return cls._from_records([r for f in frames for r in f._records()],
                                 (len(frames),)+frames[0].batch_shape, frames[0].atomic_structures)

    def frames(self):
        count = self.batch_shape[0]
        shape = self.batch_shape[1:]
        size = int(np.prod(shape))
        records = self._records()
        return [self._from_records(records[i*size:(i+1)*size], shape, self.atomic_structures) for i in range(count)]

    def replace_particles(self, walker, *, remove=(), insert=None, retype=None):
        """Apply one walker's removal, insertion and retyping as one transaction.

        ``insert`` is a one-walker PropagationCoordinates; ``retype`` maps
        metadata names to ``(indices, values)``. Existing identities survive
        edits and newly inserted particles receive monotonically new IDs.
        Force and predictor caches are invalidated only for the edited walker.
        """
        if not isinstance(walker, (int, np.integer)) or not 0 <= walker < self.n_walkers:
            raise ValueError('walker must identify an existing walker')
        if not self.atomic_structures:
            raise ValueError('particle edits currently require Cartesian coordinates')
        records = self._records()
        before = records[walker]
        n = len(before['coords'])
        remove = np.asarray(remove)
        if (remove.ndim != 1 or (remove.size and not np.issubdtype(remove.dtype, np.integer))
                or np.any(remove < 0) or np.any(remove >= n) or len(np.unique(remove)) != len(remove)):
            raise ValueError('remove must contain unique existing particle indices')
        remove = remove.astype(int)
        keep = np.ones(n, dtype=bool)
        keep[remove] = False
        record = dict(before)
        record['coords'] = before['coords'][keep].copy()
        record['metadata'] = {k: None if v is None else v[keep].copy() for k, v in before['metadata'].items()}
        record['fields'] = {k: v[keep].copy() for k, v in before['fields'].items()
                            if k in ('particle_ids', 'velocities')}
        if insert is not None:
            if insert.n_walkers != 1 or not insert.atomic_structures:
                raise ValueError('insert must be one Cartesian walker')
            addition = insert._records()[0]
            added = len(addition['coords'])
            record['coords'] = np.concatenate([record['coords'], addition['coords']])
            for name, old in record['metadata'].items():
                new = addition['metadata'][name]
                if old is None and new is None:
                    continue
                if old is None or new is None:
                    if len(before['coords'][keep]) == 0 and new is not None:
                        record['metadata'][name] = new.copy()
                        continue
                    raise ValueError(f'insertion needs aligned {name} for old and new particles')
                record['metadata'][name] = np.concatenate([old, new])
            if ('velocities' in record['fields']) != ('velocities' in addition['fields']):
                raise ValueError('inserted velocities must match the existing propagation mode')
            if 'velocities' in record['fields']:
                record['fields']['velocities'] = np.concatenate([record['fields']['velocities'], addition['fields']['velocities']])
            record['fields']['particle_ids'] = np.concatenate([
                record['fields']['particle_ids'], np.arange(record['next_id'], record['next_id']+added)])
            record['next_id'] += added
        for name, (indices, values) in ({} if retype is None else retype).items():
            if name not in self._metadata_names:
                raise ValueError(f'unknown particle metadata {name}')
            values = np.asarray(values)
            indices = np.atleast_1d(indices)
            if not np.issubdtype(indices.dtype, np.integer) or np.any(indices < 0) or np.any(indices >= len(record['coords'])):
                raise ValueError('retyping must identify existing particles after removal/insertion')
            if record['metadata'][name] is None:
                if len(np.unique(indices)) != len(record['coords']):
                    raise ValueError(f'cannot partially introduce previously absent {name}')
                record['metadata'][name] = np.empty(len(record['coords']), dtype=values.dtype)
            # Widen string dtypes before assignment (e.g. H -> Cl).
            old = record['metadata'][name]
            record['metadata'][name] = old.astype(np.result_type(old.dtype, values.dtype))
            record['metadata'][name][indices] = values
            if name == 'atoms' and 'masses' not in retype and record['metadata']['masses'] is not None:
                record['metadata']['masses'][indices] = [
                    AtomData[a, 'Mass']*UnitsData.convert('AtomicMassUnits', 'ElectronMass')
                    for a in record['metadata']['atoms'][indices]]
        # Revalidate all metadata together before exposing any changed state.
        checked = type(self)(record['coords'], **record['metadata'],
                             velocities=record['fields'].get('velocities'), atomic_structures=True)
        final = checked._records()[0]
        final.update(walker_id=record['walker_id'], next_id=record['next_id'])
        final['fields']['particle_ids'] = record['fields']['particle_ids']
        records[walker] = final
        return self._from_records(records, self.batch_shape, self.atomic_structures)

    def to_checkpoint(self):
        data, chunks = {}, []
        for i, chunk in enumerate(self.chunks):
            prefix = f'c{i}_'
            data[prefix+'coords'] = chunk._array
            metadata = []
            for name, value in chunk._metadata.items():
                if value is not None:
                    data[prefix+name] = value
                    metadata.append(name)
            fields = list(chunk._fields)
            for j, name in enumerate(fields):
                data[prefix+f'f{j}'] = chunk._fields[name]
            chunks.append(dict(indices=chunk.walker_indices.tolist(), batch_shape=list(chunk.batch_shape),
                               walker_ids=chunk.walker_ids.tolist(), next_ids=chunk._next_particle_ids.tolist(),
                               metadata=metadata, fields=fields))
        data['layout'] = _pack_json(dict(batch_shape=list(self.batch_shape), atomic_structures=self.atomic_structures, chunks=chunks))
        return data

    @classmethod
    def from_checkpoint(cls, data, *, legacy_layout=None):
        if legacy_layout is not None:
            # Legacy trajectory blocks encode time and walker axes in one
            # dense array, without explicit walker identities or chunk data.
            result = cls(data['coords'], masses=legacy_layout['masses'],
                         diffusion=legacy_layout.get('diffusion'),
                         atomic_structures=legacy_layout['atomic_structures'])
            if 'velocities' in data:
                result.velocities = data['velocities']
            per_frame = int(np.prod(result.batch_shape[1:]))
            result.walker_ids = np.tile(np.arange(per_frame), result.batch_shape[0])
            return result
        layout = _unpack_json(data['layout'])
        records = [None]*int(np.prod(layout['batch_shape']))
        seen = set()
        for i, info in enumerate(layout['chunks']):
            prefix = f'c{i}_'
            chunk = cls(data[prefix+'coords'], atomic_structures=layout['atomic_structures'],
                        **{name: data[prefix+name] for name in info['metadata']})
            chunk.batch_shape = tuple(info['batch_shape'])
            chunk._fields = {}
            for j, name in enumerate(info['fields']):
                chunk.set_field(name, data[prefix+f'f{j}'])
            chunk.walker_ids = np.array(info['walker_ids'])
            chunk._next_particle_ids = np.array(info['next_ids'])
            for index, record in zip(info['indices'], chunk._records()):
                if not isinstance(index, int) or index < 0 or index >= len(records) or index in seen:
                    raise ValueError('checkpoint has invalid or repeated walker indices')
                seen.add(index)
                records[index] = record
        if any(r is None for r in records):
            raise ValueError('checkpoint is missing walkers')
        return cls._from_records(records, tuple(layout['batch_shape']), layout['atomic_structures'])
