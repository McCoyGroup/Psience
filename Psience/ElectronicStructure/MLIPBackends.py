"""
Machine-learned interatomic potential backends: AIMNet2, HIPNN, and anything exposed as an ASE
calculator (MACE, MACE-POLAR, UMA, UPET, Orb)
"""

import contextlib
import functools
import os
import threading
import warnings

import numpy as np

import McUtils.Numputils as nput
import McUtils.Devutils as dev

from .Backends import (
    ElectronicStructureBackend, quiet_mode, resolve_torch_device, hf_authenticate, environment_override
)
from .ChargeResponse import FluctuatingChargeResponse

__all__ = [
    "AIMNet2Backend",
    "HIPNNBackend",
    "ASECalculatorBackend",
    "MACEBackend",
    "MACEPolarBackend",
    "UMABackend",
    "UPETBackend",
    "OrbBackend",
]


def _stack_structures(results):
    """concatenate per-structure `[value, d1, ...]` lists along the leading structure axis"""
    return [np.concatenate(terms, axis=0) for terms in zip(*results)]


@ElectronicStructureBackend.register('aimnet2')
class AIMNet2Backend(ElectronicStructureBackend):
    """
    AIMNet2 (and AIMNet2-NSE) energies, charges, and fluctuating-charge polarizabilities, with
    derivatives by autograd. Borrows structure from `AIMNet2ASE` to call the model directly.
    """
    distance_units = 'Angstroms'
    property_units = {
        'energy': 'ElectronVolts',
        'charges': 'ElementaryCharge',
        'polarizability': None,  # atomic units; nuclear derivative axes remain Angstrom
        'dipole': ('ElementaryCharge', 'BohrRadius'),
    }
    analytic_derivative_orders = {
        'energy': 2,
        'charges': 1,
        'polarizability': 1,
        'dipole': 1,
    }
    property_shapes = {
        'charges': lambda n: (n,),
        'polarizability': (3, 3),
        'dipole': (3,),
    }

    def __init__(self, atoms, model='aimnet2', charge=None, device=None, model_dir=None, multiplicity=None, quiet=True,
                 polarizability_mode='coulomb', response_solver='constrained',
                 allow_indefinite=False, stability_tolerance=1e-10):
        """
        :param model: an AIMNet2 model name (`'aimnet2'`, `'aimnet2nse'`, ...) or a loaded `AIMNet2Calculator`
        :param device: the torch device (default: CUDA if available)
        :param model_dir: a cache directory for downloaded weights (default `$MODEL_CACHE_DIR`)
        :param polarizability_mode: 'coulomb', 'net_coulomb', or experimental 'total_energy'
        :param response_solver: 'constrained' (null-space solve) or 'inverse' (full inverse)
        :param allow_indefinite: permit unstable curvature for diagnostics; singular kernels still fail
        :param stability_tolerance: relative threshold for near-zero constrained eigenvalues
        """
        super().__init__(atoms, charge=charge, multiplicity=multiplicity, quiet=quiet)
        self.polarizability_mode = self._validate_response_mode(polarizability_mode)
        if response_solver not in ('constrained','inverse'):
            raise ValueError(f"unknown charge-response solver {response_solver!r}")
        if not np.isfinite(stability_tolerance) or stability_tolerance < 0:
            raise ValueError("stability_tolerance must be finite and nonnegative")
        self.response_solver = response_solver
        self.allow_indefinite = allow_indefinite
        self.stability_tolerance = stability_tolerance
        self._model_lock = threading.RLock()
        self.model_name = model
        self.model = self.setup_model(model, device=device, model_dir=model_dir)

    @classmethod
    def handle_specialization(cls, tag):
        return {'model': tag}

    # region model setup

    @classmethod
    @contextlib.contextmanager
    def _overload_aimnet_modeldir(cls, root_dir):
        if root_dir is None:
            root_dir = os.environ.get("MODEL_CACHE_DIR")

        if root_dir is not None:
            import aimnet.calculators.model_registry as reg
            cur = reg._maybe_download_asset
            try:
                def _maybe_download_asset(file: str, url: str, sha256: str = None, **etc) -> str:
                    # recent `aimnet` versions also pass the expected `sha256`
                    import requests
                    filename = os.path.join(root_dir, 'aimnet', file)
                    if not os.path.exists(filename):
                        os.makedirs(os.path.dirname(filename), exist_ok=True)
                        print(f"Downloading {url} -> {filename}")
                        response = requests.get(url, timeout=60)
                        dev.atomic_write(filename, response.content) # an interrupted download must not look complete
                    if sha256 is not None:
                        digest = dev.file_hash(filename)
                        if digest != sha256:
                            raise ValueError(f"checksum mismatch for {filename}: expected {sha256}, got {digest}")
                    return filename
                reg._maybe_download_asset = _maybe_download_asset
                yield _maybe_download_asset
            finally:
                reg._maybe_download_asset = cur
        else:
            yield None

    @staticmethod
    def _patch_aimnet_neighbor_list():
        """Retry native neighbor construction when reported counts exceed storage.

        Some AIMNet/nvalchemi versions return the full neighbor counts without
        raising an overflow error when the adaptive buffer is too small. Install
        this check once, retaining the native implementation and its arguments.
        Legacy aimnet2calc installations do not need this patch.
        """
        try:
            from aimnet.calculators import calculator
        except ImportError:
            return False

        neighbor_type = getattr(calculator, "AdaptiveNeighborList", None)
        if neighbor_type is None:
            return False
        original = neighbor_type.__call__
        if getattr(original, "__psience_neighbor_completeness__", False):
            return True

        @functools.wraps(original)
        def checked_neighbors(self, *args, **kwargs):
            while True:
                allocated = self.max_neighbors
                nbmat, counts, shifts = original(self, *args, **kwargs)
                required = int(counts.max().item()) if counts.numel() else 0
                if required <= nbmat.shape[1]:
                    return nbmat, counts, shifts
                if required <= allocated:
                    raise RuntimeError(
                        "AIMNet returned an incomplete neighbor matrix despite "
                        "sufficient allocation: "
                        f"{required} neighbors, {nbmat.shape[1]} columns, "
                        f"{allocated} allocated"
                    )
                self.max_neighbors = self._round_to_16(
                    max(required, int(self.max_neighbors * 1.5))
                )

        checked_neighbors.__psience_neighbor_completeness__ = True
        neighbor_type.__call__ = checked_neighbors
        return True

    @classmethod
    def setup_model(cls, model, device=None, model_dir=None):
        """
        Load an `AIMNet2Calculator` (or return `model` if it already is one).
        """
        cls._patch_aimnet_neighbor_list()
        if isinstance(model, str):
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                with dev.OutputRedirect():
                    try:
                        from aimnet.calculators import AIMNet2Calculator
                        modeldir_override = cls._overload_aimnet_modeldir(model_dir)
                    except ImportError:
                        from aimnet2calc import AIMNet2Calculator
                        modeldir_override = contextlib.nullcontext()

            # the weights are downloaded when the calculator is built, so the cache-directory
            # override has to be active here (not just around the import)
            with quiet_mode(), modeldir_override:
                device = resolve_torch_device(device)

                try:
                    calc = AIMNet2Calculator(model, device=device)
                except TypeError:
                    calc = AIMNet2Calculator(model)  # can't set device in older aimnet

        else:
            calc = model

        return calc

    # endregion

    # region autodiff

    @staticmethod
    def autodiff(expr, coord, pad_dim, base_shape=None, create_graph=False, retain_graph=False):
        import torch
        # here forces have shape (N, 3) and coord has shape (N+1, 3)
        # return hessian with shape (N, 3, N, 3)
        coord_ndim = len(coord.shape)
        if base_shape is not None:
            coord = coord.reshape(base_shape + (-1, 3))
        shape = coord.shape + expr.shape
        grads = []
        npad = len(pad_dim)
        rav_shape = tuple(
            np.prod([expr.shape[coord_ndim*i+k] for k in range(coord_ndim)], dtype=int)
            for i in range((expr.ndim - npad) // coord_ndim)
        ) + pad_dim
        if len(rav_shape) > 0:
            cache = {}
            inds = np.array(np.unravel_index(np.arange(np.prod(expr.shape, dtype=int)), rav_shape)).T
            if npad == 0:
                shinds = np.sort(inds, axis=1)
            else:
                shinds = np.concatenate([np.sort(inds[:, :-(npad)], axis=1), inds[:, -npad:]], axis=-1)
            for i,_f in enumerate(expr.flatten()):
                ravioli = tuple(inds[i])
                key = tuple(shinds[i])
                if ravioli == key:
                    g = torch.autograd.grad(_f,
                                            coord,
                                            retain_graph=True,
                                            create_graph=create_graph)
                    g = g[0]
                    grads.append(g)
                    cache[key] = g
                else:
                    grads.append(cache[key])
        else:
            grads = []
            if len(expr.shape) == 0:
                grads.append(
                    torch.autograd.grad(expr,
                                        coord,
                                        retain_graph=True,
                                        create_graph=create_graph)[0]
                )
            else:
                for n, _f in enumerate(expr):
                    g = torch.autograd.grad(_f,
                                            coord,
                                            retain_graph=True,
                                            create_graph=create_graph)[0]
                    grads.append(g)

        # Autograd stacks output components first. Move coordinate axes in
        # front of them; reshaping alone interleaves vector-property Jacobians.
        deriv = torch.stack(grads).reshape(expr.shape + coord.shape)
        axes = tuple(range(expr.ndim, expr.ndim + coord.ndim)) + tuple(range(expr.ndim))
        deriv = deriv.permute(axes)
        shape_tuple = ((slice(None, -1),) + (slice(None),) * (coord_ndim-1)) * ((len(shape) - npad) // coord_ndim)
        return deriv, shape_tuple

    def prep_eval(self, coords, order, charge=None, multiplicity=None, keep_graph=None, forces=None, hessian=None, **opts):
        # Serializes graph construction with the temporary total-energy charge
        # intervention. The same calculator must not be used outside this
        # backend concurrently.
        with self._model_lock:
            return self._prep_eval_unlocked(coords, order, charge=charge, multiplicity=multiplicity,
                                            keep_graph=keep_graph, forces=forces, hessian=hessian, **opts)

    def _prep_eval_unlocked(self, coords, order, charge=None, multiplicity=None, keep_graph=None, forces=None, hessian=None, **opts):
        """
        Run the model on `coords` (`(..., natoms, 3)`, Angstrom), setting up autograd for
        `order` energy derivatives.

        :return: `(base_shape, flat_coords, data)`
        """
        import torch

        charge, multiplicity = self.resolve_state(charge, multiplicity)
        base_shape = coords.shape[:-2]
        coords = coords.reshape((-1,) + coords.shape[-2:])

        if forces is None:
            forces = order > 0
        if hessian is None:
            hessian = order > 1

        arg_dict = {
            'coord': torch.tensor(coords.reshape(-1, 3), dtype=torch.float32, device=self.model.device),
            'numbers': torch.tensor(
                np.repeat(np.array([self.numbers]), coords.shape[0], axis=0).flatten(),
                dtype=torch.int64, device=self.model.device
            ),
            'charge': torch.tensor(charge, dtype=torch.float32, device=self.model.device),
            'cell': None,
            'mol_idx': torch.tensor(
                np.repeat(np.arange(coords.shape[0]), coords.shape[1]).flatten(),
                dtype=torch.int64,
                device=self.model.device
            )
        }

        if multiplicity is not None:
            arg_dict['mult'] = torch.tensor(multiplicity, dtype=torch.float32, device=self.model.device)
        elif 'nse' in str(self.model_name).lower():
            # NSE (open-shell, two-channel) models need an explicit spin key; don't guess one
            raise ValueError(
                f"AIMNet2 model {self.model_name!r} is a spin-aware (NSE) model but no spin multiplicity was supplied; "
                "set `multiplicity` on the molecule (`mol.spin`) or pass `multiplicity=` explicitly"
            )

        external_runner = getattr(self.model, '_run_external_modules', None)
        if external_runner is None:
            data = self.model.prepare_input(arg_dict)
        else:
            data = self.model.prepare_input(arg_dict, hessian=bool(keep_graph or hessian))
        if hessian and data['mol_idx'][-1] > 0:
            raise NotImplementedError('higher-derivative calculation is not supported for multiple molecules')
        data = self.model.set_grad_tensors(data,
                                           forces=keep_graph or forces,
                                           stress=False,
                                           hessian=keep_graph or hessian
                                           )
        if keep_graph and not (forces or hessian):
            data['coord'].requires_grad_(True)
            self.model._saved_for_grad['coord'] = data['coord']
        with torch.jit.optimized_execution(False):
            data = self.model.model(data)
        # Recent AIMNet2 models leave Coulomb and DFTD3 corrections in
        # calculator-owned modules rather than the Torch model itself.
        # Match AIMNet2Calculator.eval before taking energy derivatives.
        if external_runner is not None:
            data, external_terms = external_runner(
                data,
                forces=bool(keep_graph or forces or hessian),
                stress=False,
                hessian=bool(keep_graph or hessian)
            )
            opts['coulomb_terms'] = external_terms
        data = self.model.get_derivatives(
            data,
            forces=forces,
            hessian=hessian,
            **opts
        )

        return base_shape, coords, data

    def _apply_autodiff(self, data, root_key, deriv_key, order, property_shape,
                        diff_var=None,
                        key_tag='deriv',
                        pad_coord=1,
                        base_shape=None,
                        create_graph=None,
                        retain_graph=None):
        if pad_coord != 1:
            raise NotImplementedError("all AIMNet coordinates are padded by 1, need to relax this condition")
        keys = []
        if order > 0:
            if diff_var is None:
                diff_var = self.model._saved_for_grad['coord']
            if deriv_key is not None:
                keys.append(f'{key_tag}_1')
                data[f'{key_tag}_1'] = (-data[deriv_key], (slice(None), slice(None)))
                for o in range(2, order + 1):
                    keys.append(f'{key_tag}_{o}')
                    data[f'{key_tag}_{o}'] = self.autodiff(data[f'{key_tag}_{o - 1}'][0],
                                                           diff_var,
                                                           property_shape,
                                                           base_shape=base_shape,
                                                           create_graph=create_graph if create_graph is not None else (
                                                                       (o == 1) or (o < order)),
                                                           retain_graph=retain_graph if retain_graph is not None else (
                                                                       o < order)
                                                           )
            else:
                if 'forces' in data: data['forces'].unbind()
                data[f'{key_tag}_0'] = (data[root_key], (slice(None),))
                for o in range(1, order + 1):
                    keys.append(f'{key_tag}_{o}')
                    data[f'{key_tag}_{o}'] = self.autodiff(data[f'{key_tag}_{o - 1}'][0],
                                                           diff_var,
                                                           property_shape,
                                                           base_shape=base_shape,
                                                           create_graph=create_graph if create_graph is not None else (
                                                                       (o == 1) or (o < order)),
                                                           retain_graph=retain_graph if retain_graph is not None else (
                                                                       o < order)
                                                           )
        return keys

    @staticmethod
    def _replace_nans(e, replacement):
        if replacement is True: replacement = 1e8
        if replacement is False or not nput.is_numeric(replacement):
            return e
        else:
            e = np.asanyarray(e)
            if e.ndim == 0:
                if np.isnan(e):
                    return replacement
                else:
                    return e
            else:
                e[np.isnan(e)] = replacement
            return e

    def process_aimnet_derivs(self, base_shape, coords, data, root_key, order,
                              extra_deriv_coord=None,
                              deriv_key=None,
                              property_shape=(),
                              pad_coord=1,
                              replace_nans=True,
                              output_shape=None):
        """
        Collect `data[root_key]` and its coordinate derivatives through `order` (and, with
        `extra_deriv_coord=(var, n)`, mixed derivatives through order `n` in `var`) as numpy arrays.
        """
        if extra_deriv_coord is not None:
            deriv_keys = []
            root_keys = []
            if deriv_key is not None: raise ValueError("mixed derivatives with a deriv_key not supported")
            var, suborder = extra_deriv_coord
            self._apply_autodiff(data, root_key, deriv_key, suborder, property_shape,
                                 diff_var=var,
                                 pad_coord=pad_coord,
                                 base_shape=base_shape,
                                 retain_graph=True,
                                 create_graph=True
                                 )
            for n in range(suborder+1):
                deriv, subshape = data[f"deriv_{n}"]
                if len(subshape) > 0 and len(deriv.shape) > 0:
                    deriv = deriv.__getitem__(subshape)
                data[f"subderiv_{n}"] = deriv
                dkeys = self._apply_autodiff(data, f"subderiv_{n}", None, suborder,
                                             data[f"subderiv_{n}"].shape,
                                             key_tag=f"deriv_{n}",
                                             pad_coord=pad_coord,
                                             base_shape=base_shape
                                             )
                deriv_keys += dkeys
                root_keys.append(f"subderiv_{n}")
        else:
            deriv_keys = self._apply_autodiff(data, root_key, deriv_key, order, property_shape,
                                              diff_var=None, pad_coord=pad_coord)
            root_keys = [root_key]

        if output_shape is None:
            output_shape = property_shape
        else:
            output_shape = tuple(output_shape)
        slice_shape = tuple(slice(None, o) for o in output_shape)
        for key in deriv_keys:
            deriv,subshape = data[key]
            if len(subshape + slice_shape) > 0:
                deriv = deriv.__getitem__(subshape + slice_shape)
            data[key] = deriv

        ko = self.model.keys_out
        afk = self.model.atom_feature_keys
        try:
            self.model.keys_out = self.model.keys_out + root_keys + deriv_keys
            if root_key not in self.model.keys_out:
                self.model.keys_out.append(root_key)
            self.model.atom_feature_keys = self.model.atom_feature_keys + deriv_keys
            expansion = self.model.process_output(data)
        finally:
            self.model.keys_out = ko
            self.model.atom_feature_keys = afk

        ndim = np.prod(coords.shape[-2:], dtype=int)

        if extra_deriv_coord is None:
            expansion = [
                self._replace_nans(
                    expansion[k].detach().cpu().numpy().reshape(
                        base_shape + (ndim,) * o + output_shape
                    ),
                    replace_nans
                )
                for o,k in enumerate(root_keys + deriv_keys)
            ]
        else:
            var, nsub = extra_deriv_coord
            targ_shape = list(var.shape[len(base_shape):])
            targ_shape[0] -= pad_coord
            vdim = np.prod(targ_shape, dtype=int)
            _ = []
            for n in range(extra_deriv_coord[1]+1):
                subexpansion = []
                for i in range(order + 1):
                    esub = expansion[f"subderiv_{n}" if i == 0 else f"deriv_{n}_{i}"].detach().cpu().numpy()
                    e_new = esub.reshape(
                        base_shape + (ndim,) * i + (vdim,) * n + output_shape
                    )
                    e_new = self._replace_nans(e_new, replace_nans)
                    subexpansion.append(e_new)
                _.append(subexpansion)
            expansion = _

        return expansion

    # endregion

    # region evaluation

    def evaluate_energy(self, coords, order, charge=None, multiplicity=None, **opts):
        """
        `[E, dE/dx, ...]` on a flat batch `(nstruct, natoms, 3)` (Hessians are taken one structure at a time)
        """
        if order < 2 or len(coords) == 1:
            base_shape, coords, data = self.prep_eval(coords, order, charge=charge, multiplicity=multiplicity, **opts)
            return self.process_aimnet_derivs(base_shape, coords, data, 'energy', order, deriv_key='forces')
        return _stack_structures(
            self.evaluate_energy(c[np.newaxis], order, charge=charge, multiplicity=multiplicity, **opts)
            for c in coords
        )

    def evaluate_charges(self, coords, order, charge=None, multiplicity=None, **opts):
        """
        `[q, dq/dx, ...]` on a flat batch `(nstruct, natoms, 3)` (derivatives are taken one
        structure at a time: the padded per-atom autograd doesn't separate batched molecules)
        """
        if order < 1 or len(coords) == 1:
            base_shape, coords, data = self.prep_eval(coords, order, charge=charge, multiplicity=multiplicity,
                                                      keep_graph=order > 0, forces=False, hessian=False, **opts)
            # AIMNet2 calculator charges are already in elementary-charge units.
            return self.process_aimnet_derivs(
                base_shape, coords, data,
                'charges',
                order,
                property_shape=(coords.shape[-2] + 1,),
                output_shape=(coords.shape[-2],)
            )
        return _stack_structures(
            self.evaluate_charges(c[np.newaxis], order, charge=charge, multiplicity=multiplicity, **opts)
            for c in coords
        )

    polarizability_modes = ('coulomb', 'net_coulomb', 'total_energy')

    @classmethod
    def _validate_response_mode(cls, mode):
        if mode not in cls.polarizability_modes:
            raise ValueError(f"unknown AIMNet2 polarizability mode {mode!r}; choose {cls.polarizability_modes}")
        return mode

    @contextlib.contextmanager
    def _independent_charge_increment(self, delta):
        """Intervene before the last charge-conditioned pass, restoring on failure.

        Earlier hidden states remain on the native trajectory. This is a
        conditional energy surface, not a pretrained variational functional.
        The caller holds this backend's model lock throughout graph creation.
        """
        import types
        import torch
        model = self.model.model
        if isinstance(model, torch.jit.ScriptModule) or not hasattr(model, '_update_q') or not hasattr(model, 'mlps'):
            raise NotImplementedError("total_energy response needs a native, uncompiled AIMNet2 model with _update_q and mlps")
        expected = len(model.mlps)-1
        if expected < 1:
            raise NotImplementedError("total_energy response needs a charge update before the final neural pass")
        original = model._update_q
        had_override = '_update_q' in model.__dict__
        previous = model.__dict__.get('_update_q')
        count = [0]
        def update(instance, data, x, delta_q=True):
            data = original(data, x, delta_q=delta_q)
            count[0] += 1
            if count[0] == expected:
                q = data['charges']
                if q.numel() != self.natoms+1:
                    raise NotImplementedError("total_energy response currently requires one padded, single-channel charge vector; NSE spin channels are unsupported")
                data['charges'] = q+torch.cat((delta, delta.new_zeros(1))).reshape(q.shape)
            return data
        model._update_q = types.MethodType(update, model)
        try:
            yield
            if count[0] != expected:
                raise RuntimeError("AIMNet2 charge intervention did not reach the expected neural pass")
        finally:
            if had_override:
                model._update_q = previous
            else:
                delattr(model, '_update_q')

    def _charge_energy_graph(self, coords, mode, charge, multiplicity, **opts):
        import torch
        if mode == 'total_energy':
            parameter = next(self.model.model.parameters())
            qvar = torch.zeros(self.natoms, dtype=parameter.dtype, device=parameter.device, requires_grad=True)
            with self._independent_charge_increment(qvar):
                _, _, data = self.prep_eval(coords, 0, charge=charge, multiplicity=multiplicity,
                                           keep_graph=True, forces=False, hessian=False, **opts)
            return data['energy'].sum(), qvar, data
        _, _, data = self.prep_eval(coords, 0, charge=charge, multiplicity=multiplicity,
                                   keep_graph=True, forces=False, hessian=False, **opts)
        # Treat the exported charges as independent variables for explicit
        # electrostatics. This deliberately excludes the upstream neural path.
        qvar = data['charges'].detach().to(dtype=torch.float64).requires_grad_(True)
        if qvar.numel() != self.natoms+1:
            raise NotImplementedError("charge response needs one padded atomic charge vector")
        work = dict(data, charges=qvar)
        external = getattr(self.model, 'external_coulomb', None)
        outputs = getattr(self.model.model, 'outputs', None)
        children = [] if outputs is None else list(outputs.children())
        embedded_lr = [m for m in children if hasattr(m, 'coul_simple')]
        module = external if external is not None else (embedded_lr[0] if len(embedded_lr)==1 else None)
        if module is None or getattr(module, 'method', 'simple') != 'simple':
            raise NotImplementedError("charge response requires an accessible simple Coulomb module")
        energy = module.coul_simple(dict(work)).sum()
        if mode == 'net_coulomb':
            corrections = [m for m in children if type(m).__name__ == 'SRCoulomb']
            metadata = getattr(self.model, 'metadata', {})
            if metadata.get('coulomb_mode') == 'sr_embedded' and not corrections:
                raise NotImplementedError("embedded short-range Coulomb correction could not be isolated")
            for correction in corrections:
                partial = dict(work)
                partial.pop(correction.key_out, None)
                energy = energy+correction(partial)[correction.key_out].sum()
        return energy, qvar, data

    @staticmethod
    def _response_autograd(value, variable, create_graph=False):
        import torch
        if not value.requires_grad:
            return variable*0
        result = torch.autograd.grad(value, variable, retain_graph=True,
                                     create_graph=create_graph, allow_unused=True)[0]
        return variable*0 if result is None else result

    def _charge_potential_single(self, coords, coord_order, electrostatic_order,
                                 mode, charge, multiplicity, **opts):
        import torch
        with self._model_lock:
            energy, qvar, data = self._charge_energy_graph(coords, mode, charge, multiplicity, **opts)
            terms = [energy]
            if electrostatic_order:
                gradient = self._response_autograd(energy, qvar, create_graph=True).reshape(-1)[:self.natoms]
                terms.append(gradient)
                if electrostatic_order > 1:
                    hardness = torch.stack([self._response_autograd(g, qvar, create_graph=coord_order>0).reshape(-1)[:self.natoms]
                                            for g in gradient])
                    terms.append(hardness)
            result = []
            for value in terms:
                expansion = [value.detach().cpu().numpy()]
                if coord_order:
                    derivatives = [self._response_autograd(v, data['coord']).reshape(-1,3)[:self.natoms].reshape(-1)
                                   for v in value.reshape(-1)]
                    derivative = torch.stack(derivatives).reshape(tuple(value.shape)+(3*self.natoms,))
                    expansion.append(np.moveaxis(derivative.detach().cpu().numpy(), -1, 0))
                result.append(expansion)
        return result

    def evaluate_electrostatic_potential_derivatives(self, coords, coord_order=0, electrostatic_order=2,
                                                     charge=None, multiplicity=None,
                                                     polarizability_mode=None, **opts):
        """Independent-charge derivatives of the selected AIMNet2 energy.

        Returns ``[[E, dE/dR], [E_q, dE_q/dR], [E_qq, dE_qq/dR]]`` truncated to
        requested orders. Units are eV, elementary charge, and Angstroms. The
        total-energy mode intervenes before the final neural pass; the explicit
        Coulomb modes differentiate their native modules. No output keys or
        Coulomb-module settings are changed. Native charges need not be stationary.
        """
        if coord_order not in (0,1) or electrostatic_order not in (0,1,2):
            raise NotImplementedError("charge-energy expansions support coordinate orders 0/1 and charge orders 0/1/2")
        mode = self._validate_response_mode(self.polarizability_mode if polarizability_mode is None else polarizability_mode)
        charge, multiplicity = self.resolve_state(charge, multiplicity)
        batch, flat = self.prep_coords(coords)
        rows = [self._charge_potential_single(c, coord_order, electrostatic_order, mode, charge, multiplicity, **opts)
                for c in flat]
        return [[np.stack([row[q][k] for row in rows]).reshape(batch+rows[0][q][k].shape)
                 for k in range(coord_order+1)] for q in range(electrostatic_order+1)]

    def evaluate_charge_hardness(self, coords, coord_order=0, **opts):
        """``[E_qq, dE_qq/dR]`` in native eV/e^2 and Angstrom units."""
        return self.evaluate_electrostatic_potential_derivatives(coords, coord_order, 2, **opts)[2]

    def evaluate_polarizability(self, coords, coord_order=0, *, polarizability_mode=None,
                                response_solver=None, allow_indefinite=None, stability_tolerance=None,
                                return_diagnostics=False, charge=None, multiplicity=None, **opts):
        """Conserved-charge polarizability in atomic units, derivatives per Angstrom.

        ``coulomb`` uses the previous external-module control; ``net_coulomb``
        includes embedded short-range corrections; ``total_energy`` includes the
        downstream learned energy on a conditional charge surface. The latter is
        experimental: native AIMNet2 charges are not variational minimizers.
        Singular kernels always fail. Unstable kernels require explicit opt-in.
        Diagnostics are available here without changing the standard property API.
        """
        from McUtils.Data import UnitsData
        mode = self.polarizability_mode if polarizability_mode is None else polarizability_mode
        terms = self.evaluate_electrostatic_potential_derivatives(coords, coord_order, 2,
            charge=charge, multiplicity=multiplicity, polarizability_mode=mode, **opts)
        batch, flat = self.prep_coords(coords)
        positions = flat.reshape(batch+(self.natoms,3))
        expansion, diagnostics = FluctuatingChargeResponse.constrained_polarizability(
            positions, terms[2][0], terms[2][1] if coord_order else None,
            solver=self.response_solver if response_solver is None else response_solver,
            allow_indefinite=self.allow_indefinite if allow_indefinite is None else allow_indefinite,
            stability_tolerance=self.stability_tolerance if stability_tolerance is None else stability_tolerance,
            return_diagnostics=True)
        # All derivative orders keep native coordinate axes here; Molecools
        # converts each derivative axis to Bohr exactly once.
        factor = UnitsData.convert('Angstroms','BohrRadius')**2/UnitsData.convert('ElectronVolts','Hartrees')
        expansion = [e*factor for e in expansion]
        if return_diagnostics:
            Z = np.linalg.svd(np.ones((1,self.natoms)),full_matrices=True)[2][1:].T
            K = Z.T@terms[2][0]@Z
            g = np.einsum('na,...n->...a',Z,terms[1][0])
            shift = -np.einsum('na,...a->...n',Z,np.linalg.solve(K,g[...,None])[...,0])
            diagnostics.update(polarizability_mode=mode,charge_gradient=terms[1][0],
                constrained_gradient_norm=np.linalg.norm(g,axis=-1),linearized_zero_field_charge_shift=shift,
                hardness_units='eV/e^2',charge_gradient_units='eV/e',polarizability_units='atomic units',
                coordinate_derivative_units='per Angstrom',
                conditional_energy=(mode=='total_energy'))
            return expansion, diagnostics
        return expansion

    def evaluate_dipole(self, coords, order=0, charge=None, multiplicity=None, **opts):
        """Native charge dipole in e Bohr, coordinate derivatives per Angstrom.

        No charge re-equilibration is implied. Charged-system dipoles use the
        supplied coordinate origin. This agrees with AIMNet2DipoleEvaluator.
        """
        from McUtils.Data import UnitsData
        batch, flat = self.prep_coords(coords)
        positions = flat.reshape(batch+(self.natoms,3))
        charges = self.evaluate_property(positions, 'charges', order, charge=charge, multiplicity=multiplicity, **opts)
        result = [np.einsum('...n,...nj->...j', charges[0],positions)]
        if order:
            dx = np.eye(3*self.natoms).reshape(3*self.natoms,self.natoms,3)
            result.append(np.einsum('...kn,...nj->...kj',charges[1],positions)+np.einsum('...n,knj->...kj',charges[0],dx))
        return [e*UnitsData.convert('Angstroms','BohrRadius') for e in result]

    def evaluate_field_response(self, coords, coord_order=0, field_order=2, charge=None, multiplicity=None,
                                polarizability_mode=None, response_solver=None, allow_indefinite=None,
                                stability_tolerance=None, **opts):
        """``[native_dipole_expansion, polarizability_expansion][:field_order]``.

        Property values are atomic units and nuclear derivative axes are in
        Angstroms. Selecting a curvature mode changes alpha, not native charges.
        """
        if field_order not in (0,1,2):
            raise NotImplementedError("field response supports orders 0/1/2")
        if field_order == 0:
            return []
        mu = self.evaluate_dipole(coords, coord_order, charge=charge, multiplicity=multiplicity, **opts)
        if field_order == 1:
            return [mu]
        alpha = self.evaluate_polarizability(coords, coord_order, charge=charge, multiplicity=multiplicity,
            polarizability_mode=polarizability_mode,response_solver=response_solver,
            allow_indefinite=allow_indefinite,stability_tolerance=stability_tolerance,**opts)
        return [mu,alpha]

    def evaluate_properties(self, coords, orders, charge, multiplicity, **opts):
        response_names = ('polarizability_mode','response_solver','allow_indefinite','stability_tolerance')
        response_opts = {k:opts.pop(k) for k in response_names if k in opts}
        out = {}
        for prop, order in orders.items():
            if prop == 'energy':
                out[prop] = self.evaluate_energy(coords, order, charge=charge, multiplicity=multiplicity, **opts)
            elif prop == 'charges':
                out[prop] = self.evaluate_charges(coords, order, charge=charge, multiplicity=multiplicity, **opts)
            elif prop == 'dipole':
                out[prop] = self.evaluate_dipole(coords, order, charge=charge, multiplicity=multiplicity, **opts)
            elif prop == 'polarizability':
                out[prop] = self.evaluate_polarizability(coords, order, charge=charge, multiplicity=multiplicity,
                                                       **response_opts, **opts)
            else:
                raise ValueError(f"unknown property {prop!r}")
        return out


    # endregion


@ElectronicStructureBackend.register('hipnn')
class HIPNNBackend(ElectronicStructureBackend):
    """
    A `hippynn` model loaded from a training directory, with energies (`energy_key`, gradients
    from `gradient_key`, higher derivatives by autograd) and dipoles (`dipole_key`).
    """
    distance_units = 'Angstroms'
    property_units = {
        'energy': 'Kilocalories/Mole',
        'dipole': ('ElementaryCharge', 'Angstroms'),
    }
    analytic_derivative_orders = {
        'energy': 1,
        'dipole': 0,
        'polarizability': 1,  # charge-equilibration models; see `evaluate_field_response`
    }
    property_shapes = {'dipole': (3,), 'polarizability': (3, 3)}
    energy_key = 'energies'
    gradient_key = 'Grad'
    dipole_key = 'dipole'
    dipole_gradient_key = 'dipole_grad'

    def __init__(self, atoms, model_dir,
                 energy_key=dev.default,
                 gradient_key=dev.default,
                 dipole_key=dev.default,
                 charge=None, multiplicity=None, device=None, quiet=True):
        """
        :param model_dir: the directory `hippynn` saved the experiment to
        :param energy_key: the graph node holding the energy (default `'energies'`)
        :param gradient_key: the graph node holding its gradient (default `'Grad'`; `None` to use autograd)
        :param dipole_key: the graph node holding the dipole (default `'dipole'`)
        """
        super().__init__(atoms, charge=charge, multiplicity=multiplicity, quiet=quiet)
        self.model_dir = model_dir
        self.model = self.setup_model(model_dir, device=device)
        if not dev.is_default(energy_key, allow_None=False):
            self.energy_key = energy_key
        if not dev.is_default(gradient_key, allow_None=False):
            self.gradient_key = gradient_key
        if not dev.is_default(dipole_key, allow_None=False):
            self.dipole_key = dipole_key

    @classmethod
    def handle_specialization(cls, tag):
        return {'model_dir': tag}

    @classmethod
    def setup_model(cls, model_dir, *, device=None, **opts):
        import torch
        import hippynn.graphs
        import hippynn.experiment.serialization
        cur_dir = os.getcwd()

        device = resolve_torch_device(device)
        try:
            os.chdir(model_dir)
            with torch.no_grad():
                model = hippynn.experiment.serialization.load_model_from_cwd(model_device=device)
        finally:
            os.chdir(cur_dir)

        predictor = hippynn.graphs.Predictor.from_graph(model)
        return predictor

    def print_model_properties(self):
        self.model.graph.print_structure()

    def enable_charge_equilibration_outputs(self):
        """
        Rebuild the predictor so it also exposes the charge-equilibration (`ChEQ`) Coulomb energy
        and its inputs, for fluctuating-charge responses.
        """
        import hippynn.graphs
        predictor = hippynn.graphs.Predictor.from_graph(self.model.graph,
                                                        additional_outputs=[
                                                            'ChEQ.coul_energy'
                                                        ]
                                                        )
        cheq = predictor.graph.node_from_name('ChEQ')
        predictor.outputs.extend(cheq.parents[-2:])
        self.model = predictor

    @staticmethod
    def autodiff(expr, coord_list, pad_dim, create_graph=False, retain_graph=False):
        import torch
        shape = coord_list.shape + expr.shape[1:]
        grads = []
        npad = len(pad_dim)
        rav_shape = tuple(
            (expr.shape[1+2*i]*expr.shape[2+2*i])
            for i in range((expr.ndim - 1 - npad) // 2)
        )
        cache = {}
        if len(rav_shape) > 0:
            inds = np.array(np.unravel_index(np.arange(np.prod(expr.shape[1:-npad], dtype=int)), rav_shape)).T
            shinds = np.sort(inds, axis=1)
            for n,subexpr in enumerate(expr):
                for i,_f in enumerate(subexpr.flatten()):
                    ravioli = tuple(inds[i])
                    key = tuple(shinds[i])
                    if ravioli == key:
                        g = torch.autograd.grad(_f,
                                                coord_list,
                                                retain_graph=True,
                                                create_graph=create_graph)
                        g = g[0][n]
                        grads.append(g)
                        cache[key] = g
                    else:
                        grads.append(cache[key])
        else:
            for n,_f in enumerate(expr):
                g = torch.autograd.grad(_f,
                                        coord_list,
                                        retain_graph=True,
                                        create_graph=create_graph)[0]
                grads.append(g[n])

        deriv = torch.stack(grads).view(shape)
        shape_tuple = (slice(None),)
        return deriv, shape_tuple

    def process_derivatives(self, expr, coords, order):
        terms = [(expr, slice(None,))]
        pad_dim = expr.shape[1:]
        for o in range(1, order + 1):
            terms.append(
                self.autodiff(terms[-1][0],
                              coords,
                              pad_dim,
                              create_graph=(o < order),
                              retain_graph=(o < order)
                              )
            )
        return [
            deriv.__getitem__(subshape)
            for deriv, subshape in terms
        ]

    def process_results(self, base_shape, coords, outputs, order,
                        property_key=None,
                        gradient_key=None,
                        property_shape=(),
                        output_shape=None,
                        **etc):
        if property_key is None:
            property_key = self.energy_key
        property_shape = tuple(property_shape)
        terms = [outputs[property_key]]
        if order > 0:
            if gradient_key is not None:
                g = outputs[gradient_key]
                terms.append(g)
                order = order - 1
            if order > 0:
                terms.extend(
                    self.process_derivatives(
                        terms[-1],
                        coords,
                        order
                    )[1:]
                )

        n = coords.shape[-1] * coords.shape[-2]
        if output_shape is None:
            output_shape = property_shape
        else:
            output_shape = tuple(output_shape)
        return [
            e.detach().numpy().reshape(base_shape + (n,)*i + output_shape)
            for i,e in enumerate(terms)
        ]

    def prep_eval(self, coords, order, property_key=dev.default, gradient_key=dev.default, **opts):
        """
        Run the predictor on `coords` (`(..., natoms, 3)`, Angstrom), adding `property_key` and
        `gradient_key` to its outputs if needed.

        :return: `(base_shape, torch_coords, outputs)`
        """
        import torch

        if dev.is_default(property_key, allow_None=False):
            property_key = self.energy_key
        if dev.is_default(gradient_key, allow_None=False):
            gradient_key = self.gradient_key

        base_shape = coords.shape[:-2]
        coords = coords.reshape((-1,) + coords.shape[-2:])

        torch_coords = torch.tensor(coords, dtype=torch.float32, device=self.model.model_device)
        arg_dict = {
            'coordinates': torch_coords,
            'species': torch.tensor(
                np.repeat(np.array([self.numbers]), coords.shape[0], axis=0),
                dtype=torch.int64, device=self.model.model_device
            )
        }

        req_grad = self.model.requires_grad
        outputs = None
        output_names = None
        output_dbnames = None
        try:
            self.model.requires_grad = order > 0
            if property_key is not None and property_key not in self.model.out_names:
                prop = self.model.graph.node_from_name(property_key)
                prop.bname = prop.db_name
                if outputs is None:
                    outputs = list(self.model.outputs)
                    output_names = list(self.model.out_names)
                    output_dbnames = list(self.model.out_dbnames)
                self.model.add_output(prop)
            if gradient_key is not None and gradient_key not in self.model.out_names:
                prop = self.model.graph.node_from_name(gradient_key)
                prop.bname = prop.db_name
                if outputs is None:
                    outputs = list(self.model.outputs)
                    output_names = list(self.model.out_names)
                    output_dbnames = list(self.model.out_dbnames)
                self.model.add_output(gradient_key)

            with quiet_mode(self.quiet):
                with torch.jit.optimized_execution(False):
                    data = self.model(**arg_dict, **opts)
        finally:
            self.model.requires_grad = req_grad
            if outputs is not None:
                self.model.outputs[:] = outputs
                self.model.out_names[:] = output_names
                self.model.out_dbnames[:] = output_dbnames

        return base_shape, torch_coords, data

    def evaluate_energy(self, coords, order, **opts):
        if order < 2 or len(coords) == 1:
            base_shape, tcoords, data = self.prep_eval(coords, order, **opts)
            return self.process_results(base_shape, tcoords, data, order,
                                        property_key=self.energy_key, gradient_key=self.gradient_key)
        return _stack_structures(self.evaluate_energy(c[np.newaxis], order, **opts) for c in coords)

    def evaluate_dipole(self, coords, order, **opts):
        base_shape, tcoords, data = self.prep_eval(coords, order, property_key=self.dipole_key, gradient_key=None, **opts)
        return self.process_results(base_shape, tcoords, data, order,
                                    property_key=self.dipole_key,
                                    gradient_key=self.dipole_gradient_key,
                                    property_shape=(tcoords.shape[-1],))

    def evaluate_field_response(self, coords, coord_order=0, field_order=2, charge=None, multiplicity=None, **opts):
        # The pre-migration `HIPNNDipolePolarizabilityEvaluator` called AIMNet2-only machinery
        # (`process_aimnet_derivs`, `model.outputs.lrcoulomb`) on a HIPNN predictor, so it never ran.
        # Getting the ChEQ hardness/electronegativity derivatives out of a hippynn graph still needs
        # to be written.
        raise NotImplementedError("fluctuating-charge responses aren't implemented for HIPNN models yet")

    def evaluate_properties(self, coords, orders, charge, multiplicity, **opts):
        out = {}
        for prop, order in orders.items():
            if prop == 'energy':
                out[prop] = self.evaluate_energy(coords, order, **opts)
            elif prop == 'dipole':
                out[prop] = self.evaluate_dipole(coords, order, **opts)
            elif prop == 'polarizability':
                out[prop] = self.evaluate_field_response(coords, order, 2, charge=charge, multiplicity=multiplicity, **opts)[1]
            else:
                raise ValueError(f"unknown property {prop!r}")
        return out


@ElectronicStructureBackend.register('ase')
class ASECalculatorBackend(ElectronicStructureBackend):
    """
    Any ASE calculator. Energies come with forces and, when the calculator provides one,
    Hessians (see `hessian_method`; otherwise the evaluator finite-differences the forces);
    any other result the calculator produces (`'charges'`, `'dipole'`, model-specific
    keys) is available without derivatives, and is computed in the same calculator pass as the
    energy and forces.
    """
    distance_units = 'Angstroms'
    default_multiplicity = 1
    property_units = {
        'energy': 'ElectronVolts',
        'charges': 'ElementaryCharge',
        'dipole': ('ElementaryCharge', 'Angstroms'),
    }
    analytic_derivative_orders = {
        'energy': 2,
    }
    property_shapes = {
        'charges': lambda n: (n,),
        'dipole': (3,),
    }
    hessian_method = None  # `None`: `ASEMolecule.default_hessian_methods`

    def __init__(self, atoms, charge=None, multiplicity=None, quiet=True, calculator=None, info=None, calc=None,
                 hessian_method=None,
                 **calculator_settings):
        """
        :param calculator: an ASE calculator (built by `setup_calculator(**calculator_settings)` if not given)
        :param info: extra entries for the ASE `Atoms.info` dict (charge and spin are set from the state)
        :type info: dict | None
        :param calc: an alias for `calculator`
        :param hessian_method: how to get an analytic Hessian from the calculator: a method name
          (called with the `Atoms`), a calculator property name, a callable `f(calc, atoms)`, or a
          sequence of these tried in order; `None` tries `get_hessian` and then the `'hessian'`
          property; `False` never asks for one. When none is available the energy's analytic
          derivative order drops to 1 and the evaluator finite-differences the forces. An explicitly
          given method that the calculator does not provide is an error.
        :type hessian_method: str | Callable | Sequence | bool | None
        """
        super().__init__(atoms, charge=charge, multiplicity=multiplicity, quiet=quiet)
        if calculator is None:
            calculator = calc
        if calculator is None:
            calculator = self.setup_calculator(**calculator_settings)
        elif len(calculator_settings) > 0:
            raise ValueError(f"got calculator settings {list(calculator_settings)} along with a calculator")
        self.model = calculator
        self.info = {} if info is None else dict(info)
        if hessian_method is not None:
            self.hessian_method = hessian_method
        self._hessian_function = None
        if self.hessian_method not in (None, True, False) and self.hessian_function is None:
            raise ValueError(f"{type(self.model).__name__} provides no Hessian via {self.hessian_method!r}")

    @classmethod
    def setup_calculator(cls, **settings):
        raise ValueError(f"{cls.__name__} needs an ASE `calculator`")

    @property
    def calculator(self):
        return self.model

    @property
    def hessian_function(self):
        """
        The calculator's Hessian as a function of the `Atoms` (`None` if it has none), resolved
        from `hessian_method` by `ASEMolecule.resolve_hessian_function`.
        """
        if self._hessian_function is None:
            from McUtils.ExternalPrograms import ASEMolecule
            self._hessian_function = ASEMolecule.resolve_hessian_function(self.model, self.hessian_method)
        return self._hessian_function

    def get_analytic_derivative_order(self, prop):
        # anything else the calculator returns is available, without derivatives
        order = self.analytic_derivative_orders.get(prop, 0)
        if prop == 'energy' and order > 1 and self.hessian_function is None:
            order = 1
        return order

    def prep_ase(self, coords, charge=None, multiplicity=None, info=None):
        """
        An `ASEMolecule` at `coords` with this backend's calculator attached.
        """
        from McUtils.ExternalPrograms import ASEMolecule
        charge, multiplicity = self.resolve_state(charge, multiplicity)
        return ASEMolecule.from_coords(
            self.atoms,
            coords.reshape((-1,) + coords.shape[-2:])[0],
            calculator=self.model,
            charge=charge,
            spin=multiplicity,
            info=dict(self.info, **({} if info is None else info))
        )

    def calculate_results(self, coords, keys, charge=None, multiplicity=None, info=None):
        """
        The calculator's raw `results` for `keys` at each structure of `coords`.

        :param coords: `(..., natoms, 3)`, Angstrom
        :return: arrays keyed by result name, with the leading batch shape of `coords`
        :rtype: dict
        """
        coords = np.asanyarray(coords, dtype=float)
        base_shape = coords.shape[:-2]
        flat = coords.reshape((-1,) + coords.shape[-2:])
        mol = self.prep_ase(flat, charge=charge, multiplicity=multiplicity, info=info)
        res = mol.calculate_props(list(keys), geoms=flat)
        return {k: v.reshape(base_shape + v.shape[1:]) for k, v in res.items()}

    def evaluate_properties(self, coords, orders, charge, multiplicity, info=None, **opts):
        e_order = orders.get('energy')
        others = [p for p in orders if p != 'energy']
        out = {}
        nstruct = coords.shape[0]
        ncoord = 3 * self.natoms
        if e_order is not None and e_order > 1:
            mol = self.prep_ase(coords, charge=charge, multiplicity=multiplicity, info=info)
            hessian_function = self.hessian_function
            out['energy'] = list(mol.calculate_energy(
                coords, order=e_order,
                hessian_func_attr=None if hessian_function is None else (lambda calc, atoms: hessian_function(atoms))
            ))
            keys = others
        else:
            keys = list(others)
            if e_order is not None:
                keys = ['energy'] + keys
                if e_order > 0:
                    keys.append('forces')
        if len(keys) > 0:
            res = self.calculate_results(coords, keys, charge=charge, multiplicity=multiplicity, info=info)
            if 'energy' not in out and e_order is not None:
                out['energy'] = [np.asanyarray(res['energy']).reshape(nstruct)]
                if e_order > 0:
                    out['energy'].append(-res['forces'].reshape(nstruct, ncoord))
            for p in others:
                out[p] = [res[p]]
        return out


@ElectronicStructureBackend.register('mace')
class MACEBackend(ASECalculatorBackend):
    """
    MACE foundation models through `mace.calculators` (`'extra_large'` = MACE-OMOL by default)
    """
    model_types = {
        'extra_large':'omol/extra_large',
        "small":'off/small',
        "medium":'off/medium',
        "large":'off/large',
        'anicc':'anicc/none',
        'off':'off/large',
        'mp':'mp/medium-mpa-0',
        'polar':'polar/polar-1-l'
    }
    # Retain one calculator per configuration: rebuilding MACE models can exhaust memory.
    _mace_cache = {}
    _mace_cache_lock = threading.RLock()

    @classmethod
    def _mace_setting_key(cls, value):
        """Snapshot common model settings into immutable, type-preserving cache keys.

        Mapping order and array layout do not affect reuse. Unsupported unhashable
        objects raise TypeError so that setup can safely bypass the cache.
        """
        value_type = type(value)
        if value_type is dict:
            return (value_type, frozenset(
                (cls._mace_setting_key(k), cls._mace_setting_key(v))
                for k, v in value.items()
            ))
        elif value_type in (list, tuple):
            return (value_type, tuple(cls._mace_setting_key(v) for v in value))
        elif value_type in (set, frozenset):
            return (value_type, frozenset(cls._mace_setting_key(v) for v in value))
        elif value_type is np.ndarray:
            if value.dtype.hasobject:
                raise TypeError("object arrays cannot be used as MACE cache keys")
            return (value_type, value.dtype, value.shape, value.tobytes())
        else:
            hash(value)
            return (value_type, value)

    @classmethod
    def handle_specialization(cls, tag):
        return {'model': tag}

    @classmethod
    def _overload_mace_modeldir(cls, root_dir):
        if root_dir is None:
            root_dir = os.environ.get("MODEL_CACHE_DIR")
        if root_dir is not None:
            root_dir = os.fspath(root_dir)
        return environment_override(XDG_CACHE_HOME=root_dir)

    @classmethod
    def setup_calculator(cls, model='extra_large', model_type=None, device=None, model_dir=None, **settings):
        model = os.fspath(model)
        if model_type is None:
            model = model.lower()
            model = cls.model_types.get(model, model)
            if '/' not in model or os.path.isabs(model):
                raise ValueError("set model_type when supplying a MACE checkpoint path or an unqualified model")
            model_type, model = model.split('/', 1)
        # Serialize lookup and construction, including their process-wide output and
        # environment overrides, so simultaneous callers cannot load duplicate models.
        with cls._mace_cache_lock:
            if isinstance(model_type, str):
                with quiet_mode():
                    if model_type == 'omol':
                        from mace.calculators import mace_omol as model_type
                    elif model_type == 'mp':
                        from mace.calculators import mace_mp as model_type
                    elif model_type == 'anicc':
                        from mace.calculators import mace_anicc as model_type
                    elif model_type == 'polar':
                        from mace.calculators import mace_polar as model_type
                    elif model_type == 'off':
                        from mace.calculators import mace_off as model_type
                    else:
                        import mace.calculators
                        model_type = getattr(mace.calculators, model_type)

            device = resolve_torch_device(device)
            with quiet_mode(), cls._overload_mace_modeldir(model_dir):
                cache_root = os.path.abspath(os.environ.get(
                    'XDG_CACHE_HOME', os.path.join(os.path.expanduser('~'), '.cache')
                ))
                try:
                    cache_key = (model_type, model, str(device), cache_root, cls._mace_setting_key(settings))
                    hash(cache_key)
                except (TypeError, RecursionError):
                    cacheable = False
                else:
                    cacheable = True
                if not cacheable or cache_key not in cls._mace_cache:
                    calc = model_type(model=model, device=device, **settings)
                    if cacheable:
                        cls._mace_cache[cache_key] = calc
                else:
                    calc = cls._mace_cache[cache_key]

        return calc


@ElectronicStructureBackend.register('mace-polar')
@ElectronicStructureBackend.register('mace_polar')
class MACEPolarBackend(MACEBackend):
    """
    MACE-POLAR: energies plus the Gaussian-smeared atomic multipoles it predicts
    (`density_coefficients`, real `m = -l..l` moments in e Angstrom^l in the `graph_longrange`
    GTO normalization) and their spin channels (`spin_charge_density`), with smearing width
    `smearing` (Angstrom).
    """
    model_types = {
        'small': 'polar-1-s',
        'medium': 'polar-1-m',
        'large': 'polar-1-l',
    }
    default_model = 'polar-1-l'
    property_units = dict(
        ASECalculatorBackend.property_units,
        density_coefficients=None,  # e Angstrom^l per l
        spin_charge_density=None,
        electrostatic_energy='ElectronVolts',
    )
    property_shapes = dict(ASECalculatorBackend.property_shapes)

    def __init__(self, atoms, model=None, charge=None, multiplicity=None, external_field=None,
                 calculator=None, device=None, model_dir=None, default_dtype='float64', quiet=True,
                 smearing=None, info=None, **settings):
        """
        :param model: `'polar-1-s'`/`'polar-1-m'`/`'polar-1-l'` (or `'small'`/`'medium'`/`'large'`)
        :param external_field: uniform external field (`atoms.info["external_field"]`), in the model's native units
        :param calculator: an existing MACE-POLAR ASE calculator to reuse
        :param smearing: override for the model's smearing width (Angstrom)
        """
        if calculator is None:
            if model is None:
                model = self.default_model
            model = self.model_types.get(model, model)
            settings = dict(settings, model=f'polar/{model}', device=device, model_dir=model_dir, default_dtype=default_dtype)
        super().__init__(atoms, calculator=calculator, charge=charge, multiplicity=multiplicity, quiet=quiet,
                         info=info, **settings)
        self.external_field = None if external_field is None else np.asanyarray(external_field, dtype=float)
        if self.external_field is not None:
            self.info['external_field'] = list(self.external_field)
        self._smearing = smearing

    @classmethod
    def handle_specialization(cls, tag):
        return {'model': tag}

    @property
    def model_smearing(self):
        """the smearing width the loaded model uses (Angstrom)"""
        models = getattr(self.model, 'models', None)
        if models:
            return getattr(models[0], 'atomic_multipoles_smearing_width', None)
        return None

    @property
    def smearing(self):
        """the smearing width in use (Angstrom): the override, else the model's"""
        return self._smearing if self._smearing is not None else self.model_smearing

    polar_properties = ('energy', 'density_coefficients')

    def evaluate_polar_properties(self, coords, properties=None, charge=None, multiplicity=None):
        """
        Runs the MACE-POLAR calculator and returns its raw results.

        :param coords: nuclear coordinates, `(..., natoms, 3)`, in Angstrom
        :param properties: calculator result keys (e.g. `'electrostatic_energy'`, `'spin_charge_density'`, `'dipole'`)
        :param charge: total charge override for this call
        :param multiplicity: spin multiplicity override for this call
        :return: arrays keyed by property, each with the leading batch shape of `coords`
        :rtype: dict
        """
        if properties is None:
            properties = self.polar_properties
        return self.calculate_results(coords, properties, charge=charge, multiplicity=multiplicity)


@ElectronicStructureBackend.register('uma')
class UMABackend(ASECalculatorBackend):
    """
    FAIRChem UMA models (`'uma-s-1p2'` on the `omol` task by default)
    """
    model_types = {
        'medium':'uma-m-1p1/omol',
        'small':'uma-s-1p2/omol',
        'crystals':'uma-s-1p2/omc',
        'crystals/small':'uma-s-1p2/omc',
        'crystals/medium':'uma-m-1p1/omc',
        'inorganics/small':'uma-s-1p2/omat',
        'inorganics/medium':'uma-m-1p1/omat',
    }

    @classmethod
    def handle_specialization(cls, tag):
        return {'model': tag}

    @classmethod
    def setup_calculator(cls, model="uma-s-1p2",
                         device=None, task_name=None, model_dir=None,
                         login=None,
                         hf_token=None,
                         predict_unit_options=None,
                         enable_hessians=True,
                         **settings):
        """
        :param enable_hessians: give the calculator a `get_hessian` that predicts analytic
          Hessians (fairchem's `predict_untrained_hessian` for `task_name`). FAIRChem computes every
          enabled property on every call, so the Hessian comes from a second predict unit built on
          the first Hessian request (uncompiled, since fairchem's compiled models don't support the
          double backward pass); energy and force calls cost the same as without it. With
          `False`, Hessians are finite differences of the forces.
        :type enable_hessians: bool
        """
        from fairchem.core import pretrained_mlip, FAIRChemCalculator

        if login is None:
            if hf_token is None:
                hf_token = os.environ.get("HF_TOKEN")
            login = hf_token is not None
        if login:
            hf_authenticate(hf_token)

        model = cls.model_types.get(model, model)
        if task_name is None:
            if '/' in model:
                model, task_name = model.split('/', 1)
            else:
                task_name = 'omol'

        if predict_unit_options is None:
            predict_unit_options = {}
        predict_unit_options = predict_unit_options.copy()
        if model_dir is None:
            model_dir = os.environ.get("MODEL_CACHE_DIR")
        if model_dir is not None and 'cache_dir' not in predict_unit_options:
            predict_unit_options['cache_dir'] = os.path.join(model_dir, 'fairchem')

        model = model.lower()
        with quiet_mode():
            if 'device' not in predict_unit_options:
                device = resolve_torch_device(device)
                predict_unit_options['device'] = device
            predictor = pretrained_mlip.get_predict_unit(model, **predict_unit_options)
            if enable_hessians:
                def hessian_predict_unit(model=model, task_name=task_name, options=predict_unit_options):
                    import dataclasses
                    from fairchem.core.units.mlip_unit.api.inference import guess_inference_settings
                    options = dict(options)
                    base = guess_inference_settings(options.get('inference_settings', 'default'))
                    options['inference_settings'] = dataclasses.replace(
                        base,
                        predict_untrained_hessian=set(base.predict_untrained_hessian) | {task_name},
                        compile=False  # compiled backward graphs can't be differentiated again
                    )
                    with quiet_mode():
                        return pretrained_mlip.get_predict_unit(model, **options)
                calc = get_fairchem_hessian_calculator_type()(predictor, task_name=task_name,
                                                              hessian_predict_unit=hessian_predict_unit,
                                                              **settings)
            else:
                calc = FAIRChemCalculator(predictor, task_name=task_name, **settings)

        return calc


_fairchem_hessian_calculator_type = None
def get_fairchem_hessian_calculator_type():
    """
    A `FAIRChemCalculator` subclass with `get_hessian(atoms)`, which `UMABackend` builds when
    `enable_hessians` is set (defined on first use so fairchem is only imported when needed)
    """
    global _fairchem_hessian_calculator_type
    if _fairchem_hessian_calculator_type is None:
        from fairchem.core import FAIRChemCalculator

        class FAIRChemHessianCalculator(FAIRChemCalculator):
            """
            Energies and forces as usual; analytic Hessians from a second predict unit with Hessian
            prediction on, made by `hessian_predict_unit()` on the first `get_hessian` call
            """
            def __init__(self, predict_unit, task_name=None, hessian_predict_unit=None, **opts):
                super().__init__(predict_unit, task_name=task_name, **opts)
                self.hessian_predict_unit = hessian_predict_unit
                self._hessian_calculator = None

            @property
            def hessian_calculator(self):
                if self._hessian_calculator is None:
                    self._hessian_calculator = FAIRChemCalculator(self.hessian_predict_unit(),
                                                                  task_name=self.task_name)
                return self._hessian_calculator

            def get_hessian(self, atoms=None):
                if atoms is None:
                    atoms = self.atoms
                return self.hessian_calculator.get_property('hessian', atoms)

        _fairchem_hessian_calculator_type = FAIRChemHessianCalculator
    return _fairchem_hessian_calculator_type


@ElectronicStructureBackend.register('upet')
class UPETBackend(ASECalculatorBackend):
    """
    UPET (PET-MAD and relatives) models through `upet.calculator`
    """
    model_types = {
        # --- Current / recommended ---
        "mad": "pet-mad-s",
        "mad-xs": "pet-mad-xs",

        "oam": "pet-oam-xl",
        "oam-l": "pet-oam-l",

        "omat-xs": "pet-omat-xs",
        "omat-s": "pet-omat-s",
        "omat-m": "pet-omat-m",
        "omat-l": "pet-omat-l",
        "omat-xl": "pet-omat-xl",

        "omatpes": "pet-omatpes-l",

        "spice": "pet-spice-s",
        "spice-l": "pet-spice-l",

        # --- Legacy ---
        "omad-xs": "pet-omad-xs",
        "omad-s": "pet-omad-s",
        "omad-l": "pet-omad-l",
    }

    @classmethod
    def handle_specialization(cls, tag):
        return {'model': tag}

    @classmethod
    def setup_calculator(cls, model="pet-mad-s", device=None, version=None, login=None,
                         hf_token=None,
                         model_dir=None,
                         **settings):
        from upet.calculator import UPETCalculator

        if model_dir is None:
            model_dir = os.environ.get("MODEL_CACHE_DIR")

        model = cls.model_types.get(model, model)
        if version is None:
            if '/' in model:
                model, version = model.split('/', 1)
            else:
                version = 'lastest'

        with environment_override(HF_HUB_CACHE=model_dir):
            if login is None:
                if hf_token is None:
                    hf_token = os.environ.get("HF_TOKEN")
                login = hf_token is not None
            if login:
                hf_authenticate(hf_token)

            model = model.lower()
            with quiet_mode():
                if device is None:
                    device = resolve_torch_device(device)
                calc = UPETCalculator(model=model, version=version, device=device, **settings)

        return calc


@ElectronicStructureBackend.register('orb')
class OrbBackend(ASECalculatorBackend):
    """
    Orb models through `orb_models` (`'omol'` = `orbmol-v3-conservative-omol` by default)
    """
    model_types = {
        'v1':"orbmol-v1-conservative",
        'v2':"orbmol-v2",
        'omol':"orbmol-v3-conservative-omol",
        'v3':"orbmol-v3-conservative-omol",
        'v3-direct':"orbmol-v3-direct-omol",
        'v1-direct':"orbmol-v1-direct",
        'omat':"orb-v3-conservative-inf-omat",
        'v3-omat':"orb-v3-conservative-inf-omat",
        'v3-omat-direct':"orb-v3-direct-inf-omat",
        'v3-omat20':"orb-v3-conservative-20-omat",
        'v3-omat20-direct':"orb-v3-direct-20-omat",
        'd3':"separate-d3-5layer",
        'd3-3layer':"separate-d3-3layer",
        'd4':"separate-d3-5layer",
        'd4-3layer':"separate-d4-3layer"
    }

    @classmethod
    def handle_specialization(cls, tag):
        return {'model': tag}

    @classmethod
    def setup_calculator(cls, model='omol', device=None, version=None, login=None, **model_opts):
        from orb_models.forcefield import pretrained, ORB_PRETRAINED_MODELS
        from orb_models.forcefield.inference.calculator import ORBCalculator

        model = cls.model_types.get(model, model)
        model = ORB_PRETRAINED_MODELS.get(cls.model_types.get(model, model), model)

        device = "cpu"  # or device="cuda"
        orbff, atoms_adapter = ORB_PRETRAINED_MODELS[model](
            device=device,
            **model_opts,
        )

        calc = ORBCalculator(orbff, atoms_adapter=atoms_adapter, device=device)
        return calc
