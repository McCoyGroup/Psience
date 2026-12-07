"""Reevaluate the cached, finite-constraint bath Hamiltonians with Psience."""
from pathlib import Path
import json, time
import numpy as np
import McUtils.Numputils as nput
from McUtils.Data import UnitsData
from McUtils.Scaffolding import NumpyTreeArchive
from Psience.Molecools import Molecule
from Psience.Modes import NormalModes
from Psience.VPT2 import VPTRunner


def load_inputs(directory='data'):
    directory = Path(directory)
    molecule = json.loads((directory / 'molecule.json').read_text())
    data = NumpyTreeArchive.load(directory / 'bath_force_fields.npz').unpack()
    reference = json.loads((directory / 'reference_results.json').read_text())
    return molecule, data, reference


def make_molecule(source, coordinates=None, constrained=True):
    internals = {'zmatrix': source['zmatrix']}
    if constrained:
        internals['constraints'] = [tuple(source['torsion_atoms'])]
    return Molecule(source['atoms'], source['coordinates'] if coordinates is None else coordinates,
        bonds=[(int(i), int(j), order) for i, j, order in source['bonds']],
        charge=0, spin=1, internals=internals)


def oh_stretch_mode(source, molecule, modes):
    """Identify the stretch from its contribution to the O–H bond response."""
    bond=tuple(source['torsion_atoms'][-2:])
    assert [source['atoms'][i] for i in bond]==['O','H']
    cartesian_by_free=molecule.get_cartesians_by_internals(order=1,strip_embedding=True)[0]
    cartesian_by_mode=nput.tensor_reexpand([modes.coords_by_modes],[cartesian_by_free])[0]
    bond_gradient=nput.internal_coordinate_tensors(np.asarray(molecule.coords),[bond],order=1)[1]
    response=nput.tensor_reexpand([cartesian_by_mode],[bond_gradient])[0].reshape(-1)
    share=response**2/np.sum(response**2)
    return int(np.argmax(share)),share,cartesian_by_mode


def bath_runner(source, data, index, include_oh_fundamental=False):
    record = data['points'][index]
    n = len(record['frequencies_hartree'])
    coordinates = data['scan']['relaxed_coordinates_bohr'][index]
    molecule = make_molecule(source, coordinates)
    # The fields are already expressed in the archived dimensionless modes.
    # Keep those eigenvectors, including their phase, on every platform.
    modes = NormalModes(molecule.internal_coordinates.system, record['mode_matrix'],
        freqs=record['frequencies_hartree'], inverse=record['mode_inverse'],
        origin=record['mode_origin'], masses=molecule.atomic_masses, g_matrix=record['gmatrix'],
        mass_weighted=True, frequency_scaled=True)
    indices = tuple(np.asarray(data['even_quartic_indices'], dtype=int).T)
    fourth = np.zeros((n,) * 4)
    fourth[indices] = record['potential_quartic_even']
    g2 = np.zeros((n,) * 4)
    g2[indices] = record['kinetic_quadratic_even']
    states=np.zeros((2 if include_oh_fundamental else 1,n),dtype=int)
    if include_oh_fundamental:
        oh_index,_,_=oh_stretch_mode(source,molecule,modes)
        states[1,oh_index]=1
    runner, _ = VPTRunner.construct(molecule, states, modes=modes,target_property='frequencies',
        potential_terms=[record['potential_second'], record['potential_cubic'], fourth],
        kinetic_terms=[record['kinetic_constant'], record['kinetic_linear'], g2],
        pseudopotential_terms=[record['pseudopotential_constant']],
        include_coriolis_coupling=False, use_internal_modes=True,
        include_dipole=False,
        # The energy archive intentionally omits H2 entries whose diagonal
        # expectation vanishes by parity. Zero operator elements are expected.
        zero_element_warning=not include_oh_fundamental,
        undimensionalize_normal_modes=False, strip_embedding_coordinates=True,
        logger=False, order=2)
    return runner, molecule, modes


def calculate_profiles(source, data, reference):
    started = time.perf_counter()
    harmonic, vpt2, corrections = [], [], []
    oh_harmonic,oh_vpt2,oh_indices,oh_shares=[],[],[],[]
    for i, point in enumerate(data['points']):
        runner,molecule,modes=bath_runner(source,data,i,include_oh_fundamental=True)
        mode_index,share,_=oh_stretch_mode(source,molecule,modes)
        assert share[mode_index]>.99
        wfns = runner.get_wavefunctions()
        states=np.zeros((2,len(modes.freqs)),dtype=int);states[1,mode_index]=1
        np.testing.assert_array_equal(wfns.corrs.states.excitations,states)
        harmonic.append(np.sum(point['frequencies_hartree']) / 2)
        vpt2.append(float(wfns.energies[0]))
        corrections.append(np.asarray(wfns.corrs.energy_corrs)[0])
        oh_harmonic.append(modes.freqs[mode_index]*UnitsData.hartrees_to_wavenumbers)
        oh_vpt2.append((wfns.energies[1]-wfns.energies[0])*UnitsData.hartrees_to_wavenumbers)
        oh_indices.append(mode_index);oh_shares.append(share[mode_index])
        print(f'Point {i + 1}/7: native ground and O–H fundamental VPT2 complete', flush=True)
    harmonic, vpt2 = np.asarray(harmonic), np.asarray(vpt2)
    expected = np.asarray([p['vpt2_zpe_hartree'] for p in reference['primary']])
    # This checks the compact archive against the original full G2/V4 runs.
    np.testing.assert_allclose(vpt2, expected, rtol=0, atol=1.e-9)
    oh_harmonic,oh_vpt2=np.asarray(oh_harmonic),np.asarray(oh_vpt2)
    oh_reference=np.array([p['vpt2_fundamental_cm_1'] for p in reference['oh_stretch']['primary']])
    np.testing.assert_allclose(oh_vpt2,oh_reference,rtol=0,atol=1.e-5)
    scan = data['scan']
    electronic = np.asarray(scan['relaxed_energies_hartree'])
    conversion = UnitsData.convert('Hartrees', 'Kilocalories/Mole')
    relative = lambda values: (values - values[0]) * conversion
    return dict(
        torsions_degrees=np.rad2deg(scan['torsions_radians']),
        displacement_from_trans_degrees=np.rad2deg(scan['torsions_radians'] + np.pi),
        rigid_kcal_mol=relative(scan['rigid_energies_hartree']),
        relaxed_kcal_mol=relative(electronic),
        harmonic_zpe_hartree=harmonic, vpt2_zpe_hartree=vpt2,
        harmonic_zpe_change_kcal_mol=relative(harmonic),
        vpt2_zpe_change_kcal_mol=relative(vpt2),
        harmonic_adiabatic_kcal_mol=relative(electronic + harmonic),
        vpt2_adiabatic_kcal_mol=relative(electronic + vpt2),
        perturbative_corrections_hartree=np.asarray(corrections),
        maximum_compact_energy_error_hartree=float(np.max(abs(vpt2 - expected))),
        oh_harmonic_frequency_cm_1=oh_harmonic,oh_vpt2_fundamental_cm_1=oh_vpt2,
        oh_harmonic_shift_cm_1=oh_harmonic-oh_harmonic[0],
        oh_vpt2_shift_cm_1=oh_vpt2-oh_vpt2[0],
        oh_mode_indices=np.array(oh_indices),oh_bond_response_share=np.array(oh_shares),
        maximum_oh_compact_full_frequency_error_cm_1=float(np.max(abs(oh_vpt2-oh_reference))),
        calculation_seconds=time.perf_counter() - started,
    )


def symmetric_plot_data(profiles, key):
    # Arrays run from the computed gauche minimum towards trans. Reflect only
    # these display values; the force-field archive has seven independent points.
    x = np.asarray(profiles['displacement_from_trans_degrees'])[::-1]
    values = np.asarray(profiles[key])[::-1]
    return np.r_[-x[:0:-1], x], np.r_[values[:0:-1], values]
