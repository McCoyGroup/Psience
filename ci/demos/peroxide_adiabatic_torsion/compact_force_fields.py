"""Retain the force-field entries used by diagonal ground/fundamental VPT2 energies."""
from pathlib import Path
import argparse, json
import numpy as np
from McUtils.Combinatorics import UniquePermutations
from McUtils.Scaffolding import NumpyTreeArchive
import McUtils.Numputils as nput
from Psience.Modes import NormalModes
from peroxide_analysis import make_molecule


def even_quartic_indices(n):
    # A diagonal Fock-state expectation of four coordinates/momenta has even
    # parity in every mode. Keep the kinetic tensor's distinct permutations.
    return np.concatenate([
        UniquePermutations([i, i, j, j]).permutations()
        for i in range(n) for j in range(i, n)
    ]).astype(np.uint8)


def pack(reference, destination, oh_reference=None):
    reference, destination = Path(reference), Path(destination)
    source = json.loads((reference / 'minimum.json').read_text())
    source.update(coordinate_units='BohrRadius', energy_units='Hartrees')
    scan = NumpyTreeArchive.load(reference / 'scan.npz').unpack()
    records = []
    fields = []
    indices = None
    for i in range(7):
        prefix = f'point_{i:02d}_h0.4'
        result = json.loads((reference / (prefix + '.json')).read_text())
        data = NumpyTreeArchive.load(reference / (prefix + '.npz')).unpack()
        n = len(data['frequencies_hartree'])
        if indices is None:
            indices = even_quartic_indices(n)
        selector = tuple(indices.T)
        matrix = np.asarray(data['mode_matrix'])
        molecule = make_molecule(source, scan['relaxed_coordinates_bohr'][i])
        original_modes = NormalModes.from_fg(molecule.internal_coordinates.system,
            data['hessian'], data['gmatrix'], dimensionless=True,
            origin=molecule.internal_coordinates, remove_transrot=False)
        second = nput.tensor_reexpand([data['mode_inverse']], [data['gradient'], data['hessian']])[1]
        fields.append(dict(
            frequencies_hartree=data['frequencies_hartree'],
            mode_matrix=matrix, mode_inverse=data['mode_inverse'], mode_origin=original_modes.origin,
            gmatrix=data['gmatrix'], potential_second=second,
            potential_cubic=data['cubic'],
            potential_quartic_even=np.asarray(data['quartic'])[selector],
            kinetic_constant=data['kinetic'][0], kinetic_linear=data['kinetic'][1],
            kinetic_quadratic_even=np.asarray(data['kinetic'][2])[selector],
            pseudopotential_constant=np.asarray(data['pseudopotential'][0]),
        ))
        records.append(result)
    tree = dict(scan=scan, even_quartic_indices=indices, points=fields)
    destination.mkdir(parents=True, exist_ok=True)
    NumpyTreeArchive.from_tree(tree).save(destination / 'bath_force_fields.npz')
    (destination / 'molecule.json').write_text(json.dumps(source, indent=2) + '\n')
    checks = [json.loads((reference / f'point_{i:02d}_h0.3.json').read_text()) for i in (0, 6)]
    results=dict(
        primary=records, finite_difference_controls=checks,
        finite_difference_spacing=0.4, control_spacing=0.3,
        representation='Dimensionless, mass-weighted native finite-constraint normal coordinates',
        quartic_storage='All permutations with even multiplicities: iiii and iijj. Each G2 permutation is retained separately.',
        omitted_terms='Only H2 coefficients with zero diagonal harmonic-product-state expectation by parity; all H1 terms retained.',
    )
    if oh_reference is None:
        oh_primary=[record['oh_stretch'] for record in records]
        oh_controls=[record['oh_stretch'] for record in checks]
    else:
        oh_reference=Path(oh_reference)
        oh_primary=[json.loads((oh_reference/f'oh_full_{i:02d}_h0.4.json').read_text()) for i in range(7)]
        oh_controls=[json.loads((oh_reference/f'oh_full_{i:02d}_h0.3.json').read_text()) for i in (0,6)]
    results['oh_stretch']=dict(primary=oh_primary,finite_difference_controls=oh_controls,
        method='Native matrix VPT2 energies of the ground and O–H one-quantum states; all 41 modes retained.',
        tracking='Largest squared O–H bond response in the archived dimensionless normal coordinates.')
    (destination / 'reference_results.json').write_text(json.dumps(results,indent=2)+'\n')
    size = sum(p.stat().st_size for p in destination.iterdir() if p.is_file())
    if size >= 10_000_000:
        raise ValueError(f'Bundled scientific data exceed 10 MB: {size} bytes')
    return dict(data_bytes=size, number_of_modes=n, retained_quartic_indices=len(indices))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('reference'); parser.add_argument('destination')
    parser.add_argument('--oh-reference',type=Path)
    args = parser.parse_args()
    print(json.dumps(pack(args.reference,args.destination,oh_reference=args.oh_reference)),flush=True)
