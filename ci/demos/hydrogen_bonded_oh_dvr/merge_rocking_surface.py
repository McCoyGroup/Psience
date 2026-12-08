"""Assemble a complete water-rocking surface from independently generated chunks."""
from pathlib import Path
import argparse,hashlib,json
import numpy as np

def main(args):
    from McUtils.Scaffolding import NumpyTreeArchive
    model_path=Path(args.model);model=NumpyTreeArchive.load(str(model_path)).unpack()
    energies=np.full((len(model['orientation_samples']),len(model['OH_distances_bohr'])),np.nan);records=[]
    for path in sorted(Path(args.chunks).glob('chunk_*.npz')):
        chunk=NumpyTreeArchive.load(str(path)).unpack();start=int(chunk['start']);stop=int(chunk['stop'])
        np.testing.assert_array_equal(chunk['orientations'],model['orientation_samples'][start:stop])
        if not np.all(np.isnan(energies[start:stop])):raise ValueError('overlapping surface chunks: '+str(path))
        energies[start:stop]=chunk['energy_hartree']
        records.append(dict(start=start,stop=stop,cpu_cores=int(chunk['cpu_cores']),seconds=float(chunk['seconds'])))
    if not np.all(np.isfinite(energies)):raise ValueError('surface chunks do not cover the complete orientation grid')
    out=Path(args.output);out.mkdir(parents=True,exist_ok=True)
    NumpyTreeArchive.from_tree(dict(energy_hartree=energies,orientation_samples=model['orientation_samples'],
        OH_distances_bohr=model['OH_distances_bohr'])).save(str(out/'orientation_OH_surface.npz'))
    with Path(args.checkpoint).open('rb') as stream:checkpoint_hash=hashlib.file_digest(stream,'sha256').hexdigest()
    provenance=dict(potential='MACE-oMOL-0 extra-large 1024; float64 CPU',checkpoint_sha256=checkpoint_hash,
        points=int(energies.size),independent_orientation_cuts=len(energies),chunks=records,
        reference_geometry='MACE-oMOL water-dimer minimum; donor spectator atoms and acceptor oxygen fixed',
        model_sha256=hashlib.sha256(model_path.read_bytes()).hexdigest())
    (out/'surface_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print('Assembled',energies.shape,'orientation × OH-distance energies')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--model',default='data/model.npz');p.add_argument('--chunks',required=True)
    p.add_argument('--output',default='regenerated_surface');p.add_argument('--checkpoint',required=True);main(p.parse_args())
