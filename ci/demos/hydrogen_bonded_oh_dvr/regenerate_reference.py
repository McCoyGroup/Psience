"""Recompute the larger 3D PO-DVR reference with the same archived MACE surface."""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np

def main(args):
    if args.runtime:sys.path.insert(0,str(Path(args.runtime).resolve()))
    from McUtils.Scaffolding import NumpyTreeArchive
    from water_rocking_calculation import stretch_dvrs,angular_potential,solve_angular
    directory=Path(args.data);output=Path(args.output);output.mkdir(parents=True,exist_ok=True)
    model=NumpyTreeArchive.load(str(directory/'model.npz')).unpack()
    surface=NumpyTreeArchive.load(str(directory/'orientation_OH_surface.npz')).unpack()
    levels,_,_=stretch_dvrs(model,surface['energy_hartree']-model['reference_energy_hartree'],divs=129,states=2)
    keep=(31,25,25);modals=None;records={};begin=time.perf_counter()
    for channel in [0,1]:
        _,wf,modals=solve_angular(model,angular_potential(model,levels,channel=channel),keep=keep,modals=modals,num_states=12)
        records['ground_energies_hartree' if channel==0 else 'OH_excited_energies_hartree']=wf.energies
    records['modals']=keep
    NumpyTreeArchive.from_tree(records).save(str(output/'reference_levels.npz'))
    (output/'reference_provenance.json').write_text(json.dumps(dict(model='same full3D angular Hamiltonian as notebook',
        modals=keep,levels=12,cpu_cores=1,seconds=time.perf_counter()-begin,
        input_sha256={name:hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in ['model.npz','orientation_OH_surface.npz']}),indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--data',default='data');p.add_argument('--output',default='reference_regenerated');p.add_argument('--runtime');main(p.parse_args())
