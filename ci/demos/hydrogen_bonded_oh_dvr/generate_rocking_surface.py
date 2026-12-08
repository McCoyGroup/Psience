"""MACE-oMOL scan of rigid acceptor orientation and donor OH distance.

The runtime notebook uses the compact archive. Regeneration additionally needs
MACE and its externally supplied checkpoint or model cache.
"""
from pathlib import Path
import argparse,os,sys,time,json
import numpy as np

def molecular_coordinates(model,orientations,distances):
    import McUtils.Numputils as nput
    q=np.asarray(orientations);r=np.asarray(distances)
    rot=np.moveaxis(np.asarray(nput.euler_matrix(np.moveaxis(q,-1,0),'xyz')),(0,1),(-2,-1))
    # Column-vector map: body -> Euler rotation -> fixed reference body frame.
    rot=np.asarray(model['body_frame'])@rot
    hydrogen=np.einsum('...ij,nj->...ni',rot,model['body_hydrogen_vectors'])+model['coordinates_bohr'][3]
    xyz=np.broadcast_to(model['coordinates_bohr'],q.shape[:-1]+(len(r),6,3)).copy()
    xyz[...,4,:]=hydrogen[...,None,0,:];xyz[...,5,:]=hydrogen[...,None,1,:]
    xyz[...,2,:]=model['coordinates_bohr'][1]+r[:,None]*model['donor_OH_unit_vector']
    return xyz

def main(args):
    if args.runtime:sys.path.insert(0,str(Path(args.runtime).resolve()))
    from McUtils.Scaffolding import NumpyTreeArchive
    from Psience.Molecools import Molecule
    import torch
    cores=int(os.environ.get('SLURM_CPUS_PER_TASK',args.cores));torch.set_num_threads(cores)
    D=NumpyTreeArchive.load(args.model).unpack();q=D['orientation_samples'][args.start:args.stop];r=D['OH_distances_bohr']
    mol=Molecule(D['atoms'],D['coordinates_bohr'],bonds=D['bonds'],charge=0,spin=1)
    settings=dict(device='cpu',default_dtype='float64',use_internals=False)
    if args.checkpoint:
        from mace.calculators import mace_omol
        from Psience.ElectronicStructure import MACEBackend
        calc=mace_omol(model=Path(args.checkpoint),device='cpu',default_dtype='float64')
        settings['backend']=MACEBackend(D['atoms'],calculator=calc,charge=0,multiplicity=1)
    else:settings['model_dir']=args.model_cache
    evaluator=mol.get_energy_evaluator('mace:omol/extra_large',**settings)
    geometries=molecular_coordinates(D,q,r).reshape(-1,6,3);energies=[];begin=time.perf_counter()
    for start in range(0,len(geometries),24):
        e=mol.calculate_energy(geometries[start:start+24],evaluator=evaluator)
        energies.extend(np.asarray(e).ravel())
        if start%240==0:print('Samples',start,'of',len(geometries),'seconds',time.perf_counter()-begin,flush=True)
    out=Path(args.output);out.mkdir(parents=True,exist_ok=True)
    path=out/f'chunk_{args.start:04d}_{args.stop:04d}.npz'
    NumpyTreeArchive.from_tree(dict(start=args.start,stop=args.stop,orientations=q,
        energy_hartree=np.asarray(energies).reshape(len(q),len(r)),seconds=time.perf_counter()-begin,
        cpu_cores=cores)).save(str(path))
    print('Saved',path,'seconds',time.perf_counter()-begin,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['model','output']:p.add_argument('--'+name,required=True)
    p.add_argument('--start',type=int,default=0);p.add_argument('--stop',type=int,default=1716)
    p.add_argument('--runtime');p.add_argument('--checkpoint');p.add_argument('--model-cache');p.add_argument('--cores',type=int,default=1)
    main(p.parse_args())
