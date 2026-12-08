"""Regenerate the full 41-mode MACE-oMOL harmonic bath with native Psience APIs.

The archived relaxed geometries are reused unless --relax is supplied. Model
weights are supplied separately, keeping the demo's numerical inputs compact.
"""
from pathlib import Path
import argparse,hashlib,json,os,sys,time
import numpy as np

def main(args):
    # Official MACE checkpoints contain serialized module objects.
    os.environ.setdefault('TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD','1')
    if args.runtime:sys.path.insert(0,str(Path(args.runtime).resolve()))
    from McUtils.Scaffolding import NumpyTreeArchive
    import McUtils.Numputils as nput
    from Psience.Molecools import Molecule
    from Psience.Modes import NormalModes
    from Psience.ElectronicStructure import MACEBackend
    import torch
    torch.set_num_threads(args.cores);started=time.perf_counter()
    source=json.loads(Path(args.molecule).read_text());scan=NumpyTreeArchive.load(args.input).unpack()
    torsion=tuple(source['torsion_atoms']);torsion_index=int(source['torsion_index'])
    base=Molecule(source['atoms'],source['coordinates'],bonds=[(int(i),int(j),float(o)) for i,j,o in source['bonds']],internals=source['zmatrix'],charge=0,spin=1)
    backend=MACEBackend(source['atoms'],model=args.checkpoint,model_type='omol',
        device='cpu',default_dtype='float64',charge=0,multiplicity=1)
    cartesian=base.get_energy_evaluator('mace',backend=backend,use_internals=False)
    function=base.get_energy_function(evaluator=cartesian)
    geometries=np.asarray(scan['coordinates_bohr']);angles=np.asarray(scan['torsion_radians'])
    if args.relax:
        initial=float(nput.internal_coordinate_tensors(np.asarray(base.coords),[torsion],order=0)[0].ravel()[0])
        evaluator=base.get_energy_evaluator('mace',backend=backend)
        flags,geometries,metadata=base.relaxed_scan([[angles[0]-initial,angles[-1]-initial,len(angles)]],[torsion],
            evaluator=evaluator,method='quasi-newton',tol=3e-5,max_iterations=700,
            max_displacement=.08,line_search=True,reembed=False,logger=False,
            retry_options=[dict(tol=5e-5,max_iterations=1000)])
        assert np.all(flags),'A relaxed scan point did not converge.'
        geometries=np.asarray(geometries).reshape(scan['coordinates_bohr'].shape)
    indices=list(range(len(angles))) if not args.indices else args.indices
    records=[]
    for index in indices:
        coordinates=geometries[index]
        clamped=base.modify(coords=coordinates,internals={'zmatrix':source['zmatrix'],'constraints':[torsion]})
        evaluator=clamped.get_energy_evaluator(dict(potential_function=function,use_internals='reembed',
            distance_units='BohrRadius',batched_orders=True,analytic_derivative_order=2))
        energy,gradient,hessian=evaluator.evaluate(coordinates,order=2,unembed_derivatives=False)
        assert np.shape(hessian)==(41,41)
        physical=base.modify(coords=coordinates)
        equilibrium=np.asarray(physical.get_internals()).reshape(-1)
        free=np.delete(np.arange(42),torsion_index)
        change=np.asarray(clamped.embedding.constraint_chart.chart['forward_jacobian'])[free,:]
        gradient,hessian=nput.tensor_reexpand([change],[gradient,hessian],order=2)
        order=np.r_[torsion_index,free];G=physical.get_gmatrix()[np.ix_(order,order)]
        frequencies=NormalModes.get_normal_modes(hessian,G[1:,1:],remove_transrot=False)[0]
        assert np.all(frequencies>0),(index,frequencies)
        records.append(dict(torsion_radians=float(angles[index]),coordinates_bohr=coordinates,
            internal_equilibrium=equilibrium[free],free_internal_indices=free,
            energy_hartree=float(energy),bath_gradient=gradient,bath_hessian=hessian,full_gmatrix=G,
            bath_frequencies_hartree=frequencies,maximum_free_gradient=float(np.max(abs(gradient)))))
        print('Completed torsion point',index,flush=True)
    output=Path(args.output);output.mkdir(parents=True,exist_ok=True)
    fields={name:np.asarray([r[name] for r in records]) for name in records[0]}
    NumpyTreeArchive.from_tree(fields).save(str(output/'full_harmonic_bath.npz'))
    provenance=dict(potential='MACE-oMOL-0 extra-large 1024',checkpoint_sha256=hashlib.sha256(Path(args.checkpoint).read_bytes()).hexdigest(),
        input_sha256=hashlib.sha256(Path(args.input).read_bytes()).hexdigest(),indices=indices,
        relaxed_geometries=args.relax,bath_modes=41,full_inverse_mass_dimension=42,
        units='Bohr, Hartree, electron mass; internal angles in radians',cpu_cores=args.cores,
        seconds=time.perf_counter()-started)
    (output/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print(json.dumps(provenance,indent=2),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',default='data/full_harmonic_bath.npz');p.add_argument('--molecule',default='data/molecule.json')
    p.add_argument('--checkpoint',required=True);p.add_argument('--output',default='regenerated')
    p.add_argument('--runtime');p.add_argument('--cores',type=int,default=1);p.add_argument('--relax',action='store_true')
    p.add_argument('--indices',type=int,nargs='*');main(p.parse_args())
