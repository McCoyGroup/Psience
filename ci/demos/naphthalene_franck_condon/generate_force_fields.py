"""Checkpoint the S1 minimum and native finite-difference Hessian batches."""
from pathlib import Path
import argparse,hashlib,json,os,sys,time
ROOT=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
if (ROOT/'runtime').is_dir():sys.path.insert(0,str(ROOT/'runtime'))
BUNDLE=(ROOT/'data/s0_molecule.json').exists()
CORES=int(os.environ.get('SLURM_CPUS_PER_TASK','1'))
os.environ.update(NUMBA_CACHE_DIR=str(ROOT/'cache/numba'),MPLCONFIGDIR=str(ROOT/'cache/mpl'),
    OMP_NUM_THREADS=str(CORES),MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
import numpy as np
from McUtils.Scaffolding import NumpyTreeArchive
from McUtils.Data import UnitsData
from Psience.Molecools import Molecule
OUT=ROOT/('generated/s1_checkpointed' if BUNDLE else 'generated/naphthalene/s1_checkpointed')

def ground_record():
    path=ROOT/'data/s0_molecule.json' if BUNDLE else ROOT/'inputs/molecular_seeds.json'
    record=json.loads(path.read_text())
    return record if BUNDLE else record['naphthalene']

def evaluator(molecule):
    return molecule.get_energy_evaluator(dict(method='pyscf',level_of_theory='pbe0',basis_set='def2-svp',
        density_fit=False,grid_level=3,threads=CORES,max_memory=6000,
        scf_options={'conv_tol':1.e-10,'max_cycle':120},reuse_guess=True,
        analytic_hessian=False,mesh_spacing=.003,stencil=3,
        excited_state=1,excited_state_method='tda',
        excited_state_options={'nstates':1,'conv_tol':1.e-6,'lindep':1.e-16,'max_cycle':100,'verbose':4}),
        use_internals=False)

def molecule_from(record):
    return Molecule(record['atoms'],record['coordinates_bohr'],bonds=record['bonds'],charge=0,spin=1)

def optimize():
    OUT.mkdir(parents=True,exist_ok=True)
    if (OUT/'optimized_molecule.json').exists():
        print((OUT/'optimized_molecule.json').read_text(),flush=True);return
    record=ground_record()
    checkpoint=ROOT/'generated/naphthalene/s1/optimization_progress.json'
    if (OUT/'optimization_progress.json').exists():checkpoint=OUT/'optimization_progress.json'
    if checkpoint.exists():record['coordinates_bohr']=json.loads(checkpoint.read_text())['coordinates_bohr']
    mol=molecule_from(record);driver=evaluator(mol);started=time.perf_counter()
    ground_field=ROOT/'data/s0_force_field.npz' if BUNDLE else ROOT/'generated/naphthalene/s0/force_field.npz'
    preconditioner=NumpyTreeArchive.load(str(ground_field)).unpack()['hessian']
    preconditioner=np.asarray(preconditioner).reshape(54,54)+np.eye(54)*.001
    iteration=[0]
    def progress(coordinates,step,mask):
        iteration[0]+=1
        coords=np.asarray(coordinates).reshape(-1,len(mol.atoms),3)[0]
        (OUT/'optimization_progress.json').write_text(json.dumps(dict(coordinates_bohr=coords.tolist(),step=iteration[0]))+'\n')
        print('S1 minimum step',iteration[0],'seconds',time.perf_counter()-started,flush=True)
        return np.zeros(len(coordinates),dtype=bool)
    mol=mol.optimize(evaluator=driver,method='quasi-newton',tol=3.e-5,max_iterations=40,
        max_displacement=.05,line_search=True,reembed=False,logger=False,
        optimizer_settings={'initial_hessian':preconditioner},termination_function=progress)
    if isinstance(mol,tuple):mol=mol[0]
    energy,gradient=mol.calculate_energy(evaluator=driver,order=1)
    assert np.max(abs(gradient))<3.e-5,np.max(abs(gradient))
    record.update(coordinates_bohr=np.asarray(mol.coords).tolist(),energy_hartree=float(energy),
        maximum_force_hartree_bohr=float(np.max(abs(gradient))),cpu_cores=CORES,
        optimization_seconds=time.perf_counter()-started)
    record['coordinate_sha256']=hashlib.sha256(np.asarray(mol.coords,dtype='<f8').tobytes()).hexdigest()
    NumpyTreeArchive.from_tree(dict(energy_hartree=float(energy),coordinates_bohr=np.asarray(mol.coords),gradient=np.asarray(gradient))).save(str(OUT/'center.npz'))
    (OUT/'optimized_molecule.json').write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record),flush=True)

def hessian(indices):
    record=json.loads((OUT/'optimized_molecule.json').read_text());mol=molecule_from(record);driver=evaluator(mol)
    for index in indices:
        target=OUT/f'hessian_row_{index:02d}.npz'
        if target.exists():
            previous=NumpyTreeArchive.load(str(target)).unpack()
            assert previous['coordinate_sha256']==record['coordinate_sha256'],target
            continue
        started=time.perf_counter()
        # The evaluator owns the stencil, displacement generation, gradient
        # calls, unit conversion and derivative assembly. Restrict only its
        # derivative-index list; this is not a separate differentiation method.
        tensor=driver.evaluate(np.asarray(mol.coords)*UnitsData.convert('BohrRadius',driver.distance_units),order=[2],
            fd_index_filter=lambda specs:[s for s in specs if s[0]==index])[0]
        row=np.asarray(tensor).reshape(54,54)[index]
        NumpyTreeArchive.from_tree(dict(index=index,row=row,coordinate_sha256=record['coordinate_sha256'],
            cpu_cores=CORES,seconds=time.perf_counter()-started)).save(str(target))
        print('Hessian row',index,'seconds',time.perf_counter()-started,flush=True)

def assemble():
    import pyscf
    record=json.loads((OUT/'optimized_molecule.json').read_text());mol=molecule_from(record)
    center=NumpyTreeArchive.load(str(OUT/'center.npz')).unpack();rows=[];seconds=0.
    for index in range(54):
        data=NumpyTreeArchive.load(str(OUT/f'hessian_row_{index:02d}.npz')).unpack()
        assert data['coordinate_sha256']==record['coordinate_sha256']
        rows.append(data['row']);seconds+=float(data['seconds'])
    hessian=np.asarray(rows);record['maximum_hessian_asymmetry']=float(np.max(abs(hessian-hessian.T)))
    hessian=(hessian+hessian.T)/2
    modes=mol.get_normal_modes(potential_derivatives=[center['gradient'],hessian],use_internals=False)
    destination=ROOT/('generated/s1' if BUNDLE else 'generated/naphthalene/s1');destination.mkdir(parents=True,exist_ok=True)
    NumpyTreeArchive.from_tree(dict(**center,hessian=hessian,frequencies_hartree=modes.freqs,
        mode_matrix=modes.matrix,mode_inverse=modes.inverse,atomic_masses=mol.atomic_masses)).save(str(destination/'force_field.npz'))
    record.update(state=1,method='PBE0/def2-SVP TDA root 1',
        tda_residual_tolerance=1.e-6,tda_linear_dependency_threshold=1.e-16,
        hessian_method='native three-point differences of analytic TDA gradients; step 0.003 bohr; checkpointed derivative rows',
        minimum_frequency_cm_1=float(np.min(modes.freqs)*219474.6313632),
        seconds=record['optimization_seconds']+seconds,pyscf_version=pyscf.__version__)
    (destination/'molecule.json').write_text(json.dumps(record,indent=2)+'\n');print(json.dumps(record),flush=True)

def ground():
    """Recalculate the independent S0 minimum and analytic Hessian."""
    import pyscf
    record=ground_record();mol=molecule_from(record);started=time.perf_counter()
    driver=mol.get_energy_evaluator(dict(method='pyscf',level_of_theory='pbe0',basis_set='def2-svp',
        density_fit=False,grid_level=3,threads=CORES,max_memory=6000,
        scf_options={'conv_tol':1.e-10,'max_cycle':120},reuse_guess=True),use_internals=False)
    mol=mol.optimize(evaluator=driver,method='quasi-newton',tol=3.e-5,max_iterations=150,
        max_displacement=.08,line_search=True,reembed=False,logger=False)
    if isinstance(mol,tuple):mol=mol[0]
    energy,gradient,hessian=mol.calculate_energy(evaluator=driver,order=2)
    hessian=np.asarray(hessian).reshape(54,54);hessian=(hessian+hessian.T)/2
    assert np.max(abs(gradient))<3.e-5
    modes=mol.get_normal_modes(potential_derivatives=[gradient,hessian],use_internals=False)
    destination=ROOT/('generated/s0' if BUNDLE else 'generated/naphthalene/s0_recalculated')
    destination.mkdir(parents=True,exist_ok=True)
    NumpyTreeArchive.from_tree(dict(energy_hartree=float(energy),coordinates_bohr=np.asarray(mol.coords),
        gradient=np.asarray(gradient),hessian=hessian,frequencies_hartree=modes.freqs,
        mode_matrix=modes.matrix,mode_inverse=modes.inverse,atomic_masses=mol.atomic_masses)).save(str(destination/'force_field.npz'))
    record.update(state=0,coordinates_bohr=np.asarray(mol.coords).tolist(),energy_hartree=float(energy),
        maximum_force_hartree_bohr=float(np.max(abs(gradient))),method='PBE0/def2-SVP',hessian_method='analytic',
        minimum_frequency_cm_1=float(np.min(modes.freqs)*219474.6313632),cpu_cores=CORES,
        seconds=time.perf_counter()-started,pyscf_version=pyscf.__version__)
    (destination/'molecule.json').write_text(json.dumps(record,indent=2)+'\n');print(json.dumps(record),flush=True)

def validate_fd():
    coordinates=np.arange(9,dtype=float).reshape(3,3)/10;matrix=np.arange(81,dtype=float).reshape(9,9)
    matrix=(matrix+matrix.T)/200+np.eye(9)
    structures=[0]
    def function(coords,order=0,**opts):
        flat=np.asarray(coords).reshape(-1,9);gradient=flat@matrix
        structures[0]+=len(flat)
        batch=np.shape(coords)[:-2]
        terms=[(np.sum(flat*gradient,axis=-1)/2).reshape(batch),gradient.reshape(batch+(9,))]
        return terms[:order+1]
    mol=Molecule(['O','H','H'],coordinates)
    driver=mol.get_energy_evaluator(dict(potential_function=function,analytic_derivative_order=1,batched_orders=True))
    for index in [0,4,8]:
        structures[0]=0
        tensor=driver.evaluate(np.asarray(mol.coords)*UnitsData.convert('BohrRadius',driver.distance_units),order=[2],
            fd_index_filter=lambda specs:[s for s in specs if s[0]==index])[0]
        np.testing.assert_allclose(np.asarray(tensor).reshape(9,9)[index],matrix[index],atol=1.e-10)
        assert structures[0]<=5,(index,structures[0])
        print('Selected row',index,'evaluated structures',structures[0],flush=True)
    print('Native selected derivative rows passed',flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('phase',choices=['ground','optimize','hessian','assemble','validate_fd'])
    parser.add_argument('indices',nargs='?');args=parser.parse_args()
    if args.phase=='hessian':hessian(range(54) if args.indices in (None,'all') else [int(i) for i in args.indices.split(',')])
    else:globals()[args.phase]()
