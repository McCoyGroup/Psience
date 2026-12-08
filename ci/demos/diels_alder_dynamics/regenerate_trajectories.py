"""Regenerate the archived molecular trajectories with native Psience dynamics.

Requires Torch, mace-torch and aimnet in addition to the notebook environment.
Model weights are cached separately and are never written into bundled data.
"""
from pathlib import Path
import argparse,json,os,time
import numpy as np
from McUtils.Data import UnitsData
from McUtils.Devutils import file_hash
from McUtils.Scaffolding import NumpyTreeArchive
from Psience.Molecools import Molecule
from Psience.AIMD import AIMDSimulator

ROOT=Path(__file__).resolve().parent

def propagate(model,case,steps=500,verify_archive=False):
    import torch
    cores=int(os.environ.get('SLURM_CPUS_PER_TASK','1'));torch.set_num_threads(cores)
    output=ROOT/'generated/trajectories'/model/case;output.mkdir(parents=True,exist_ok=True)
    cache=Path(os.environ.get('MODEL_CACHE_DIR',str(ROOT.parent/'results/diels_alder_dynamics/model_cache'))).resolve()
    os.environ.update(MODEL_CACHE_DIR=str(cache),AIMNET_CACHE_DIR=str(cache/'aimnet'),
        WARP_CACHE_PATH=str(cache/'warp'),XDG_CACHE_HOME=str(cache))
    source=json.loads((ROOT/'data/atom_mapping.json').read_text())['cases'][case]
    archive=NumpyTreeArchive.load(str(ROOT/'data/trajectories.npz')).unpack()[model+'_'+case]
    mol=Molecule(source['atoms'],archive['coordinates_bohr'][0,0],bonds=source['reactant_bonds'],charge=0,spin=1)
    options=dict(device='cpu',model_dir=str(cache),use_internals=False)
    if model=='mace-omol':options['default_dtype']='float64'
    driver=mol.get_energy_evaluator({'mace-omol':'mace:omol/extra_large','aimnet2-nse':'aimnet2:aimnet2nse'}[model],**options)
    weights=json.loads((ROOT/'data/model_weights.json').read_text())[model]
    weight_file=cache/weights['cache_path']
    if not weight_file.exists():mol.calculate_energy(evaluator=driver)
    assert file_hash(str(weight_file))==weights['sha256'],'Model weights differ from the archived calculation.'
    random=np.random.default_rng(27183)
    temperature=300*UnitsData.convert('Kelvins','Hartrees',equivalences=('thermal',))
    velocities=random.normal(size=(4,len(mol.atoms),3))*np.sqrt(temperature/mol.atomic_masses)[None,:,None]
    velocities=np.concatenate([velocities,-velocities])
    energy_function=mol.get_energy_function(evaluator=driver)
    started=time.perf_counter()
    simulator=AIMDSimulator(mol.atomic_masses,np.broadcast_to(np.asarray(mol.coords),velocities.shape).copy(),
        lambda coordinates:-energy_function(coordinates,order=1)[1].reshape(coordinates.shape),
        velocities=velocities,timestep=.2*UnitsData.convert('Femtoseconds','AtomicUnitOfTime'),
        sampling_rate=5,track_kinetic_energy=True,track_velocities=True,remove_rotation=True,recenter=True)
    simulator.propagate(steps)
    coordinates,velocities=simulator.extract_trajectory(flatten=False,embed=False,extract_velocities=True)
    coordinates=np.asarray(coordinates)
    energies=np.asarray([mol.calculate_energy(frame,evaluator=driver) for frame in coordinates])
    result=dict(coordinates_bohr=coordinates,velocities_atomic_units=velocities,
        potential_energies_hartree=energies,kinetic_energies_hartree=np.asarray(simulator.kinetic_energies),
        times_fs=np.arange(len(coordinates)),initial_temperature_kelvin=300.,seed=27183,
        timestep_fs=.2,steps=steps,sampling_rate=5)
    NumpyTreeArchive.from_tree(result).save(str(output/'dynamics.npz'))
    validation={}
    if verify_archive:
        assert steps>=5,'At least five propagation steps produce the first saved time step.'
        # Check the initial conditions and the first full femtosecond. Longer
        # chaotic trajectories need physical diagnostics rather than bit identity.
        np.testing.assert_allclose(coordinates[:2],archive['coordinates_bohr'][:2],atol=1.e-6,rtol=1.e-7)
        np.testing.assert_allclose(energies[:2],archive['potential_energies_hartree'][:2],atol=1.6e-6,rtol=0)
        validation=dict(first_femtosecond='passed',maximum_coordinate_difference_bohr=float(np.max(abs(coordinates[:2]-archive['coordinates_bohr'][:2]))),
            maximum_energy_difference_hartree=float(np.max(abs(energies[:2]-archive['potential_energies_hartree'][:2]))))
    receipt=dict(model=model,case=case,steps=steps,cpu_cores=cores,torch_version=torch.__version__,
        seconds=time.perf_counter()-started,validation=validation)
    (output/'provenance.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt),flush=True)
    return result

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('model',choices=['mace-omol','aimnet2-nse']);parser.add_argument('case',choices=['endo','exo'])
    parser.add_argument('--steps',type=int,default=500);parser.add_argument('--verify-archive',action='store_true')
    args=parser.parse_args();propagate(args.model,args.case,args.steps,args.verify_archive)
