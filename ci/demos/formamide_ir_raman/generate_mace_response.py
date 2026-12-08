"""MACE-oMOL minimum/modes and MACE-MDP charges, IR and Raman response.

Run with mace-torch 0.3.16 and the checkpoint files recorded in provenance.
The notebook itself uses the compact response archive and needs no MLIP install.
Adapted from Mark's compare_omol_mdp_raman.py prototype (2026-12-07).
"""
from pathlib import Path
import argparse,hashlib,importlib.metadata,json,os,sys,time
import numpy as np

def main(args):
    if args.runtime:sys.path.insert(0,str(Path(args.runtime).resolve()))
    from McUtils.Data import UnitsData
    from McUtils.Scaffolding import NumpyTreeArchive
    from McUtils.Zachary import FiniteDifferenceDerivative
    from Psience.ElectronicStructure import MACEBackend,ASECalculatorBackend
    from Psience.Molecools import Molecule
    from Psience.Spectra import HarmonicSpectrum
    from mace.calculators import mace_omol
    from mace.calculators.mace import MACECalculator
    from scipy.optimize import linear_sum_assignment
    import torch
    torch.set_num_threads(args.cores)
    started=time.perf_counter();output=Path(args.output);output.mkdir(parents=True,exist_ok=True)
    reference=NumpyTreeArchive.load(args.reference).unpack()
    atoms=list(reference['atoms']);bonds=[(int(i),int(j),float(o)) for i,j,o in reference['bonds']]
    mol=Molecule(atoms,reference['coordinates_bohr'],bonds=bonds,charge=0,spin=1)
    calc=mace_omol(model=Path(args.potential_checkpoint),device='cpu',default_dtype='float64')
    backend=MACEBackend(atoms,calculator=calc,charge=0,multiplicity=1)
    evaluator=mol.get_energy_evaluator('mace',backend=backend,use_internals=False)
    optimized=mol.optimize(evaluator=evaluator,method='quasi-newton',tol=1e-6,max_iterations=300,
        max_displacement=.08,line_search=True,reembed=True,logger=False)
    if isinstance(optimized,tuple):optimized=optimized[0]
    energy,gradient,hessian=optimized.calculate_energy(evaluator=evaluator,order=2)
    gradient=np.asarray(gradient);hessian=np.asarray(hessian).reshape(3*len(atoms),-1)
    np.testing.assert_allclose(hessian,hessian.T,atol=1e-9)
    hessian=(hessian+hessian.T)/2
    assert np.max(np.abs(gradient))<5e-6
    modes=optimized.get_normal_modes(potential_derivatives=[gradient,hessian],use_internals=False)
    assert np.all(modes.freqs>0)
    response=MACECalculator(model_paths=args.response_checkpoint,model_type='DipolePolarizabilityMACE',
        device='cpu',default_dtype='float64')
    response_backend=ASECalculatorBackend(atoms,calculator=response,charge=0,multiplicity=1)
    ba=UnitsData.convert('BohrRadius','Angstroms');ev=UnitsData.convert('Hartrees','ElectronVolts')
    # MDP checkpoint native alpha: e Angstrom^2 / V (not Angstrom^3).
    # This convention is checked against its bundled upstream example in the prototype.
    alpha_to_au=(ev/ba)**2/ev
    xyz=np.asarray(optimized.coords)*ba
    values=response_backend.calculate_results(xyz,['dipole','polarizability','charges'])
    charges=np.asarray(values['charges']);np.testing.assert_allclose(charges.sum(),0.,atol=1e-10)
    ase_atoms=response_backend.prep_ase(xyz).mol
    dmu,dalpha=response.get_dielectric_derivatives(ase_atoms)
    mu=[np.asarray(values['dipole'])/ba,np.asarray(dmu).reshape(3,-1).T]
    alpha=[np.asarray(values['polarizability'])*alpha_to_au,
        np.asarray(dalpha).reshape(9,-1).T.reshape(-1,3,3)*alpha_to_au*ba]
    np.testing.assert_allclose(alpha[0],alpha[0].T,atol=1e-9)
    np.testing.assert_allclose(alpha[1],alpha[1].swapaxes(-1,-2),atol=1e-9)
    # Independent McUtils nuclear differences check axis ordering and both unit conversions.
    def response_at(q):
        q=np.asarray(q);res=response_backend.calculate_results(q.reshape(-1,len(atoms),3)*ba,
            ['dipole','polarizability'])
        combined=np.concatenate([res['dipole']/ba,(res['polarizability']*alpha_to_au).reshape(-1,9)],axis=-1)
        return combined.reshape(q.shape[:-1]+(12,))
    finite=FiniteDifferenceDerivative(response_at,function_shape=((xyz.size,),(12,)),stencil=3).derivatives(
        np.asarray(optimized.coords).reshape(-1),mesh_spacing=.001).derivative_tensor(1)
    mu_error=float(np.max(np.abs(finite[:,:3]-mu[1])))
    alpha_error=float(np.max(np.abs(finite[:,3:].reshape(-1,3,3)-alpha[1])))
    assert mu_error<1e-4,mu_error
    assert alpha_error<1e-4,alpha_error
    # The full molecular dipole includes MDP atomic dipoles as well as its charge contribution.
    charge_dipole=np.einsum('n,nj->j',charges,np.asarray(optimized.coords))
    raman=HarmonicSpectrum.raman_from_mol(optimized,modes=modes,polarizability_derivatives=alpha)
    ir=HarmonicSpectrum.from_mol(optimized,modes=modes,dipole_derivatives=mu)
    refmol=Molecule(atoms,reference['coordinates_bohr'],bonds=bonds,
        potential_derivatives=[reference['gradient'],reference['hessian']])
    refmodes=refmol.get_normal_modes(use_internals=False)
    ref_ir=HarmonicSpectrum.from_mol(refmol,modes=refmodes,dipole_derivatives=reference['dipole'])
    ref_raman=HarmonicSpectrum.raman_from_mol(refmol,modes=refmodes,polarizability_derivatives=reference['polarizability'][1])
    mass=np.sqrt(np.repeat(optimized.atomic_masses,3))
    def mw(m):
        a=m.coords_by_modes*mass;return a/np.linalg.norm(a,axis=1,keepdims=True)
    overlap=(mw(refmodes)@mw(modes).T)**2
    ii,jj=linear_sum_assignment(-overlap);cm=UnitsData.convert('Hartrees','Wavenumbers')
    data=dict(atoms=atoms,bonds=bonds,coordinates_bohr=np.asarray(optimized.coords),energy_hartree=energy,
        gradient=gradient,hessian=hessian,dipole=mu,polarizability=alpha,charges=charges,
        charge_dipole_au=charge_dipole,atomic_dipole_sum_au=mu[0]-charge_dipole,
        frequencies_cm_1=modes.freqs*cm,raman_activities=raman.intensities,ir_intensities=ir.intensities,
        reference_mode_indices=ii,model_mode_indices=jj,squared_mode_overlaps=overlap[ii,jj],
        reference_frequencies_cm_1=refmodes.freqs*cm,reference_ir_intensities=ref_ir.intensities,
        reference_raman_activities=ref_raman.intensities)
    NumpyTreeArchive.from_tree(data).save(str(output/'response.npz'))
    provenance=dict(potential_model='MACE-oMOL-0 extra-large 1024',response_model='MACE-MDP',charge_model='MACE-MDP',
        potential_checkpoint_sha256=hashlib.sha256(Path(args.potential_checkpoint).read_bytes()).hexdigest(),
        response_checkpoint_sha256=hashlib.sha256(Path(args.response_checkpoint).read_bytes()).hexdigest(),
        response_repository='https://github.com/Nilsgoe/MACE-MDP',
        response_commit='91ca3140b25a272aad79a8baece2563c166fd766',
        reference_sha256=hashlib.sha256(Path(args.reference).read_bytes()).hexdigest(),
        native_alpha_units='e Angstrom^2 / V',alpha_native_to_au=alpha_to_au,
        archive_units={'geometry':'bohr','gradient':'Eh/bohr','hessian':'Eh/bohr^2',
            'dipole':'e bohr; derivatives per bohr','polarizability':'atomic units; derivatives per bohr','charges':'e'},
        maximum_force_Eh_bohr=float(np.max(np.abs(gradient))),charge_sum_e=float(charges.sum()),
        dipole_derivative_max_error_au=mu_error,polarizability_derivative_max_error_au=alpha_error,
        nuclear_check_step_bohr=.001,minimum_squared_mode_overlap=float(overlap[ii,jj].min()),
        cpu_cores=args.cores,seconds=time.perf_counter()-started,
        versions={key:importlib.metadata.version(key) for key in ['mace-torch','torch','ase','numpy']})
    (output/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print(json.dumps(provenance,indent=2),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['reference','potential-checkpoint','response-checkpoint','output']:p.add_argument('--'+name,required=True)
    p.add_argument('--cores',type=int,default=1);p.add_argument('--runtime')
    main(p.parse_args())
