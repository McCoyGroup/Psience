"""One-sided, constrained peroxide scan and native vibrational corrections."""
from pathlib import Path
import argparse,json,os,sys,time
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('stage',choices=['scan','point'])
parser.add_argument('--output',type=Path,default=Path('regenerated'))
parser.add_argument('--model-dir',type=Path,required=True,
    help='Native MACE evaluator cache; the large model is not bundled')
parser.add_argument('--index',type=int,choices=range(7),default=0)
parser.add_argument('--spacing',type=float,default=.4)
parser.add_argument('--cores',type=int,default=1)
args=parser.parse_args()
if args.cores<1:parser.error('--cores must be positive')
ROOT=args.output.resolve()
ROOT.mkdir(parents=True,exist_ok=True)
MODEL_DIR=str(args.model_dir.resolve())
CORES=args.cores
os.environ.update(PYTHONDONTWRITEBYTECODE='1',MPLCONFIGDIR=str(ROOT/'cache/mpl'),
    NUMBA_CACHE_DIR=str(ROOT/'cache/numba'),OMP_NUM_THREADS=str(CORES),
    OPENBLAS_NUM_THREADS=str(CORES),MKL_NUM_THREADS=str(CORES))
sys.dont_write_bytecode=True
import numpy as np,torch
torch.set_num_threads(CORES)
from McUtils.Data import UnitsData
from McUtils.Scaffolding import NumpyTreeArchive,NullLogger,Checkpointer
from McUtils.Devutils import fingerprint
import McUtils.Coordinerds as co
import McUtils.Numputils as nput
from Psience.Molecools import Molecule
from Psience.Modes import NormalModes
from Psience.VPT2 import VPTRunner,KineticTerms,PotentialLikeTerm
from peroxide_analysis import oh_stretch_mode

def setup():
    source=json.loads((ROOT/'minimum.json').read_text())
    mol=Molecule(source['atoms'],source['coordinates'],bonds=[(int(i),int(j),order) for i,j,order in source['bonds']],
        internals=source['zmatrix'],charge=0,spin=1)
    evaluator=mol.get_energy_evaluator('mace:omol/extra_large',device='cpu',
        model_dir=MODEL_DIR,
        use_internals=False,default_dtype='float64')
    import hashlib
    model_file=Path(MODEL_DIR)/'mace/MACE-omol-0-extra-large-1024.model'
    if hashlib.sha256(model_file.read_bytes()).hexdigest()!=source['model_sha256']:
        raise ValueError('The MACE weights do not match the archived model SHA256')
    return source,mol,evaluator

def scan():
    source,mol,cart_evaluator=setup();tor=tuple(source['torsion_atoms'])
    # The equivalent gauche wells are connected through the trans configuration.
    minimum=source['torsion_radians']
    barrier=np.copysign(np.pi,minimum)
    offsets=np.linspace(0.,barrier-minimum,7)
    index=co.zmatrix_indices(source['zmatrix'],tor)
    rigid=mol.get_scan_coordinates([[0.,float(offsets[-1]),7]],which=[index],
        internals='convert',strip_embedding=True,shift=True)
    rigid=np.asarray(rigid).reshape(7,len(mol.atoms),3)
    rigid_energy=np.asarray(mol.calculate_energy(rigid,evaluator=cart_evaluator))
    # The scan driver uses the molecule's Z-matrix to hold the selected torsion.
    scanner=mol.get_energy_evaluator('mace:omol/extra_large',device='cpu',
        model_dir=MODEL_DIR,default_dtype='float64')
    started=time.perf_counter()
    flags,relaxed,metadata=mol.relaxed_scan([[0.,float(offsets[-1]),7]],[tor],evaluator=scanner,
        method='quasi-newton',tol=1.e-5,max_iterations=800,logger=False,reembed=False,
        line_search=True,max_displacement=.1,
        retry_options=[dict(tol=2.e-5,max_iterations=1200)])
    relaxed=np.asarray(relaxed).reshape(7,len(mol.atoms),3)
    relaxed_energy=np.asarray(mol.calculate_energy(relaxed,evaluator=cart_evaluator))
    actual=np.asarray(nput.internal_coordinate_tensors(relaxed,[tor],order=0)[0]).reshape(-1)
    residual=np.angle(np.exp(1j*(actual-(minimum+offsets))))
    assert np.max(abs(residual))<1.e-6,residual
    assert np.all(relaxed_energy<=rigid_energy+1.e-7)
    arrays=dict(torsions_radians=minimum+offsets,rigid_coordinates_bohr=rigid,
        relaxed_coordinates_bohr=relaxed,rigid_energies_hartree=rigid_energy,
        relaxed_energies_hartree=relaxed_energy,converged=np.asarray(flags),
        constraint_error_radians=residual)
    NumpyTreeArchive.from_tree(arrays).save(ROOT/'scan.npz')
    result=dict(seconds=time.perf_counter()-started,converged=np.asarray(flags).tolist(),
        maximum_constraint_error_radians=float(np.max(abs(residual))),
        energy_lowering_kcal_mol=((rigid_energy-relaxed_energy)*UnitsData.convert('Hartrees','Kilocalories/Mole')).tolist())
    (ROOT/'scan_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result),flush=True)

def point(index,spacing=.4):
    source,base,cart_evaluator=setup();started=time.perf_counter()
    if index==0:
        coords=np.asarray(base.coords)  # the independently converged minimum
    else:
        data=NumpyTreeArchive.load(ROOT/'scan.npz').unpack()
        coords=data['relaxed_coordinates_bohr'][index]
    # Intrinsic finite charts remove the torsion at every displacement and
    # retain its nonlinear constraint curvature in potential derivatives.
    clamped=base.modify(coords=coords,internals={'zmatrix':source['zmatrix'],
        'constraints':[tuple(source['torsion_atoms'])]})
    assert clamped.internal_coordinates.shape==(41,)
    # Native wrapper supplies a uniform bohr/Hartree interface around MACE's
    # angstrom/eV backend before applying the intrinsic coordinate chart.
    cartesian_function=base.get_energy_function(evaluator=cart_evaluator)
    checkpoint=Checkpointer.from_file(str(ROOT/f'cartesian_{index:02d}_h{spacing:g}.hdf5'))
    def function(c,order=0):
        key=fingerprint({'coordinates_bohr':np.asarray(c),'order':order,
            'model_sha256':source['model_sha256'],'units':'Hartree/Bohr'})
        def evaluate():
            return {f'order_{i}':value for i,value in enumerate(cartesian_function(c,order=order))}
        with checkpoint:
            values=checkpoint.cached_eval(key,evaluate)
        return [values[f'order_{i}'] for i in range(order+1)]
    evaluator=clamped.get_energy_evaluator({'potential_function':function,
        'use_internals':'reembed','distance_units':'BohrRadius','batched_orders':True,
        'analytic_derivative_order':2})
    energy,gradient,hessian=evaluator.evaluate(coords,order=2,unembed_derivatives=False)
    gmatrix=clamped.get_gmatrix()
    modes=NormalModes.from_fg(clamped.internal_coordinates.system,hessian,gmatrix,
        origin=clamped.internal_coordinates,dimensionless=True,remove_transrot=False,
        zero_freq_cutoff=None,masses=clamped.atomic_masses)
    frequencies=np.asarray(modes.freqs)
    assert len(frequencies)==41 and np.min(frequencies)>0,frequencies*UnitsData.hartrees_to_wavenumbers
    print(json.dumps({'stage':'harmonic','index':index,'minimum_frequency_cm_1':float(min(frequencies)*UnitsData.hartrees_to_wavenumbers),
        'gradient_max':float(np.max(abs(gradient))),'seconds':time.perf_counter()-started}),flush=True)
    raw=evaluator.partial_force_field(coords,modes=modes,order=4,mesh_spacing=spacing,
        analytic_derivative_order=2,stencil=3,unembed_derivatives=False)
    transform=[modes.coords_by_modes]
    second=nput.tensor_reexpand(transform,raw[1:3])[1]
    cubic=nput.tensor_reexpand(transform,[0,raw[3]],axes=[-1,1])[-1]
    cubic=nput.symmetrize_array(cubic)
    sampled_quartic=nput.tensor_reexpand(transform,[0,raw[4]],axes=[-1,2])[-1]
    # Only iijj quartics have a nonzero first-order ground-state expectation.
    # All cubic terms are retained for the second-order correction.
    quartic=nput.symmetrize_array(sampled_quartic,axes=[[0,1],[2,3]],
        symmetrization_mode='average',restricted_diagonal=True,
        mixed_block_symmetrize=True,out=np.zeros_like(sampled_quartic))
    np.testing.assert_allclose(np.diag(second),frequencies,atol=1.e-7,rtol=2.e-4)
    print(json.dumps({'stage':'potential_expansion','index':index,'seconds':time.perf_counter()-started}),flush=True)
    # Preserve the expensive native potential expansion before kinetic/VPT work.
    NumpyTreeArchive.from_tree(dict(frequencies_hartree=frequencies,
        mode_matrix=modes.matrix,mode_inverse=modes.inverse,gmatrix=gmatrix,
        gradient=gradient,hessian=hessian,cubic=cubic,quartic=quartic)).save(
        ROOT/f'potential_{index:02d}_h{spacing:g}.npz')
    kinetic=KineticTerms(clamped,modes=modes,logger=NullLogger(),use_internal_modes=True,strip_embedding=True).get_terms(2)
    pseudo=PotentialLikeTerm(clamped,modes=modes,logger=NullLogger(),use_internal_modes=True,strip_embedding=True).get_terms(0)
    oh_index,oh_share,_=oh_stretch_mode(source,clamped,modes)
    states=np.zeros((2,41),dtype=int);states[1,oh_index]=1
    runner,_=VPTRunner.construct(clamped,states,modes=modes,target_property='frequencies',
        potential_terms=[second,cubic,quartic],kinetic_terms=kinetic,
        pseudopotential_terms=pseudo,include_coriolis_coupling=False,
        use_internal_modes=True,undimensionalize_normal_modes=False,
        strip_embedding_coordinates=True,include_dipole=False,
        zero_element_warning=False,logger=False,order=2)
    wfns=runner.get_wavefunctions()
    corrections=np.asarray(wfns.corrs.energy_corrs)
    result=dict(index=index,spacing=spacing,energy_hartree=float(energy),
        harmonic_zpe_hartree=float(np.sum(frequencies)/2),
        vpt2_zpe_hartree=float(np.asarray(wfns.energies).reshape(-1)[0]),
        energy_corrections_hartree=corrections[:1].tolist(),seconds=time.perf_counter()-started)
    result['oh_stretch']=dict(index=index,spacing=spacing,mode_index=oh_index,
        oh_bond_response_share=float(oh_share[oh_index]),
        harmonic_frequency_cm_1=float(frequencies[oh_index]*UnitsData.hartrees_to_wavenumbers),
        vpt2_fundamental_cm_1=float(np.diff(wfns.energies)[0]*UnitsData.hartrees_to_wavenumbers),
        state_energies_hartree=np.asarray(wfns.energies).tolist(),
        energy_corrections_hartree=corrections.tolist())
    result['cpu_cores']=CORES
    prefix=f'point_{index:02d}_h{spacing:g}'
    NumpyTreeArchive.from_tree(dict(frequencies_hartree=frequencies,
        mode_matrix=modes.matrix,mode_inverse=modes.inverse,gmatrix=gmatrix,
        gradient=gradient,hessian=hessian,cubic=cubic,quartic=quartic,
        kinetic=kinetic,pseudopotential=pseudo)).save(ROOT/(prefix+'.npz'))
    (ROOT/(prefix+'.json')).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result),flush=True)

if __name__ == '__main__':
    minimum_file=ROOT/'minimum.json'
    if not minimum_file.exists():
        minimum_file.write_text((Path(__file__).parent/'data/molecule.json').read_text())
    if args.stage=='scan':scan()
    else:point(args.index,args.spacing)
