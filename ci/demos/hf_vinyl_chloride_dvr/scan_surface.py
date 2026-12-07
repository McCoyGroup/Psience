"""Rigid-monomer HF--vinyl chloride scan: omegaB97M-V/def2-SVP, VV10.

Coordinates are R (COM separation), phi (azimuth), z=cos(theta).
The F end points inward; H points away from the vinyl chloride COM.
Run: python scan_surface.py --chunk 0 --chunks 16 --threads 2
All energies use Psience's public PySCF evaluator. SCF nonconvergence raises.
"""
import argparse,json,time,os
from pathlib import Path
import numpy as np
from McUtils.Data import UnitsData
from McUtils.Coordinerds import CoordinateSet,SphericalCoordinates,CartesianCoordinates3D
from McUtils.Scaffolding import NumpyTreeArchive
from McUtils.Zachary import Interpolator
from Psience.Molecools import Molecule

ROOT=Path(__file__).resolve().parent
A2B=UnitsData.convert('Angstroms','BohrRadius')

def model():
    vc=json.loads((ROOT/'data/optimized_vinyl_chloride.json').read_text())
    hf=json.loads((ROOT/'data/optimized_hf.json').read_text())
    frozen=ROOT/'data/frozen_frame.json'
    if frozen.exists():
        xyz=json.loads(frozen.read_text())['coords_bohr']
        scaffold=Molecule(vc['atoms'],xyz,bonds=vc['bonds'])
    else:
        scaffold=Molecule(vc['atoms'],vc['coords_bohr'],bonds=vc['bonds']).get_embedded_molecule(embed_properties=False)
        scaffold=scaffold.modify(coords=np.asarray(scaffold.coords)-scaffold.center_of_mass)
        xyz=np.array(scaffold.coords)
        if np.max(abs(xyz[:,2]))>1.e-3:
            raise ValueError('vinyl chloride must be planar in its principal-axis frame')
        xyz[:,2]=0.
        scaffold=scaffold.modify(coords=xyz)
    diatom=Molecule(hf['atoms'],hf['coords_bohr'],bonds=hf['bonds'])
    d=float(np.linalg.norm(np.asarray(diatom.coords)[1]-np.asarray(diatom.coords)[0]))
    masses=np.asarray(diatom.atomic_masses)
    offsets=np.array([-masses[1],masses[0]])/masses.sum()*d
    return vc,hf,scaffold,diatom,offsets

def geometry(q,scaffold,offsets):
    r,phi,z=np.asarray(q)
    unit=np.asarray(CoordinateSet([[1.,phi,np.arccos(z)]],SphericalCoordinates).convert(
        CartesianCoordinates3D,axes=[[1.,0.,0.],[0.,0.,-1.]]))[0]
    return np.concatenate([np.asarray(scaffold.coords),(r+offsets[:,None])*unit],axis=0)

def points():
    rs=np.array([3.,3.6,4.2,5.,6.,7.5])*A2B
    phis=np.arange(12)*2*np.pi/12
    zs=np.linspace(-1.,1.,7)
    rows=[]
    for i,r in enumerate(rs):
        for j,phi in enumerate(phis):
            for k,z in enumerate(zs):
                if z<0:continue  # planar scaffold: reflect the upper hemisphere
                if abs(z)==1 and j!=0:continue  # pole geometries do not depend on phi
                rows.append(dict(id=f'r{i:02d}_p{j:02d}_z{k:02d}',q=[float(r),float(phi),float(z)],
                                 index=[i,j,k],kind='mesh'))
    rng=np.random.default_rng(932)
    for i,q in enumerate(rng.uniform([3.25*A2B,0.,-.85],[6.3*A2B,2*np.pi,.85],size=(16,3))):
        rows.append(dict(id=f'check{i:02d}',q=q.tolist(),kind='validation'))
    for i,q in enumerate([[4.2*A2B,.4,.4],[4.2*A2B,.4,-.4],
                          [5.*A2B,2.1,.65],[5.*A2B,2.1,-.65]]):
        rows.append(dict(id=f'symmetry{i:02d}',q=q,kind='symmetry'))
    extra=ROOT/'data/validation_points.json'
    if extra.exists():rows.extend(json.loads(extra.read_text()))
    return rows

def assemble():
    rows=[json.loads((ROOT/'data/scan_points'/(p['id']+'.json')).read_text()) for p in points()]
    raw=[r for r in rows if r['kind']=='mesh']
    rs=np.unique([r['q'][0] for r in raw]);phi=np.unique([r['q'][1] for r in raw])
    upper=np.unique([r['q'][2] for r in raw]);z=np.r_[-upper[:0:-1],upper]
    phi=np.r_[phi,phi[0]+2*np.pi]
    energy=np.full((len(rs),len(phi),len(z)),np.nan)
    for row in raw:
        i,j,k=row['index'];energy[i,j,k]=energy[i,j,len(z)-1-k]=row['energy_hartree']
    energy[:,:-1,0]=energy[:,0,0,None];energy[:,:-1,-1]=energy[:,0,-1,None]
    energy[:,-1]=energy[:,0]
    assert np.isfinite(energy).all()
    checks=[r for r in rows if r['kind']!='mesh']
    qs=np.array([r['q'] for r in checks]);es=np.array([r['energy_hartree'] for r in checks])
    reference=sum(json.loads((ROOT/'data'/('optimized_'+name+'.json')).read_text())['energy_hartree']
                  for name in ['hf','vinyl_chloride'])
    values=energy-reference;exact=es-reference
    cm=UnitsData.convert('Hartrees','Wavenumbers')
    mesh=np.stack(np.meshgrid(rs,phi,z,indexing='ij'),axis=-1)
    dense=np.stack(np.meshgrid(np.linspace(rs[0],rs[-1],61),np.linspace(phi[0],phi[-1],73),
                               np.linspace(-1,1,33),indexing='ij'),axis=-1)
    candidates={name:Interpolator(mesh,values,interpolation_order=order,periodic=[False,True,False])
                for name,order in [('linear',1),('cubic',3)]}
    # Compress the repulsive wall before cubic interpolation. The offset is
    # twice the lowest sampled interaction energy, independent of holdouts.
    # The inverse transform keeps the interpolated energy above this floor.
    log_floor=2*float(values.min())
    log_spline=Interpolator(mesh,np.log(values-log_floor),interpolation_order=3,periodic=[False,True,False])
    candidates['log-cubic']=lambda q:log_floor+np.exp(log_spline(q))
    errors={name:(f(qs)-exact)*cm for name,f in candidates.items()}
    minimums={name:float(np.min(f(dense))) for name,f in candidates.items()}
    low=exact<exact.min()+1500/cm
    rms={name:float(np.sqrt(np.mean(e[low]**2))) for name,e in errors.items()}
    undershoot=float((values.min()-minimums['cubic'])*cm)
    observed_minimum=min(float(values.min()),float(exact.min()))
    acceptable=[name for name in candidates if minimums[name]>=observed_minimum-100/cm]
    choice=min(acceptable,key=lambda name:rms[name])
    selection=dict(interpolation=choice,low_energy_validation_RMS_cm_1=rms,
        cubic_below_lowest_sample_cm_1=undershoot,
        log_energy_floor_cm_1=log_floor*cm,
        dense_interaction_minimum_cm_1={k:v*cm for k,v in minimums.items()},
        rule='Among periodic linear, raw cubic, and log-cubic interpolants, reject dense minima more than 100 cm^-1 below the lowest independently observed energy, then select the smallest low-energy validation RMS. The log offset is twice the lowest grid interaction energy.')
    (ROOT/'data/interpolation_validation.json').write_text(json.dumps(selection,indent=2)+'\n')
    tree=dict(r_bohr=rs,phi_radians=phi,cos_theta=z,energy_hartree=energy,
        validation_q=qs,validation_energy_hartree=es,interpolation=choice,
        log_energy_floor_hartree=log_floor,electronic_points=len(rows))
    tmp=ROOT/'data'/('surface.'+str(os.getpid())+'.npz')
    NumpyTreeArchive.from_tree(tree).save(tmp);tmp.replace(ROOT/'data/surface.npz')
    print('Saved data/surface.npz',len(rows),'electronic points',selection,flush=True)

def run(args):
    vc,hf,scaffold,diatom,offsets=model()
    coords=geometry([5*A2B,0.,0.],scaffold,offsets)
    bonds=list(scaffold.bonds)+[(len(scaffold.atoms),len(scaffold.atoms)+1,1)]
    mol=Molecule(list(scaffold.atoms)+list(diatom.atoms),coords,bonds=bonds,guess_bonds=False)
    spec=dict(vc['method']);spec['threads']=args.threads
    evaluator=mol.get_energy_evaluator(spec)
    folder=ROOT/'data/scan_points';folder.mkdir(exist_ok=True,parents=True)
    for p in points()[args.chunk::args.chunks]:
        path=folder/(p['id']+'.json')
        if path.exists():continue
        t0=time.perf_counter()
        e=float(mol.calculate_energy(geometry(p['q'],scaffold,offsets),evaluator=evaluator))
        row=dict(p,energy_hartree=e,seconds=time.perf_counter()-t0,threads=args.threads)
        tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(row,indent=2)+'\n');tmp.replace(path)
        print(p['id'],e,row['seconds'],flush=True)
    if all((folder/(p['id']+'.json')).exists() for p in points()):assemble()

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--chunk',type=int,default=0);p.add_argument('--chunks',type=int,default=1)
    p.add_argument('--threads',type=int,default=1)
    p.add_argument('--assemble-only',action='store_true')
    args=p.parse_args()
    if args.assemble_only:assemble()
    else:run(args)
