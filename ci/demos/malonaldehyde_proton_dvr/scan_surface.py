"""Frozen-frame proton-position scan: omegaB97M-V/def2-SVP with VV10.

Run from this folder: python scan_surface.py --chunk 0 --chunks 12 --threads 2
The starting structure in data/optimized_malonaldehyde.json is optimized with
Psience's PySCF evaluator. The scan averages its heavy frame with the reflected,
atom-permuted tautomer. x reflection reconstructs half the production mesh;
independently computed reflected validation points check that symmetry.
"""
import argparse, json, os, time
from pathlib import Path
import numpy as np
from McUtils.Data import UnitsData
from McUtils.Numputils import reflection_matrix, vec_normalize
from McUtils.Scaffolding import NumpyTreeArchive
from Psience.Molecools import Molecule

ROOT=Path(__file__).resolve().parent
A2B=UnitsData.convert('Angstroms','BohrRadius')

def model():
    source=json.loads((ROOT/'data/optimized_malonaldehyde.json').read_text())
    frozen=ROOT/'data/frozen_frame.json'
    if frozen.exists():
        return source,np.array(json.loads(frozen.read_text())['coords_bohr'])
    xyz=np.array(source['coords_bohr'])
    origin=(xyz[0]+xyz[4])/2
    x=vec_normalize(xyz[4]-xyz[0])
    # Positive y points into the O--H--O bridge, away from the carbon backbone.
    y=origin-xyz[2]; y=vec_normalize(y-x*np.dot(x,y))
    z=np.cross(x,y)
    xyz=(xyz-origin)@np.stack([x,y,z],axis=1)
    permutation=np.array([4,3,2,1,0,7,6,5,8])
    reflected=xyz[permutation]@reflection_matrix(np.array([1.,0.,0.]))
    frame=(xyz+reflected)/2
    # Only H8 moves; the averaging above applies to the scaffold.
    frame[8]=xyz[8]
    frame[:,2]=0
    return source,frame

def points():
    xs=np.linspace(0.,1.,9)*A2B
    ys=np.r_[[-.6,-.4,-.2],np.linspace(0.,1.,11),[1.3,1.6,1.9]]*A2B
    out=[dict(id=f'x{i:02d}_y{j:02d}',xy_bohr=[float(x),float(y)],kind='mesh',index=[i,j])
         for i,x in enumerate(xs) for j,y in enumerate(ys)]
    rng=np.random.default_rng(1106)
    for i,xy in enumerate(rng.uniform([-.8,-.2],[.8,.8],size=(12,2))*A2B):
        out.append(dict(id=f'check{i:02d}',xy_bohr=xy.tolist(),kind='validation'))
    # Independent positive/negative points test the reflection used above.
    for i,xy in enumerate([[.35,.2],[-.35,.2],[.65,.35],[-.65,.35]]):
        out.append(dict(id=f'symmetry{i:02d}',xy_bohr=(np.array(xy)*A2B).tolist(),kind='symmetry'))
    return out

def assemble():
    requested=points()
    rows=[json.loads((ROOT/'data/scan_points'/(p['id']+'.json')).read_text()) for p in requested]
    mesh=[r for r in rows if r['kind']=='mesh']
    xs=np.unique([r['xy_bohr'][0] for r in mesh]);ys=np.unique([r['xy_bohr'][1] for r in mesh])
    half=np.full((len(xs),len(ys)),np.nan)
    for row in mesh:half[tuple(row['index'])]=row['energy_hartree']
    assert np.isfinite(half).all()
    checks=[r for r in rows if r['kind']!='mesh']
    tree=dict(x_bohr=np.r_[-xs[:0:-1],xs],y_bohr=ys,
        energy_hartree=np.concatenate([half[:0:-1],half],axis=0),electronic_points=len(rows),
        validation_xy_bohr=np.array([r['xy_bohr'] for r in checks]),
        validation_energy_hartree=np.array([r['energy_hartree'] for r in checks]))
    tmp=ROOT/'data'/('surface.'+str(os.getpid())+'.npz')
    NumpyTreeArchive.from_tree(tree).save(tmp);tmp.replace(ROOT/'data/surface.npz')
    print('Saved data/surface.npz',len(rows),'electronic points',flush=True)

def run(args):
    source,frame=model()
    mol=Molecule(source['atoms'],frame,bonds=source['bonds'])
    spec=dict(source['method']);spec['threads']=args.threads
    # Strided chunks jump between unrelated geometries. A fresh atomic guess
    # avoids carrying a poorly suited density into the next scan point.
    spec['reuse_guess']=False
    evaluator=mol.get_energy_evaluator(spec)
    folder=ROOT/'data/scan_points'; folder.mkdir(exist_ok=True,parents=True)
    selected=points()[args.chunk::args.chunks]
    for p in selected:
        path=folder/(p['id']+'.json')
        if path.exists():continue
        point_evaluator=evaluator
        recovery=None
        if p['id'] in {'x01_y16','x02_y16'}:
            # The far-field hydrogen positions converge more reliably with a
            # level shift and earlier use of the backend's second-order SCF.
            recovery=dict(spec['scf_options'],max_cycle=20,level_shift=.2,damp=.1)
            point_evaluator=mol.get_energy_evaluator(dict(spec,scf_options=recovery))
        coords=frame.copy();coords[8]=[*p['xy_bohr'],0.]
        t0=time.perf_counter()
        e=float(mol.calculate_energy(coords,evaluator=point_evaluator))
        row=dict(p,energy_hartree=e,seconds=time.perf_counter()-t0,threads=args.threads)
        if recovery is not None:row['scf_recovery_options']=recovery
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
