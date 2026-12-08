"""Vibrationally adiabatic water rocking with native Psience DVRs."""
import numpy as np
from Psience.AnalyticModels import AnalyticKineticEnergyConstructor as K,AnalyticModel
from Psience.DVR import CartesianDVR,RingDVR,PotentialOptimizedDVR,DVRWavefunctions
from McUtils.Zachary import Interpolator

def angular_kinetics(model):
    s=K.sym;coordinates=s.symbols('alpha beta gamma',real=True)
    metric=K.rigid_rotor_gmatrix(coordinates,model['inertia_fixed_oxygen'],ordering='xyz')
    # The fixed-origin rotor's volume is a constant times cos(beta); the
    # constant cancels from the logarithmic derivatives and normalization.
    pseudo=K.pseudopotential_from_metric(coordinates,metric,volume_element=s.cos(coordinates[1]))
    def function(expr):
        if expr==0:return 0.
        native=AnalyticModel.lambdify(coordinates,expr)
        return lambda q:np.broadcast_to(native(np.asarray(q)),np.shape(q)[:-1])
    g=[[function(metric[i,j]) for j in range(3)] for i in range(3)]
    gd=[function(s.diff(metric[i,i],coordinates[i],2)) for i in range(3)]
    vp=function(pseudo)
    return g,gd,vp

def stretch_dvrs(model,energies,divs=129,states=3):
    r=model['OH_distances_bohr'];cut_values=np.asarray(energies)
    mass=float(model['atomic_masses'][int(model['donor_hydrogen'])])
    solver=CartesianDVR(domain=(r[0],r[-1]),divs=divs,mass=mass,logger=False)
    grid=solver.grid(domain=(r[0],r[-1]),divs=divs)
    kinetic=solver.kinetic_energy(grid=grid,mass=mass)
    function=Interpolator(r,cut_values.T,interpolation_order=3)
    values=function(grid)
    levels=[];vectors=[]
    for cut in values.T:
        result=solver.run(grid=grid,kinetic_energy=kinetic,potential_values=cut,
            num_wfns=states,diag_mode='dense')
        levels.append(result.wavefunctions.energies);vectors.append(result.wavefunctions.wavefunctions)
    return np.asarray(levels),np.asarray(vectors),grid

def angular_potential(model,levels,channel=0):
    axes=model['orientation_axes'];shape=tuple([len(axes[0])-1]+[len(a) for a in axes[1:]])
    tensor=np.asarray(levels)[:,channel].reshape(shape)
    tensor=np.concatenate([tensor,tensor[:1]],axis=0)
    grid=np.stack(np.meshgrid(*axes,indexing='ij'),axis=-1)
    return Interpolator(grid,tensor,interpolation_order=3,periodic=(True,False,False))

def solve_angular(model,potential,keep=(13,17,17),primitive_divs=(31,81,101),num_states=6,modals=None):
    g,gd,vp=angular_kinetics(model);axes=model['orientation_axes']
    if modals is None:
        # Cut eigenstates define the optimized product basis; the final
        # Hamiltonian retains the full 3D effective potential and kinetic tensor.
        samples=model['orientation_samples'];minimum=samples[int(np.argmin(potential(samples)))]
        modals=[]
        for i,axis in enumerate(axes):
            def full(x,i=i):
                x=np.asarray(x);q=np.broadcast_to(minimum,x.shape+(3,)).copy();q[...,i]=x;return q
            def cut(x,full=full):return potential(full(x))+(vp(full(x)) if callable(vp) else vp)
            def metric(x,i=i,full=full):return np.broadcast_to(g[i][i](full(x)) if callable(g[i][i]) else g[i][i],np.shape(x))
            def derivative(x,i=i,full=full):return np.broadcast_to(gd[i](full(x)) if callable(gd[i]) else gd[i],np.shape(x))
            cls=RingDVR if i==0 else CartesianDVR
            solver=cls(domain=(axis[0],axis[-1]),divs=primitive_divs[i],mass=1.,
                g=metric,g_deriv=derivative,potential_function=cut,logger=False)
            modals.append(solver.run(num_wfns=max(keep[i],25),diag_mode='dense').wavefunctions)
    solver=PotentialOptimizedDVR([w[:n] for w,n in zip(modals,keep)],mass=[1.,1.,1.],
        g=g,g_deriv=gd,potential_function=potential,include_pseudopotential=True,
        pseudopotential_function=vp,logger=False)
    result=solver.run(num_wfns=num_states)
    rotations=result.grid[1]
    transforms=[np.asarray(w[:n].wavefunctions)@rotation for w,n,rotation in zip(modals,keep,rotations)]
    coefficients=np.einsum('ai,bj,ck,ijkn->abcn',*transforms,
        result.wavefunctions.wavefunctions.reshape(tuple(keep)+(num_states,)),optimize=True)
    grid=np.stack(np.meshgrid(*[w.grid for w in modals],indexing='ij'),axis=-1)
    expanded=DVRWavefunctions(energies=result.wavefunctions.energies,
        wavefunctions=coefficients.reshape(-1,num_states),grid=grid)
    np.testing.assert_allclose(expanded.overlap(expanded),np.eye(num_states),atol=1e-9)
    return result,expanded,modals
