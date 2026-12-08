"""Matrix VPT spectra of a fixed, truncated water-trimer Hamiltonian.

All 21 normal modes are retained. The input supplies cubic and semi-diagonal
quartic force constants and dipole derivatives through cubic degree. Matrix
VPT2 discovers the resonance groups. The O-H comparison holds those groups
and the second-order effective transition dipole fixed while extending only
the effective Hamiltonian through third order.
"""
from pathlib import Path
import argparse,hashlib,json,time
import numpy as np
from McUtils.Scaffolding import NumpyTreeArchive
from Psience.VPT2 import VPTRunner,VPTAnalyzer
from Psience.Spectra import DiscreteSpectrum

EXPANSION=dict(potential=2,kinetic=2,dipole=2)

def oh_targets(reference):
    fundamentals=np.eye(21,dtype=int)[15:]
    groups=[np.asarray(g,int) for g in reference['resonance_groups']
        if any(np.any(np.all(g==state,axis=1)) for state in fundamentals)]
    targets=np.unique(np.concatenate([np.zeros((1,21),int),fundamentals,*groups]),axis=0)
    return targets,groups

def calculate(force_field,targets,groups,order,transition_moments=True):
    start=time.perf_counter()
    target_property='intensities'
    runner,_=VPTRunner.construct(str(force_field),targets,order=order,
        expansion_order=EXPANSION.copy(),degeneracy_specs='auto' if groups is None else
        {'groups':groups,'group_filter':'unfiltered'},wigner_2n1=False,
        target_property=target_property,
        ignore_odd_order_energies=False,logger=False,operator_chunk_size=100000,
        zero_element_warning=False)
    wavefunctions=runner.get_wavefunctions();analyzer=VPTAnalyzer(wavefunctions)
    record=dict(states=np.asarray(wavefunctions.corrs.states.excitations,int),
        energies_hartree=np.asarray(wavefunctions.energies),
        energy_corrections=np.asarray(wavefunctions.corrs.energy_corrs),
        resonance_groups=[np.asarray(g.excitations,int) for g in analyzer.degenerate_states],
        effective_hamiltonians=analyzer.deperturbed_hamiltonians,
        harmonic_frequencies_hartree=np.asarray(runner.hamiltonian.modes.freqs),
        perturbation_order=order,expansion_order=EXPANSION.copy(),wigner_2n1=False,
        target_property=target_property)
    if transition_moments:
        record['effective_dipole_order2']=np.asarray(analyzer.deperturbed_transition_moments)
        spectrum=analyzer.spectrum
        record['spectrum_frequencies_cm_1']=np.asarray(spectrum.frequencies)
        record['spectrum_intensities_km_mol']=np.asarray(spectrum.intensities)
    record['wall_seconds']=time.perf_counter()-start
    return record

def frozen_dipole_spectrum(analyzer,blocks,fixed_dipole,order):
    """Use the native VPT analyzer to rotate one fixed effective dipole."""
    states=np.asarray(blocks['states'],int)
    ground=int(np.flatnonzero(np.sum(states,axis=1)==0)[0])
    zpe=float(np.sum(blocks['energy_corrections'][ground,:order+1]))
    frequencies=[];intensities=[];rotations=[];groups=[];covered={ground}
    for group,terms in zip(blocks['resonance_groups'],blocks['effective_hamiltonians']):
        indices=np.asarray([np.flatnonzero(np.all(states==state,axis=1))[0] for state in group])
        covered.update(map(int,indices))
        spectrum,rotation=analyzer.get_shifted_transformed_spectrum(zpe,group,states,
            list(terms[:order+1]),np.zeros(len(group)),fixed_dipole)
        frequencies.extend(spectrum.frequencies);intensities.extend(spectrum.intensities)
        rotations.append(rotation);groups.append(np.asarray(group,int))
    for index in sorted(set(range(len(states)))-covered):
        energy=float(np.sum(blocks['energy_corrections'][index,:order+1]))
        spectrum,rotation=analyzer.get_shifted_transformed_spectrum(zpe,states[index:index+1],states,
            [np.array([[energy]])],np.zeros(1),fixed_dipole)
        frequencies.extend(spectrum.frequencies);intensities.extend(spectrum.intensities)
        rotations.append(rotation);groups.append(states[index:index+1])
    return DiscreteSpectrum(np.asarray(frequencies),np.asarray(intensities)),groups,rotations

def main(args):
    output=Path(args.output);output.mkdir(parents=True,exist_ok=True)
    force_field=Path(args.force_field)
    cases=['full2','oh2','oh3'] if args.case=='all' else [args.case]
    for case in cases:
        if case=='full2':
            targets,groups,order=2,None,2
        else:
            reference_file=Path(args.reference) if args.reference else output/'full_vpt2.npz'
            reference=NumpyTreeArchive.load(str(reference_file)).unpack()
            # Accept the earlier matrix archive solely as resonance membership input.
            if 'resonance_groups' not in reference:reference['resonance_groups']=reference['resonance_blocks']
            targets,groups=oh_targets(reference);order=2 if case=='oh2' else 3
        print('Starting',case,'with fixed H(0)+H(1)+H(2), cubic dipole; all 21 modes',flush=True)
        record=calculate(force_field,targets,groups,order,transition_moments=case!='oh3')
        target=output/({'full2':'full_vpt2.npz','oh2':'oh_vpt2.npz','oh3':'oh_vpt3.npz'}[case])
        NumpyTreeArchive.from_tree(record).save(str(target))
        summary=dict(case=case,order=order,target_states=len(record['states']),
            group_sizes=[len(g) for g in record['resonance_groups']],seconds=record['wall_seconds'],
            force_field_sha256=hashlib.sha256(force_field.read_bytes()).hexdigest(),
            expansion_order=EXPANSION.copy(),wavefunction_rule='canonical matrix recurrence')
        target.with_suffix('.json').write_text(json.dumps(summary,indent=2)+'\n')
        print(json.dumps(summary),flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--force-field',default='data/water_trimer_force_field.fchk')
    parser.add_argument('--output',default='regenerated_vpt')
    parser.add_argument('--reference')
    parser.add_argument('--case',choices=['all','full2','oh2','oh3'],default='all')
    main(parser.parse_args())
