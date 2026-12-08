"""Presentation of this water-trimer effective-Hamiltonian comparison."""
from pathlib import Path
import json
import numpy as np
import McUtils.Numputils as nput
from McUtils.Data import UnitsData
from McUtils.Docs import DemoHelpers
from McUtils.Readouts import ReadoutSection,ReadoutText,ReadoutEquation,ReadoutGrid
from Psience.Spectra import DiscreteSpectrum,HarmonicSpectrum

def positive(spectrum):
    mask=np.asarray(spectrum.frequencies)>0
    return DiscreteSpectrum(np.asarray(spectrum.frequencies)[mask],np.asarray(spectrum.intensities)[mask])

def mode_labels(molecule,modes):
    angstrom=UnitsData.convert('BohrRadius','Angstroms')
    bonds=[tuple(map(int,row[:2])) for row in molecule.bonds
           if molecule.atoms[int(row[0])]!=molecule.atoms[int(row[1])]]
    jac=nput.internal_coordinate_tensors(np.asarray(molecule.coords),bonds,order=1)[1]
    response=abs(modes.coords_by_modes@jac)**2;labels=[]
    for i in range(15,21):
        o,h=bonds[int(np.argmax(response[i]))]
        if molecule.atoms[o]=='H':o,h=h,o
        distance=min(np.linalg.norm(np.asarray(molecule.coords)[h]-np.asarray(molecule.coords)[j])
                     for j,a in enumerate(molecule.atoms) if a=='O' and j!=o)*angstrom
        kind='Hydrogen-bonded' if distance<2.3 else 'Free'
        labels.append(f'{kind} O–H stretch ν{i+1}; largest O{o+1}–H{h+1} response')
    return labels

def build_readout(molecule,modes,analyzer,full_reference,second,third,spectra,elapsed):
    harmonic=HarmonicSpectrum.from_mol(molecule,modes=modes,dipole_derivatives=molecule.dipole_derivatives)
    full=analyzer.spectrum;oh2,oh3=map(positive,spectra)
    validation=json.loads(Path('data/effective_spectra_validation.json').read_text())
    upper=500*np.ceil(max(np.max(s.frequencies) for s in [oh2,oh3])/500)
    plots=[]
    for values,labels,bounds,title,identifier in [
        ([positive(harmonic),positive(full)],['Harmonic','Matrix VPT2'],(0,4500),
         'Positive-frequency IR from the full 21-mode calculation','trimer_full_ir'),
        ([oh2,oh3],['VPT2 effective Hamiltonian','VPT3 effective Hamiltonian'],(3000,4200),
         'O–H absorption: one fixed effective dipole','trimer_order_ir'),
        ([oh2,oh3],['VPT2 effective Hamiltonian','VPT3 effective Hamiltonian'],(3200,3550),
         'Hydrogen-bonded O–H region','trimer_bonded_ir'),
        ([oh2,oh3],['VPT2 effective Hamiltonian','VPT3 effective Hamiltonian'],(3550,4050),
         'Free O–H region and its resonance partners','trimer_free_ir'),
        ([oh2,oh3],['VPT2 effective Hamiltonian','VPT3 effective Hamiltonian'],(0,upper),
         'Absorption across the entire O–H resonance space','trimer_manifold_ir')]:
        graphic=DemoHelpers.spectrum_overlay(values,labels,breadth=8,freq_range=bounds,title=title,id=identifier)
        if identifier in {'trimer_full_ir','trimer_order_ir','trimer_manifold_ir'}:
            graphic.get_graphics().image_size=(1000,420)
        graphic.caption+=' Line strengths are in km/mol; density is in km/mol per cm⁻¹. No separate peak normalization is applied.'
        plots.append(graphic)
    methods=[];frequencies=[];intensities=[]
    for label,spectrum in [('VPT2',oh2),('VPT3 effective Hamiltonian',oh3)]:
        mask=(spectrum.frequencies>=3000)&(spectrum.frequencies<=4200)
        f=np.asarray(spectrum.frequencies)[mask];strength=np.asarray(spectrum.intensities)[mask]
        strongest=np.argsort(strength)[-10:];strongest=strongest[np.argsort(f[strongest])]
        methods.extend([label]*len(strongest));frequencies.extend(f[strongest]);intensities.extend(strength[strongest])
    report=DemoHelpers.publish('matrix_analytic_vpt',
        'Water-trimer IR: second- and third-order effective Hamiltonians',
        'Calculate the full-dimensional VPT2 infrared spectrum, then compare the O–H absorption '
        'obtained from second- and third-order effective Hamiltonians. The bare force field, '
        'dipole expansion, resonance groups and effective transition dipole are held fixed.',
        ReadoutSection(ReadoutText('The Gaussian RMP2-FC/aug-cc-pVDZ checkpoint supplies the cyclic '
            'water-trimer minimum, all 21 normal modes, cubic and semi-diagonal quartic force constants, '
            'and dipole derivatives through cubic degree. Psience constructs the vibrational Hamiltonian, '
            'finds the resonance groups, computes the matrix perturbation expansions, and rotates the '
            'transition moments into the mixed eigenstates.'),
            DemoHelpers.molecular_scene(molecule,'Cyclic water trimer at its MP2/aug-cc-pVDZ minimum',
                subplot_kw={'visibility_loading':True}),
            DemoHelpers.mode_gallery(molecule,np.arange(15,21),mode_labels(molecule,modes)),
            title='The six O–H stretches'),
        plots[0],
        ReadoutSection(
            ReadoutEquation(r'\hat H_{\mathrm{bare}}=\hat H^{(0)}+\hat H^{(1)}+\hat H^{(2)},\qquad '
                r'\boldsymbol\mu_{\mathrm{bare}}(Q)=\sum_{r=0}^{3}\frac{1}{r!}\boldsymbol\mu^{(r)}:Q^{\otimes r}'),
            ReadoutText('Q denotes the 21 normal coordinates. The same quartic force field and the same '
                'cubic dipole polynomial are used throughout. The O–H model space contains the six '
                'stretch fundamentals and every partner in their matrix-VPT2 resonance groups. '
                f'It has {len(third["states"])} reference states including the ground state; all 21 modes '
                'remain in the virtual-state sums.'),
            ReadoutEquation(r'\mathbf H_{\mathrm{eff}}^{[p]}=\sum_{k=0}^{p}\mathbf H_{\mathrm{eff}}^{(k)},\qquad '
                r'\mathbf H_{\mathrm{eff}}^{[p]}\mathbf U^{[p]}=\mathbf U^{[p]}\mathbf E^{[p]},\quad p=2,3'),
            ReadoutEquation(r'\boldsymbol\mu_{0a}^{[p]}=\sum_n\boldsymbol M_{0n}^{[2]}U_{na}^{[p]},\qquad '
                r'I_{0a}^{[p]}\propto(E_a^{[p]}-E_0^{[p]})\left|\boldsymbol\mu_{0a}^{[p]}\right|^2'),
            ReadoutText('M is the second-order effective transition dipole, evaluated once and reused. '
                'Only the effective Hamiltonian is extended to third order. Its new eigenvalues move '
                'the lines; its new eigenvectors redistribute their intensities. This isolates the '
                'effect of the higher-order Hamiltonian without adding new force constants or '
                'higher-order dipole corrections.'),
            ReadoutText('For this Hamiltonian, odd-order diagonal corrections vanish by parity. '
                'The isolated hydrogen-bonded stretch lines therefore coincide at these two orders. '
                'The free-OH resonance block changes through its third-order off-diagonal couplings.'),
            title='A fixed molecular model; two effective Hamiltonians'),
        plots[1],
        ReadoutGrid([[plots[2],plots[3]]],collapse_below=1000,col_spacing=20),
        plots[4],
        ReadoutText('The broad view includes every member of the O–H resonance space. '
            'The fraction of squared transition moment outside 3000–4200 cm⁻¹ increases from '
            f'{100*(1-validation["absorption"][0]["OH_window_transition_moment_strength_fraction"]):.1f}% '
            'at second order to '
            f'{100*(1-validation["absorption"][1]["OH_window_transition_moment_strength_fraction"]):.1f}% '
            'at third order. The large displacements of weak partner levels indicate poor '
            'order-to-order stability in that part of the local force-field model.'),
        DemoHelpers.table('Ten strongest O–H lines in each spectrum',
            {'calculation':methods,'frequency_cm_1':frequencies,'line_strength_km_mol':intensities}),
        ReadoutSection(ReadoutText('The comparison is made between spectra, without assigning each '
            'mixed level to one harmonic fundamental. In the full calculation, the local quartic '
            f'expansion produces {validation["full_VPT2_negative_gap_states"]} nonphysical negative '
            'soft-mode excitation energies; these remain in the saved numerical results. The overview '
            'shows only positive-frequency absorption. The O–H reference contains none of those '
            'negative-gap levels. This comparison tests the stretch resonance manifold; it does '
            'not establish convergence of the large-amplitude intermolecular motions.'),
            title='Scope of the normal-coordinate model'),
        DemoHelpers.table('Matrix calculation times on one CPU core',{
            'calculation':['Full VPT2 spectrum','O–H reference: H_eff through order 2 and M through order 2',
                           'O–H H_eff through order 3; reuse the reference M'],
            'target_states':[len(full_reference['states']),len(second['states']),len(third['states'])],
            'seconds':[full_reference['wall_seconds'],second['wall_seconds'],third['wall_seconds']]}),
        DemoHelpers.fields('Calculation',{'normal_modes':21,'bare_Hamiltonian_highest_order':2,
            'bare_potential_highest_derivative':4,'bare_dipole_highest_derivative':3,
            'fixed_effective_dipole_order':2,'OH_reference_states':len(third['states']),
            'OH_resonance_group_sizes':[len(g) for g in third['resonance_groups']],
            'full_VPT2_seconds_this_run':elapsed}),
        model='Unscaled Gaussian RMP2-FC/aug-cc-pVDZ cubic/semi-diagonal quartic force field. '
            'The notebook recomputes full matrix VPT2. The higher-order O–H effective blocks are '
            'archived and diagonalized in the notebook with a fixed second-order effective dipole. '
            'regenerate_water_trimer_vpt.py recomputes the archived matrix calculations from the '
            'bundled checkpoint; no electronic-structure installation is needed.',
        html_options={'offline':False,'mathjax':True,'x3dom_path':'inline','scene_size':(430,300)})
    return report
