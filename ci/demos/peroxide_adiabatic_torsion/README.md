# tert-Butyl hydroperoxide: vibrationally adiabatic torsion

A relaxed MACE-OMol peroxide torsion scan with harmonic and VPT2 zero-point corrections from all 41 transverse vibrational coordinates. Track the harmonic and anharmonic O–H stretch frequency shifts along the path. Seven independent points on one side are compared with a rigid scan and reflected for the equivalent well.

Run `demo.ipynb` to reevaluate the native Psience ground and O–H one-quantum VPT2 calculations from the compact force-field archive. Frequency shifts are relative to the same electronic well geometry and are plotted in cm⁻¹. The notebook saves its HTML readout and numerical results in `../readouts`, outside this bundle.

`peroxide_analysis.py` reconstructs the native constrained molecular Hamiltonians. All cubic potential and linear kinetic coefficients are retained. The quartic potential and quadratic kinetic tensors retain every even-parity permutation that contributes to either target state's diagonal energy. The notebook compares all seven compact ground energies and O–H fundamentals with the full-tensor calculations.

The MACE weights are not included. Install the optional driver with `python -m pip install -r requirements-regeneration.txt` before running `regenerate_scan.py`. The script reruns the expensive electronic scan and transverse force fields from the supplied optimized minimum, with the same native Psience evaluators, constraint charts, force-field finite differences and VPT2 runner used to generate the archive. Its model cache must be outside the bundled data. The archived model SHA256 is checked before calculation. The archived force fields were generated with MACE 0.3.16 and Torch 2.14.1 on Linux x86-64; the optional requirements select Torch 2.11.0 on macOS, where the later pin has no Python 3.11 wheel.

For a new scan, run `python regenerate_scan.py scan --output regenerated --model-dir /path/to/model-cache --cores 16`. Then run the `point` stage for each `--index` from 0 through 6, with the same output and model-cache arguments. Repeat indices 0 and 6 with `--spacing 0.3` for the endpoint step check. `python compact_force_fields.py regenerated data` rebuilds the compact scientific input after these calculations finish. The original scan uses seven independent torsions from its gauche minimum to trans; reflection is applied only to the displayed responses.

The electronic scan and the full force-field generation are separate from the default notebook run. The notebook requires no neural-network evaluation or model download.
