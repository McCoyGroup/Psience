# Peroxide torsion and the full harmonic vibrational bath

Calculate the 0–500 cm⁻¹ vibrational state density of tert-butyl hydrogen peroxide with the full 41-mode adiabatic bath. Compare finite coupled torsion/bath bases, their numerical sensitivity and archived harmonic/VPT2 responses.

Run `launch.sh` (macOS/Linux) or `launch.cmd` (Windows), then execute `demo.ipynb`. The launchers install the pinned package versions in an isolated environment.


The notebook executes the coupled 42-coordinate harmonic effective Hamiltonian from the archived
37-point MACE-oMOL force fields; it does not require MLIP weights. All 41 transverse modes enter
the potential and kinetic tensor. The displayed density of states covers 0–500 cm⁻¹.
The primary result is the complete low-energy spectrum of the defined 41-mode vibrationally
adiabatic model. The coupled calculations use explicitly identified finite bases and have not
reached convergence: the virtual pair/triple comparison shifts excitations by up to 4.69 cm⁻¹
and changes the state count below 500 cm⁻¹ from 61 to 65. Their differences are numerical
sensitivity checks, not error estimates against an exact coupled reference.

To regenerate the electronic inputs with the original MACE-oMOL model, install Psience's MACE
backend dependencies and provide the separate `MACE-omol-0-extra-large-1024.model` checkpoint:

```sh
python rebuild_force_fields.py --checkpoint /path/to/MACE-omol-0-extra-large-1024.model --cores 1 --output regenerated
```

The checkpoint SHA-256 is `9b64b4fd5153ca578c694abc57806d8111050de6ff652e695c9b525bc4d36469`.
The default producer recomputes full constrained derivatives at the archived geometries;
`--relax` also repeats the relaxed torsion scan. Model weights are downloaded separately.
The seven-point native VPT2 response retains its original source and package commit provenance.
