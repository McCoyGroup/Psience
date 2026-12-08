# Molecular IR and Raman response

Compare formamide infrared and Raman spectra from a MACE-oMOL force field and MACE-MDP electrical response against PBE0/def2-SVP, with molecular mode animations and predicted charges.

Run `launch.sh` (macOS/Linux) or `launch.cmd` (Windows), then execute `demo.ipynb`. The launchers install the pinned package versions in an isolated environment.

The notebook uses archived MACE-oMOL force constants and MACE-MDP charges, dipole and polarizability derivatives. To regenerate them, install mace-torch 0.3.16 and run:

```sh
python generate_mace_response.py --reference data/reference.npz --potential-checkpoint /path/to/MACE-omol-0-extra-large-1024.model --response-checkpoint /path/to/MACE-MDP.model --output regenerated
```

Checkpoint SHA-256 hashes and the MDP source commit are recorded in `data/mace_mdp_provenance.json`. Model weights are not bundled.
