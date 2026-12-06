# Endo and exo Diels–Alder pathways with two MLIPs

Compare cyclopentadiene–maleic anhydride pathways with AIMNet2-NSE and MACE-OMol, inspect bond-forming transition states, and follow mass-weighted IRCs to verify endo/exo product connections alongside climbing-image NEB.

Run `sh launch.sh` (macOS/Linux) or `launch.cmd` (Windows), then run all cells of `demo.ipynb`.

The HTML readout and numerical exports are written to the sibling `readouts` directory. Generated calculations and archives are written to the sibling `results` directory.

Bundled input data: 943,874 bytes. Package versions are pinned by full Git commit SHA.

Expected runtime: about 89 seconds on one CPU core (Linux x86-64), including imports and readout generation. Environment setup and model downloads are excluded. Repeating the full path and IRC optimizations takes longer than the default comparison and readout.
