# Isotope effects on proton-transfer tunneling

Compare hydrogen and deuterium tunneling in a proton-transfer model using DVR energies and wavefunctions.

Open demo.ipynb to read the lesson; use launch.sh (macOS/Linux), or
launch.cmd / launch.ps1 (Windows) to prepare its environment and open JupyterLab.
Run all cells from the demo directory. First launch needs internet and Git.
The last cell saves ../readouts/proton_transfer.html and a matching .npz, outside this bundle.
The HTML embeds its supported display assets and can be shared separately.

For a fresh-kernel batch run in the prepared environment:
  python -c "import nbformat; from nbclient import NotebookClient; n=nbformat.read('demo.ipynb', as_version=4); NotebookClient(n, timeout=300).execute(); nbformat.write(n, 'demo.ipynb')"

Package Git requirements use full SHAs in environment.yml. provenance.json
also records the authoring-framework commit and bootstrap SHA256.
The standalone bootstrap and launchers are included in this bundle.
