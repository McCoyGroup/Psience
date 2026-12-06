# Water vibrations and the infrared spectrum

Connect water’s molecular geometry and normal-mode motions to its calculated infrared spectrum.

Open demo.ipynb to read the lesson; use launch.sh (macOS/Linux), or
launch.cmd / launch.ps1 (Windows) to prepare its environment and open JupyterLab.
Run all cells from the demo directory. First launch needs internet and Git.
The last cell saves ../readouts/water_ir.html and a matching .npz, outside this bundle.
The HTML embeds its supported display assets and can be shared separately.

For a fresh-kernel batch run in the prepared environment:
  python -c "import nbformat; from nbclient import NotebookClient; n=nbformat.read('demo.ipynb', as_version=4); NotebookClient(n, timeout=300).execute(); nbformat.write(n, 'demo.ipynb')"

Package Git requirements use full SHAs in environment.yml. provenance.json
also records the authoring-framework commit and bootstrap SHA256.
The standalone bootstrap and launchers are included in this bundle.
