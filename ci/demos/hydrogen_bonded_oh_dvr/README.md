# Water rocking coupled to a hydrogen-bonded OH stretch

Couple acceptor-water rocking to a hydrogen-bonded OH stretch using orientation-resolved stretch DVRs, a coupled 3D vibrationally adiabatic PO-DVR and real H-position densities.

Run `launch.sh` (macOS/Linux) or `launch.cmd` (Windows), then execute `demo.ipynb`. The launchers install the pinned package versions in an isolated environment.


The bundled `generate_rocking_surface.py` regenerates the MACE scan from `data/model.npz`; it additionally requires MACE-oMOL and a separately installed checkpoint. The numerical notebook uses only the archived scan.

To regenerate all 53,196 potential samples with the same checkpoint:

```sh
python generate_rocking_surface.py --model data/model.npz --output scan_chunks --checkpoint /path/to/MACE-omol-0-extra-large-1024.model
python merge_rocking_surface.py --chunks scan_chunks --checkpoint /path/to/MACE-omol-0-extra-large-1024.model --output regenerated_surface
```

The scan also accepts `--start` and `--stop` orientation indices for independent parallel chunks. The merger checks that every orientation appears exactly once. The regenerated surface can replace `data/orientation_OH_surface.npz`; its accompanying provenance records the actual checkpoint hash.
