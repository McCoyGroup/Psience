# Diels–Alder transition-state dynamics with two MLIPs

Follow matched molecular trajectory ensembles launched from Diels–Alder transition structures, comparing bond formation, recrossing and energy conservation for MACE-OMol and AIMNet2-NSE.

Run `launch.sh` (macOS/Linux) or `launch.cmd` (Windows), then execute `demo.ipynb`. The launchers install the pinned package versions in an isolated environment.

The notebook analyzes the archived production trajectories. The bundled `regenerate_trajectories.py` runs the native Psience `AIMDSimulator` with live MACE-OMol or AIMNet2-NSE forces and the same matched velocity draws. Install Torch, mace-torch and aimnet to use it. For example, `python regenerate_trajectories.py mace-omol endo --steps 500` regenerates the full 100 fs ensemble; `--steps 5 --verify-archive` checks the first femtosecond against the archived calculation. Models are cached outside `data/`; `MODEL_CACHE_DIR` can select an existing cache.


The producer verifies both model files against the SHA-256 digests in `data/model_weights.json`.
