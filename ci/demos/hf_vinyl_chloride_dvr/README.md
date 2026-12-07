# HF–vinyl chloride: a coupled radial–angular DVR

Scan rigid HF around vinyl chloride at ωB97M-V/def2-SVP, then resolve coupled radial and angular bound states in its lowest sampled binding well with periodic interpolation and a coordinate-dependent moment of inertia.

Run `sh launch.sh` on macOS/Linux or `launch.cmd` on Windows, then run the notebook cells. The notebook uses the saved electronic surface. HTML and numerical readouts are saved in the sibling `readouts` folder.

The original scan is reproducible with `scan_surface.py`. For that optional electronic calculation, install PySCF 2.15.1 in the demo environment and run the script with `--threads N`. Individual points are checkpointed in `data/scan_points`. `--chunk I --chunks N` divides independent scan points across jobs. Once all points exist, the script assembles `data/surface.npz`; `--assemble-only` repeats that step without electronic calculations. Remove cached `data/scan_points` before changing the geometry, method, or scan grid. The optimized input geometries, method settings, and validation points are retained in `data`.
