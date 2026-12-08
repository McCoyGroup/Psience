# A molecular Franck–Condon spectrum with Duschinsky mixing

Connect a real molecular S0/S1 geometry change to a forty-eight-mode Franck–Condon envelope, with native Duschinsky mixing, molecular modes and intensity accounting.

Run `launch.sh` (macOS/Linux) or `launch.cmd` (Windows), then execute `demo.ipynb`. The launchers install the pinned package versions in an isolated environment.


The notebook uses the bundled force fields. To regenerate the electronic-structure inputs, install PySCF 2.15.1 and run `python generate_force_fields.py ground`, `python generate_force_fields.py optimize`, `python generate_force_fields.py hessian all`, and `python generate_force_fields.py assemble`. Hessian index lists such as `hessian 0,1` can be split among independent processes or jobs after the optimized center is saved. The producer retains completed rows, verifies their coordinate hash, and writes results to `generated/` without replacing the bundled data. `SLURM_CPUS_PER_TASK` selects the number of threads; the default is one.
