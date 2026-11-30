# Shu–Osher

Five self-contained inputs for `conservation_law_ml`. All run to `t = 1.8`.
Unspecified options use the solver defaults.

| Input | Spatial elements | Spatial degree | Temporal degree | Time step |
|---|---|---|---|---|
| `sdc_level1.prm` | 100 | 8 | 3 | 0.001 |
| `sdc_level2.prm` | 200 | 8 | 5 | 0.001 |
| `sdc_level3.prm` | 400 | 8 | 7 | 0.001 |
| `adaptive_mlsdc.prm` | 100 / 200 / 400 | 8 / 8 / 8 | 3 / 5 / 7 | 0.001 |
| `reference.prm` | 400 | 11 | 8 | 0.0005 |

All five cases use SI(2) predictors and SDC correctors. Predictor stages
are explicit in `n_stage_p`; omitted corrector stage counts default to two.

The adaptive case uses FMG startup, one V-cycle, two coarse sweeps, and
refine/coarsen thresholds of `5e-5` / `5e-7`. The single-level cases use four
SDC sweeps. The reference is a numerical solution.

Build the `conservation_law_ml` target using the normal HiSPEET build setup,
then run from this directory:

```sh
./run.sh
python3 plot.py
```

The default executable is in `<hispeet>/build/app/1d/conservation_law/`.
For another build location, set `SOLVER_EXECUTABLE` to the executable path.
Required shared libraries must be available in your runtime environment.
Plotting requires Python 3, NumPy, and Matplotlib.

Run selected cases with, for example, `./run.sh adaptive_mlsdc reference`.
Each invocation runs the selected cases once with one OpenMP thread and writes
parameters, a log, and solution snapshots to `results/<case>/`.
The solver writes snapshots every time step; estimator output is disabled.
Re-running a case overwrites its matching output files.

`plot.py` saves `results/shu_osher_t1.800.pdf`, comparing the three uniform
SDC solutions and the active adaptive elements against the reference.
