# Burgers moving-front adaptive progression

One self-contained input for `conservation_law_ml`, using the exact moving-front
solution on `[-1, 1]` with viscosity `0.01`.

| Input | Spatial elements | Spatial degree | Temporal degree | Time step |
|---|---|---|---|---|
| `adaptive_mlsdc.prm` | 40 / 80 / 160 | 12 / 12 / 12 | 2 / 4 / 6 | 0.03223148 |

The method uses SI(1) predictors (`n_stage_p = 1 1 1`) and SI(2)
SDC correctors.

The adaptive case uses FMG startup, two V-cycles, two coarse sweeps, no
post-smoothing, and refine/coarsen thresholds of `5e-8` / `5e-10`.
The adaptive MLSDC controls are explicit in the parameter file.
With `t_end = 1` and `adjust_dt = F`, the solver takes 31 slabs and ends at
`t = 0.99917588`.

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

Each invocation runs the case once with one OpenMP thread and writes
parameters, a log, and solution snapshots to `results/adaptive_mlsdc/`.
The solver writes snapshots every time step; estimator output is disabled.
Re-running the case overwrites its matching output files.

`plot.py` saves `results/burgers_moving_front_progression.pdf`, showing the
first two slabs, the middle slab, and the final slab (rounded times `0.032`,
`0.064`, `0.516`, and `0.999`). Colored endpoints show the finest active
elements; the black curve uses the solver's exact-solution output.
