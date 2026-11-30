# Burgers moving-front runtime study

Reproduces the five-method comparison in manuscript Section 5.1, Figure 6.
The domain is `[-1, 1]`, viscosity is `0.01`, and the target end time is `1`.
Each of the 32 inputs is a complete parameter file.

| Method directory | Spatial elements | Spatial degree | Temporal nodes | Iterations / startup |
|---|---|---|---|---|
| `imex_rk_ars443` | 160 | 12 | ARS(4,4,3) | Five-stage IMEX RK |
| `sdc_single_level` | 160 | 12 | 7 | Five SDC sweeps / predictor |
| `mlsdc_2level_global` | 80 / 160 | 12 / 12 | 5 / 7 | Three V-cycles / cascade |
| `mlsdc_2level_adaptive` | 80 / 160 | 12 / 12 | 5 / 7 | Three V-cycles / cascade |
| `mlsdc_3level_adaptive` | 40 / 80 / 160 | 12 / 12 / 12 | 3 / 5 / 7 | Two V-cycles / FMG2 |

The SDC/MLSDC methods use Radau-right nodes, SI(1) predictors, and SI(2)
correctors, with no final post-sweep. Predictor stages are set per level by
`n_stage_p`. MLSDC uses two coarse sweeps, interpolation, no projection
smoothing, and coarse resetting. Adaptive MLSDC controls remain explicit.
Convection quadrature has degree 18 for all methods. All diffusion solves
use Schwarz-preconditioned CG, at most 100 iterations, residual reduction
`1e-10`, and absolute tolerance `1e-12`.

The six SDC/MLSDC timesteps and adaptive refinement thresholds are:

| Time step | Two-level refine | Three-level refine |
|---|---|---|
| 0.00100723375 | 1e-16 | 1e-13 |
| 0.0020144675 | 1e-16 | 1e-13 |
| 0.004028935 | 1e-14 | 1e-14 |
| 0.00805787 | 1e-14 | 5e-14 |
| 0.01611574 | 1e-10 | 1e-10 |
| 0.03223148 | 1e-8 | 1e-8 |

Coarsening thresholds are `refine / 100`. The estimator uses `N = 4`
and an exponential fit. The eight RK timesteps run from `0.00002411447`
to `0.00308665296`, approximately doubling at each point.
`adjust_dt = F` preserves these timesteps; actual end times are near `1`.

Build `conservation_law_ml` and `conservation_law_1l` using the normal
HiSPEET build setup, then run from this directory:

```sh
./run.sh
python3 plot.py
```

The runner executes five serial repetitions per input, with one OpenMP/BLAS
thread per run. Logs and effective parameters are saved under
`results/<method>/<case>/repeat_<n>/`. The RK driver also writes its final
profile; SDC/MLSDC solution and estimator output are disabled for timing.
Re-running a case overwrites matching files.

To run one method, or make a single-run check:

```sh
./run.sh mlsdc_3level_adaptive
REPETITIONS=1 ./run.sh mlsdc_2level_adaptive
```

Default executables are in `<hispeet>/build/app/1d/conservation_law/`.
Override them with `SOLVER_EXECUTABLE` (MLSDC) and `SOLVER_1L_EXECUTABLE`
(RK). Required shared libraries must be available in the runtime environment.
Plotting requires Python 3 and Matplotlib.

`plot.py` writes `results/summary.csv` and `results/runtime.pdf` from the
saved logs. Runtime is the solver's `t_run` CPU time; horizontal bars show
sample standard deviations (`n-1`), left blank in the table for one run.
Adaptive errors use the solver's composite physical-leaf L2 norm; uniform
methods use their full-grid L2 errors. Plotting can also collect a completed
subset of methods. No archived measurements are required.
