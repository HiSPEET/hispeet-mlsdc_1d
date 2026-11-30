# Spatial and temporal error estimation

Reproduces the convection-diffusion wave-packet tests in manuscript
Section 4.3 / Figure 4, from `ch4_error_est`. Ten complete parameter files
define the two single-level SDC studies.

| Group | Spatial elements | Spatial degree | Temporal degree | Time step | Correction sweeps |
|---|---|---|---|---|---|
| `spatial` | 32 | 4–12 | 5 | 0.001 | 12 |
| `temporal` | 32 | 15 | 5 | 0.01 | 1–16 |

Each run covers one time step from `t = 0`, with periodic boundaries on
`[0, 1]`, advection speed `1`, and diffusivity `0.02`. The seven wave numbers,
amplitudes, and phase shifts from manuscript Table 2 are explicit in each
input. Both studies use six Lobatto temporal nodes and SI(1).

Errors and estimates are measured in element 16. The exponential decay
fit uses four modes and the default weighted-square formulation
(`fit_amplitudes = .false.`). The spatial study uses the final correction
sweep for each degree; the temporal study records all sixteen sweeps of
one run. The temporal estimate is the maximum of the iteration error and
the modified truncation estimate. The log calls the iteration contribution
`extrapolation`.

For this component test, `mg_start = 3` leaves the interior collocation
values at zero and preserves the exact initial node before correction.
All unrelated component tests are explicitly disabled.

Build the `test_components_ml` target using the normal HiSPEET build setup,
then run from this directory:

```sh
./run.sh
python3 plot.py
```

The default executable is `<hispeet>/build/app/1d/conservation_law/test_components_ml`.
Override it with `SOLVER_EXECUTABLE`. Required shared libraries must be
available in the runtime environment. Plotting requires Python 3 and
Matplotlib.

The runner executes each case once, serially, with one OpenMP/BLAS thread.
Logs and effective parameters are saved in `results/<group>/<case>/`.
Re-running a case overwrites matching files. Run a subset with
`./run.sh spatial` or `./run.sh temporal`.

`plot.py` reads the completed logs and writes `results/errors.csv`, containing
all recorded sweeps, and `results/error_estimation.pdf`, containing the
spatial and temporal comparisons. It also works for a completed single
group. All errors and estimator components come directly from solver output;
no archived results are needed.
