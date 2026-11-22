# CNS thermal front

Reproduces manuscript Section 5.4: the exact-density profiles, the two
convergence sequences in Figure 11 / Tables 11–12, and the adaptive/global
comparisons A–C in Tables 13–14. The twelve inputs are complete parameter
files; exploratory convergence cases are omitted.

The domain is `[-5, 5]` and the end time is `0.16`. The physical parameters
are `v_0 = 0.1`, `p_0 = 1000`, `T_0 = 15`, `dT = 5`, `delta = 0.8`,
`R = 287.28`, `gamma = 1.4`, `eta = 0.4`, and `Pr = 0.75`.
Initial values, boundary values, and manufactured sources use the solver's
exact thermal front, with thermal diffusivity `alpha = 2.29824`.

All cases use three MLSDC levels, spatial degree 10, Radau-right temporal
node counts 2 / 4 / 6 (`p_time = 1 3 5`), FMG startup, ten V-cycles per
step, two coarse sweeps, one pre-sweep, and a final post-sweep.
Coarse resetting is disabled in both the V-cycles and FMG. Projection and
adaptive MLSDC controls remain explicit.

| Group | Spatial elements | Time steps | Time step |
|---|---|---|---|
| `space/mesh_1_2_4.prm` | 1 / 2 / 4 | 256 | 0.000625 |
| `space/mesh_2_4_8.prm` | 2 / 4 / 8 | 512 | 0.0003125 |
| `space/mesh_4_8_16.prm` | 4 / 8 / 16 | 1024 | 0.00015625 |
| `time/steps_4.prm` | 64 / 128 / 256 | 4 | 0.04 |
| `time/steps_8.prm` | 64 / 128 / 256 | 8 | 0.02 |
| `time/steps_16.prm` | 64 / 128 / 256 | 16 | 0.01 |

The spatial sequence keeps the initial finest-level CFL at approximately
`0.449` by halving space and time together. The temporal sequence varies
only the timestep on a fixed mesh.

Each adaptive case has a matching globally refined reference:

| Case | Spatial elements | Time step | Refine | Coarsen |
|---|---|---|---|---|
| A | 16 / 32 / 64 | 0.032 | 3e-6 | 3e-10 |
| B | 16 / 32 / 64 | 0.02 | 1e-7 | 1e-8 |
| C | 32 / 64 / 128 | 0.004 | 1e-13 | 1e-20 |

The adaptive cases use the proposed estimator with `N = 4` and an
exponential fit. The remaining physical and iteration settings are shared
with the convergence cases.

Build `conservation_law_ml` using the normal HiSPEET build setup, then run
from this directory:

```sh
./run.sh
python3 plot.py
```

The runner executes cases serially, with one OpenMP/BLAS thread per run.
Convergence cases run once. Each adaptive/global input runs five times,
with repetitions paired by index for the timing comparison.
Logs and effective parameters are saved in
`results/<group>/<case>/repeat_<n>/`. Adaptive comparisons also retain
solution snapshots, so their timings include solution output as in the
manuscript. Convergence inputs disable unused profile output;
estimator-file output is disabled throughout.
Re-running a case overwrites matching files.

Run individual groups, or make a single-repetition adaptive check:

```sh
./run.sh space time
REPETITIONS=1 ./run.sh adaptive
```

The default executable is `<hispeet>/build/app/1d/conservation_law/conservation_law_ml`.
Override it with `SOLVER_EXECUTABLE`. Required shared libraries must be
available in the runtime environment. Plotting requires Python 3, NumPy,
and Matplotlib.

`plot.py` reads the completed logs and profiles and writes:

- `summary.csv`: density L2 errors, mean physical-leaf counts, CPU means,
  and sample standard deviations.
- `orders.csv` and `convergence.pdf`: the two convergence sequences and
  successive `log2(error_before / error_after)` rates.
- `adaptive_comparison.csv` and `adaptive_runtime.pdf`: global/adaptive
  errors, leaf counts, CPU statistics, and paired percentage savings.
- `exact_density.pdf`: the exact density at the initial and final times.

All outputs are under `results/`. Global errors come from the final-level
solver error; adaptive errors come from `Composite density L2 error`.
Leaf counts exclude covered parents, halos, and frozen elements, and include
the initial fully refined slab in the time-step average. Standard deviations
use `n-1`; they are left blank for one repetition. Figures and tables can be
generated for a completed subset of groups. No archived results are needed.
