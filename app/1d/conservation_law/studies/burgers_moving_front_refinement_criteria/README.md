# Burgers refinement criteria

Compares global refinement, exact error, the proposed estimator and Henderson's
estimator using `conservation_law_ml`. Averages five runs per case and selects
the fastest cases within 10% of the global reference error.

Load your HiSPEET environment, then run from this study's build directory:
```sh
./run.sh
python3 collect.py
```
Tables: `results/results.csv` and `results/best.csv`.
