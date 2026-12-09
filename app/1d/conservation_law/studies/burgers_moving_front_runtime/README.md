# Burgers runtime

Compares error and runtime for IMEX-RK, SDC and global/adaptive MLSDC.
Runs `conservation_law_1l` (RK) and `conservation_law_ml` (SDC/MLSDC).
Every run repeated 5 times by default.

Load your HiSPEET environment, then run from this study's build directory:
```sh
./run.sh
python3 plot.py
```
