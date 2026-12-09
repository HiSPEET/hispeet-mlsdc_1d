#!/usr/bin/env python3
"""Plot four stages of the adaptive Burgers moving-front solution."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load(results, level, time):
    path = results / f"case_lvl{level}_t{time}.dat"
    data = np.loadtxt(path, usecols=(0, 1, 2, 3))
    if not np.isfinite(data).all():
        raise ValueError(f"Non-finite values in {path}")
    # Each element has p_space + 1 = 13 spatial nodes.
    return data.reshape(-1, 13, 4)


def main():
    results = Path(__file__).resolve().parent / "results"
    data_dir = results / "adaptive_mlsdc"
    snapshots = sorted((path for path in data_dir.glob("case_lvl1_t*.dat")
                        if not path.stem.endswith("_err")),
                       key=lambda path: float(path.stem.split("_t")[-1]))
    if len(snapshots) < 4:
        raise ValueError("Run ./run.sh first; at least four snapshots are required.")
    # First two slabs, the middle slab, and the final slab.
    selected = [snapshots[i] for i in (0, 1, (len(snapshots) - 1) // 2, -1)]
    fig, axes = plt.subplots(2, 2, figsize=(10, 6), sharex=True, sharey=True)
    for axis, snapshot in zip(axes.flat, selected):
        time = snapshot.stem.split("_t")[-1]
        levels = [load(data_dir, level, time) for level in (1, 2, 3)]
        fine = levels[2][:, 0, 1] > 0
        active_medium = levels[1][:, 0, 1] > 0
        medium = active_medium & ~fine.reshape(-1, 2).any(axis=1)
        coarse = ~(active_medium.reshape(-1, 2).any(axis=1)
                   | fine.reshape(-1, 4).any(axis=1))
        exact = levels[2].reshape(-1, 4)
        axis.plot(exact[:, 0], exact[:, 3], "k-", lw=1, label="Exact solution")
        for level, data, mask in zip((1, 2, 3), levels, (coarse, medium, fine)):
            endpoints = data[mask][:, (0, -1), :].reshape(-1, 4)
            axis.plot(endpoints[:, 0], endpoints[:, 2], ".", ms=4,
                      label=f"MLSDC level {level}", zorder=5-level)
        axis.set(title=f"t ≈ {time}", xlim=(-1, 1), ylim=(-0.1, 2.1))
        axis.grid(alpha=0.25)
    for axis in axes[-1]:
        axis.set_xlabel(r"$x$")
    for axis in axes[:, 0]:
        axis.set_ylabel(r"$u$")
    axes[0, 0].legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    output = results / "burgers_moving_front_progression.pdf"
    fig.savefig(output)
    plt.close(fig)
    print(output)


if __name__ == "__main__":
    main()
