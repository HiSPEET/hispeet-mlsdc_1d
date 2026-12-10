#!/usr/bin/env python3
"""Compare density profiles from the five Shu--Osher cases."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load(results, name, level):
    path = results / name / f"case_lvl{level}_t1.800.dat"
    data = np.loadtxt(path, usecols=(0, 1, 2))
    if not np.isfinite(data).all():
        raise ValueError(f"Non-finite values in {path}")
    return data


def main():
    results = Path(__file__).resolve().parent / "results"
    reference = load(results, "reference", 1)
    # Each adaptive element has p_space + 1 = 9 spatial nodes.
    levels = [load(results, "adaptive_mlsdc", level).reshape(-1, 9, 3)
              for level in (1, 2, 3)]
    fine = levels[2][:, 0, 1] > 0
    medium = (levels[1][:, 0, 1] > 0) & ~fine.reshape(-1, 2).any(axis=1)
    coarse = levels[0][:, 0, 1] < 1

    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
    for axis in axes:
        axis.plot(reference[:, 0], reference[:, 2], "k-", lw=1, label="Reference")
        axis.set(ylabel=r"$\rho$", xlim=(-5, 5))
        axis.grid(alpha=0.25)
    for level in (1, 2, 3):
        data = load(results, f"sdc_level{level}", 1)
        axes[0].plot(data[:, 0], data[:, 2], lw=0.8, label=f"SDC level {level}")
    for level, data, mask in zip((1, 2, 3), levels, (coarse, medium, fine)):
        endpoints = data[mask][:, (0, -1), :].reshape(-1, 3)
        axes[1].plot(endpoints[:, 0], endpoints[:, 2], ".", ms=10-1.25*(level-1),
                     label=f"MLSDC level {level}", zorder=5-level)
    axes[0].set_title("Shu–Osher, t = 1.8")
    axes[1].set_xlabel(r"$x$")
    for axis in axes:
        axis.legend(loc="upper right", fontsize=9)
    fig.tight_layout()
    output = results / "shu_osher_t1.800.pdf"
    fig.savefig(output)
    plt.close(fig)
    print(output)


if __name__ == "__main__":
    main()
