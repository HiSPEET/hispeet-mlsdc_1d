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


def load_error(results, level, time, elements):
    path = results / f"case_lvl{level}_t{time}_err.dat"
    if not path.exists():
        raise FileNotFoundError(f"Missing {path}. Rerun ./run.sh for error output.")
    error = np.loadtxt(path, usecols=1, ndmin=1)
    if (error.shape != (elements,) or not np.isfinite(error).all()
            or np.any(error < 0)):
        raise ValueError(f"Invalid estimated errors in {path}")
    return error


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
            axis.plot(endpoints[:, 0], endpoints[:, 2], ".", ms=10-1.25*(level-1),
                      label=f"MLSDC level {level}", zorder=5-level)
        errors = [load_error(data_dir, level, time, len(data))
                  for level, data in zip((1, 2, 3), levels)]
        estimate = np.repeat(errors[0], 4)
        medium_on_fine = np.repeat(medium, 2)
        estimate[medium_on_fine] = np.repeat(errors[1], 2)[medium_on_fine]
        estimate[fine] = errors[2][fine]
        error_x = 0.5 * (levels[2][:, 0, 0] + levels[2][:, -1, 0])
        error_axis = axis.twinx()
        error_axis.set_zorder(axis.get_zorder() - 1)
        axis.patch.set_visible(False)
        error_curve, = error_axis.semilogy(
            error_x, np.ma.masked_less_equal(estimate, 0),
            color="gray", lw=1.5, alpha=0.6, label="Estimated error")
        error_axis.set(ylabel=r"$\varepsilon_{\mathrm{est}}$", ylim=(1e-15, 1e1))
        error_legend = axis.legend([error_curve], ["Estimated error"],
                                  loc="lower center", fontsize=7)
        axis.add_artist(error_legend)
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
