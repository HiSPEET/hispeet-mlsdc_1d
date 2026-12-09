#!/usr/bin/env python3
"""Collect the CNS front convergence and adaptive comparison results."""

import csv
import math
from pathlib import Path
import re
from statistics import mean, stdev

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"


def parameters(path):
    return dict(line.strip().split(" = ", 1) for line in path.read_text().splitlines() if " = " in line)


def scalar(log, pattern):
    values = re.findall(pattern, log, re.M)
    if len(values) != 1:
        raise ValueError(f"Missing or ambiguous solver value: {pattern}")
    value = float(values[0].replace("D", "E").replace("d", "e"))
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"Invalid solver value: {values[0]}")
    return value


def leaf_mean(directory, elements, steps):
    counts = []
    snapshots = list(directory.glob("case_lvl1_t*.dat"))
    if len(snapshots) != steps:
        raise ValueError(f"Expected {steps} solution snapshots in {directory}; found {len(snapshots)}")
    for snapshot in snapshots:
        time = snapshot.stem.split("_t")[-1]
        levels = [np.loadtxt(directory / f"case_lvl{level}_t{time}.dat", usecols=(0, 1, 2))
                  .reshape(ne, 11, 3) for level, ne in enumerate(elements, 1)]
        if not all(np.isfinite(data).all() for data in levels):
            raise ValueError(f"Non-finite solution: {snapshot}")
        fine = levels[2][:, 0, 1] > 0
        active_medium = levels[1][:, 0, 1] > 0
        medium = active_medium & ~fine.reshape(-1, 2).any(axis=1)
        coarse = ~(active_medium.reshape(-1, 2).any(axis=1) | fine.reshape(-1, 4).any(axis=1))
        coverage = np.repeat(coarse.astype(int), 4) + np.repeat(medium.astype(int), 2) + fine
        if not np.all(coverage == 1):
            raise ValueError(f"Invalid leaf coverage: {snapshot}")
        for data, mask in zip(levels, (coarse, medium, fine)):
            if np.any(data[mask, :, 2] <= 0):
                raise ValueError(f"Nonpositive leaf density: {snapshot}")
        counts.append(int(coarse.sum() + medium.sum() + fine.sum()))
    return mean(counts)


def write_table(name, rows, fields):
    with (RESULTS / name).open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def collect():
    rows = []
    for group in ("space", "time", "adaptive"):
        for prm in sorted((ROOT / group).glob("*.prm")):
            directory = RESULTS / group / prm.stem
            if not directory.exists():
                continue
            values = parameters(prm)
            elements = list(map(int, values["n_space"].split()))
            count = int((directory / "repetitions.txt").read_text())
            times, errors, leaves = [], [], []
            adaptive = values["glob_rf"] == "F"
            for repeat in range(1, count + 1):
                run = directory / f"repeat_{repeat}"
                if (run / "case.prm").read_bytes() != prm.read_bytes():
                    raise ValueError(f"Parameters changed; rerun {group}/{prm.stem}")
                log = (run / "run.log").read_text()
                times.append(scalar(log, r"^\s*t_run\s*=\s*(\S+)\s*$"))
                pattern = (r"^\s*Composite (?:component 1|density) L2 error"
                           r"\s*=\s*(\S+)\s*$" if adaptive else
                           r"Error on level\s+3: err_2 =\s*(\S+)")
                errors.append(scalar(log, pattern))
                if adaptive:
                    steps = round(float(values["t_end"]) / float(values["dt_slab"]))
                    leaves.append(leaf_mean(run, elements, steps))
            if min(errors) != max(errors) or (leaves and min(leaves) != max(leaves)):
                raise ValueError(f"Results differ across repetitions: {directory}")
            rows.append(dict(group=group, case=prm.stem, elements=values["n_space"],
                             finest_elements=elements[-1], dt=float(values["dt_slab"]), repetitions=count,
                             error_l2=errors[0], leaf_mean=leaves[0] if adaptive else elements[-1],
                             cpu_mean=mean(times), cpu_sd=stdev(times) if count > 1 else "", times=times))
    if not rows:
        raise ValueError("Run ./run.sh first.")
    write_table("summary.csv", rows, ["group", "case", "elements", "dt", "repetitions", "error_l2",
                                      "leaf_mean", "cpu_mean", "cpu_sd"])
    return rows


def convergence(rows):
    groups = [g for g in ("space", "time") if any(r["group"] == g for r in rows)]
    if not groups:
        return
    fig, axes = plt.subplots(1, len(groups), figsize=(5 * len(groups), 4), squeeze=False)
    orders = []
    for axis, group in zip(axes.flat, groups):
        selected = sorted((r for r in rows if r["group"] == group),
                          key=lambda r: r["finest_elements"] if group == "space" else 1 / r["dt"])
        x = [10 / r["finest_elements"] if group == "space" else r["dt"] for r in selected]
        axis.loglog(x, [r["error_l2"] for r in selected], "o-")
        axis.set(xlabel=r"$\Delta x_3$" if group == "space" else r"$\Delta t$",
                 ylabel=r"Density $L^2$ error", title="Spatial refinement, CFL ≈ 0.449" if group == "space"
                 else "Temporal refinement, mesh 64 / 128 / 256")
        axis.grid(which="both", alpha=0.25)
        for before, after in zip(selected, selected[1:]):
            orders.append(dict(group=group, before=before["case"], after=after["case"],
                               order=math.log2(before["error_l2"] / after["error_l2"])))
    fig.tight_layout()
    fig.savefig(RESULTS / "convergence.pdf")
    plt.close(fig)
    write_table("orders.csv", orders, ["group", "before", "after", "order"])


def adaptive_comparison(rows):
    pairs = []
    for case in ("A", "B", "C"):
        selected = {r["case"]: r for r in rows if r["group"] == "adaptive"}
        if f"{case}_global" not in selected or f"{case}_adaptive" not in selected:
            continue
        glob, adapt = selected[f"{case}_global"], selected[f"{case}_adaptive"]
        if glob["repetitions"] != adapt["repetitions"]:
            raise ValueError(f"Case {case}: global/adaptive repetition counts differ")
        savings = [100 * (1 - a / g) for g, a in zip(glob["times"], adapt["times"])]
        pairs.append(dict(case=case, global_error=glob["error_l2"], adaptive_error=adapt["error_l2"],
                          error_ratio=adapt["error_l2"] / glob["error_l2"], leaf_mean=adapt["leaf_mean"],
                          global_cpu=glob["cpu_mean"], global_sd=glob["cpu_sd"],
                          adaptive_cpu=adapt["cpu_mean"], adaptive_sd=adapt["cpu_sd"],
                          saving_mean=mean(savings), saving_sd=stdev(savings) if len(savings) > 1 else ""))
    if not pairs:
        return
    write_table("adaptive_comparison.csv", pairs, list(pairs[0]))
    fig, axis = plt.subplots(figsize=(7, 4))
    x = np.arange(len(pairs))
    for offset, mode in ((-0.18, "global"), (0.18, "adaptive")):
        axis.bar(x + offset, [r[f"{mode}_cpu"] for r in pairs], 0.36,
                 yerr=[r[f"{mode}_sd"] or 0 for r in pairs], capsize=3, label=mode.capitalize())
    axis.set(xticks=x, xticklabels=[r["case"] for r in pairs], xlabel="Case", ylabel="Mean CPU runtime [s]")
    axis.legend()
    fig.tight_layout()
    fig.savefig(RESULTS / "adaptive_runtime.pdf")
    plt.close(fig)


def exact_density():
    values = parameters(ROOT / "space/mesh_1_2_4.prm")
    gas, p0, t0, delta = [float(values[k]) for k in ("opt%r_gas", "opt%p_0", "opt%T_0", "opt%delta")]
    eta, pr, velocity, amplitude = [float(values[k]) for k in ("opt%eta", "opt%prandtl", "opt%v_0", "opt%dT")]
    alpha = eta * gas * t0 / (p0 * pr)
    x = np.linspace(float(values["opt%xb1"]), float(values["opt%xb2"]), 800)
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.5), sharey=True)
    for axis, time in zip(axes, (0, float(values["t_end"]))):
        front = (x - velocity * time) / math.sqrt(delta**2 + 4 * alpha * time)
        temperature = t0 + amplitude * np.array([math.erf(z) for z in front])
        axis.plot(x, p0 / (gas * temperature), "k-")
        axis.set(title=f"t = {time:g}", xlabel=r"$x$")
        axis.grid(alpha=0.25)
    axes[0].set_ylabel(r"Exact density $\rho$")
    fig.tight_layout()
    fig.savefig(RESULTS / "exact_density.pdf")
    plt.close(fig)


if __name__ == "__main__":
    results = collect()
    convergence(results)
    adaptive_comparison(results)
    exact_density()
    print(f"Tables and figures: {RESULTS}")
