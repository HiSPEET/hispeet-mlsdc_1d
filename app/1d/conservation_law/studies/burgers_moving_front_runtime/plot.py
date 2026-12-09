#!/usr/bin/env python3
"""Collect solver errors and CPU timings, then plot the Burgers runtime study."""

import csv
import math
from pathlib import Path
import re
from statistics import mean, stdev

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
METHODS = {
    "imex_rk_ars443": "IMEX-RK ARS(4,4,3)",
    "sdc_single_level": "SDC, 1 level",
    "mlsdc_2level_global": "MLSDC, 2 levels, global, cascade",
    "mlsdc_2level_adaptive": "MLSDC, 2 levels, adaptive, cascade",
    "mlsdc_3level_adaptive": "MLSDC, 3 levels, adaptive, FMG2",
}


def number(value):
    return float(value.replace("D", "E").replace("d", "e"))


def scalar(log, pattern):
    values = re.findall(pattern, log, re.M)
    if len(values) != 1 or not math.isfinite(number(values[0])):
        raise ValueError(f"Missing or invalid solver value: {pattern}")
    return number(values[0])


def main():
    rows = []
    for method in METHODS:
        for prm in sorted((ROOT / method).glob("*.prm")):
            directory = ROOT / "results" / method / prm.stem
            if not directory.exists():
                continue
            count = int((directory / "repetitions.txt").read_text())
            times, errors = [], []
            for repeat in range(1, count + 1):
                run = directory / f"repeat_{repeat}"
                if (run / "case.prm").read_bytes() != prm.read_bytes():
                    raise ValueError(f"Parameters changed; rerun {method}/{prm.stem}")
                log = (run / "run.log").read_text()
                times.append(scalar(log, r"^\s*t_run\s*=\s*(\S+)\s*$"))
                if "adaptive" in method:
                    error = scalar(log,
                                   r"^\s*Composite (?:component 1|density) L2 error"
                                   r"\s*=\s*(\S+)\s*$")
                elif method == "imex_rk_ars443":
                    error = scalar(log, r"^\s*err_2\s*=\s*(\S+)\s*$")
                else:
                    levels = re.findall(r"Error on level\s+(\d+): err_2 =\s*(\S+)", log)
                    error = number(max(levels, key=lambda pair: int(pair[0]))[1])
                errors.append(error)
            if min(times) <= 0 or not all(math.isfinite(e) and e > 0 for e in errors):
                raise ValueError(f"Invalid results: {directory}")
            if min(errors) != max(errors):
                raise ValueError(f"Errors differ across repetitions: {directory}")
            dt = number(re.search(r"^\s*dt(?:_slab)?\s*=\s*(\S+)", prm.read_text(), re.M)[1])
            rows.append(dict(method=method, case=prm.stem, dt=dt, repetitions=count,
                             cpu_mean=mean(times), cpu_sd=stdev(times) if count > 1 else "",
                             error_l2=errors[0]))
    if not rows:
        raise ValueError("Run ./run.sh first.")
    with (ROOT / "results/summary.csv").open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    fig, axis = plt.subplots(figsize=(9, 6))
    for (method, label), marker in zip(METHODS.items(), ("o", "s", "^", ">", "<")):
        selected = sorted((r for r in rows if r["method"] == method), key=lambda r: r["cpu_mean"])
        if selected:
            axis.errorbar([r["cpu_mean"] for r in selected], [r["error_l2"] for r in selected],
                          xerr=[r["cpu_sd"] or 0 for r in selected], marker=marker,
                          capsize=3, label=label)
    axis.set(xscale="log", yscale="log", xlabel="Mean CPU runtime [s]", ylabel=r"$L^2$ error")
    axis.grid(which="both", alpha=0.25)
    axis.legend(fontsize=9)
    axis.set_title("Burgers moving front; bars show ±1 sample standard deviation")
    fig.tight_layout()
    output = ROOT / "results/runtime.pdf"
    fig.savefig(output)
    plt.close(fig)
    print(output)


if __name__ == "__main__":
    main()
