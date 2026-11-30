#!/usr/bin/env python3
"""Collect the wave-packet estimator results and reproduce the two error plots."""

import csv
import math
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent


def fields(line):
    return dict(re.findall(r"(\w+)\s*=\s*(\S+)", line))


def collect():
    rows = []
    for group in ("spatial", "temporal"):
        for prm in sorted((ROOT / group).glob("*.prm")):
            directory = ROOT / "results" / group / prm.stem
            if not directory.exists():
                continue
            if (directory / "case.prm").read_bytes() != prm.read_bytes():
                raise ValueError(f"Parameters changed; rerun {group}/{prm.stem}")
            values = dict(line.strip().split(" = ", 1) for line in prm.read_text().splitlines() if " = " in line)
            log = (directory / "run.log").read_text()
            configs = re.findall(r"^ESTIMATOR_CONFIG .*$", log, re.M)
            results = re.findall(r"^ESTIMATOR_RESULT .*$", log, re.M)
            if len(configs) != 1 or len(results) != int(values["n_sweep"]):
                raise ValueError(f"Missing configuration or incomplete sweeps: {directory}")
            config = fields(configs[0])
            expected = dict(N_fit=values["N_fit"], element=values["estimator_element"],
                            nodes=values["opt_sdc_isd1%nodes"].strip("'"),
                            fit_amplitudes="T" if values["fit_amplitudes"].lower() == ".true." else "F")
            if any(config.get(k) != v for k, v in expected.items()) or float(config["dt"]) != float(values["dt_slab"]):
                raise ValueError(f"Estimator settings differ from input: {directory}")
            for sweep, line in enumerate(results, 1):
                result = fields(line)
                errors = {key: float(result[key].replace("D", "E").replace("d", "e"))
                          for key in ("exact", "spatial", "extrapolation", "truncation")}
                if int(result["sweep"]) != sweep or not all(math.isfinite(e) and e >= 0 for e in errors.values()):
                    raise ValueError(f"Invalid estimator result: {directory}, sweep {sweep}")
                rows.append(dict(group=group, case=prm.stem, p_space=int(values["p_space"]),
                                 p_time=int(values["p_time"]), dt=float(values["dt_slab"]), sweep=sweep,
                                 exact_error=errors["exact"], spatial_estimate=errors["spatial"],
                                 iteration_error=errors["extrapolation"], truncation_error=errors["truncation"],
                                 temporal_estimate=max(errors["extrapolation"], errors["truncation"])))
    if not rows:
        raise ValueError("Run ./run.sh first.")
    with (ROOT / "results/errors.csv").open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return rows


def main():
    rows = collect()
    groups = [g for g in ("spatial", "temporal") if any(r["group"] == g for r in rows)]
    fig, axes = plt.subplots(1, len(groups), figsize=(6 * len(groups), 4.5), squeeze=False)
    for axis, group in zip(axes.flat, groups):
        selected = [r for r in rows if r["group"] == group]
        if group == "spatial":
            # The last recorded sweep supplies each degree's converged result.
            selected = list({r["case"]: r for r in selected}.values())
            selected.sort(key=lambda r: r["p_space"])
            x = [r["p_space"] for r in selected]
            curves = (("exact_error", "Exact error", "^-"),
                      ("spatial_estimate", "Spatial estimate", "o-"))
            axis.set(xlabel="Spatial polynomial degree", title="Spatially dominated error")
        else:
            selected.sort(key=lambda r: r["sweep"])
            x = [r["sweep"] for r in selected]
            curves = (("exact_error", "Exact error", "^-"),
                      ("iteration_error", "Iteration error", "s--"),
                      ("truncation_error", "Modified truncation", "D-."),
                      ("temporal_estimate", "Temporal estimate (maximum)", "o-"))
            axis.set(xlabel="Correction sweep", title="Temporally dominated error")
        for key, label, style in curves:
            axis.semilogy(x, [r[key] for r in selected], style, label=label, markersize=4)
        axis.set_ylabel(r"Element $L^2$ error / estimate")
        axis.set_xticks(x if group == "spatial" else x[::2])
        axis.grid(which="both", alpha=0.25)
        axis.legend(fontsize=9)
    fig.tight_layout()
    output = ROOT / "results/error_estimation.pdf"
    fig.savefig(output)
    plt.close(fig)
    print(output)


if __name__ == "__main__":
    main()
