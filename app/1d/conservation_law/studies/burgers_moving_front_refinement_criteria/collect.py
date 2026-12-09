#!/usr/bin/env python3
"""Collect mean CPU times and select cases at comparable composite errors."""

import csv
import math
from pathlib import Path
import re
from statistics import mean


ROOT = Path(__file__).resolve().parent
CRITERIA = ("global_refinement", "exact_error", "proposed_error_estimator",
            "henderson_estimator")
FIELDS = ("dt", "criterion", "refine", "coarsen", "mean_cpu_seconds",
          "composite_l2_error")


def collect_case(prm, criterion, result):
    parameters = {}
    for line in prm.read_text().splitlines():
        key, separator, value = line.split("!", 1)[0].partition("=")
        if separator:
            parameters[key.strip()] = value.strip()

    repetitions = int((result / "repetitions.txt").read_text())
    if repetitions < 1:
        raise ValueError(f"Invalid repetition count in {result}")
    times = []
    for repeat in range(1, repetitions + 1):
        run = result / f"repeat_{repeat}"
        if (run / "case.prm").read_bytes() != prm.read_bytes():
            raise ValueError(f"Parameters changed since running {run}")
        log = (run / "run.log").read_text()
        timings = re.findall(r"^\s*t_run\s*=\s*(\S+)", log, re.MULTILINE)
        errors = re.findall(r"Composite (?:component 1|density) L2 error =\s*(\S+)", log)
        if len(timings) != 1 or len(errors) != 1:
            raise ValueError(f"Incomplete result in {run / 'run.log'}")
        cpu = float(timings[0].replace("D", "E"))
        error = float(errors[0].replace("D", "E"))
        if not math.isfinite(cpu) or cpu <= 0 or not math.isfinite(error) or error < 0:
            raise ValueError(f"Invalid result in {run / 'run.log'}")
        times.append(cpu)

    return {
        "dt": parameters["dt_slab"],
        "criterion": criterion,
        "refine": parameters["refine"],
        "coarsen": parameters["coarsen"],
        "mean_cpu_seconds": format(mean(times), ".9g"),
        "composite_l2_error": errors[0],
    }


def main():
    results = ROOT / "results"
    rows = []
    for criterion in CRITERIA:
        for prm in sorted((ROOT / criterion).glob("*.prm")):
            result = results / criterion / prm.stem
            if result.exists():
                rows.append(collect_case(prm, criterion, result))
    if not rows:
        raise ValueError("No results found. Run ./run.sh first.")

    references = {row["dt"]: row for row in rows
                  if row["criterion"] == "global_refinement"}
    best = {}
    for row in rows:
        if row["criterion"] == "global_refinement":
            continue
        if row["dt"] not in references:
            raise ValueError(f"Missing global reference for dt = {row['dt']}")
        reference = references[row["dt"]]
        cpu = float(row["mean_cpu_seconds"])
        error = float(row["composite_l2_error"])
        reference_error = float(reference["composite_l2_error"])
        # Fastest case with at most 10% more error than global refinement.
        if reference_error > 0 and error <= 1.1 * reference_error:
            key = row["dt"], row["criterion"]
            if key not in best or cpu < float(best[key]["mean_cpu_seconds"]):
                best[key] = dict(row, runtime_relative=cpu / float(reference["mean_cpu_seconds"]),
                                 error_relative=error / reference_error)

    for name, fields, records in (
        ("results.csv", FIELDS, rows),
        ("best.csv", (*FIELDS, "runtime_relative", "error_relative"), best.values()),
    ):
        with (results / name).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            writer.writerows(records)
        print(results / name)


if __name__ == "__main__":
    main()
