"""Measure library APIs on the same machine and compare full-precision outputs.

Call with the directory containing epanet-bench and rs00 ... rs12, the
benchmark.inp path (one or five days), and a new results directory.
"""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import random
import re
import subprocess
import tempfile

import numpy as np


def invoke(executable, inp, flags, work, dump=None):
    cmd = [executable, inp, *flags]
    if dump:
        cmd.extend(["--dump", dump])
    row = subprocess.check_output(cmd, cwd=work, text=True)
    read, init, solve, nodes, links, reports = map(int, row.split())
    if (nodes, links, reports) != (25742, 26683, 97 if inp.stem == "one" else 481):
        raise ValueError(f"{cmd} returned {row!r}")
    return read, init, solve


def compare(actual, reference, reports, c_reference):
    # All links and junctions in these two inputs are in the same order
    # in both libraries. Reservoir demand has different semantics in C.
    x, y = [np.memmap(path, dtype="=f8", mode="r") for path in (actual, reference)]
    if x.size != y.size or x.size != reports * (2 * 25742 + 26683):
        raise ValueError("Unexpected dump length")
    pos = 0
    for field, width in [("head", 25742), ("flow", 26683), ("demand", 25742)]:
        end = pos + reports * width
        a, b = [v[pos:end].reshape(reports, width) for v in (x, y)]
        if not (np.isfinite(a).all() and np.isfinite(b).all()):
            raise ValueError("Non-finite results")
        if field == "demand" and c_reference:
            a, b = a[:, :25734], b[:, :25734]
        delta = np.abs(a - b)
        failures = delta > 0.01 + 0.001 * np.maximum(np.abs(a), np.abs(b))
        yield field, a.size, delta.max(), np.sqrt(np.mean(delta**2)), int(failures.sum())
        pos = end


def measure(bins, source, output, work, rounds):
    # Freeze all input bytes except the requested duration.
    original = source.read_bytes()
    tasks = [("C", "collect", bins / "epanet-bench", []),
             ("C", "no-output", bins / "epanet-bench", ["--no-collect"])]
    for i in range(13):
        for mode, flags in [("seq", []), ("par", ["--parallel"])]:
            tasks.append((f"{i:02}", mode, bins / f"rs{i:02}", flags))
    rng = random.Random(273)
    with (output / "runs.csv").open("x", newline="") as raw, \
         (output / "accuracy.csv").open("x", newline="") as accuracy:
        times = csv.writer(raw, lineterminator="\n")
        checks = csv.writer(accuracy, lineterminator="\n")
        times.writerow(["days", "round", "order", "stage", "mode", "read_ns", "init_ns", "solve_ns"])
        checks.writerow(["days", "stage", "mode", "reference", "field", "count", "max_abs", "rmse", "outside_tolerance"])
        for days, repeats in zip([1, 5], rounds):
            inp = work / ("one.inp" if days == 1 else "five.inp")
            data, changes = re.subn(rb"(?im)^(\s*Duration[ \t]+)[15]([ \t]+DAY\b)",
                                    lambda m: m[1]+str(days).encode()+m[2], original)
            if changes != 1:
                raise ValueError("Expected one duration in days")
            inp.write_bytes(data)
            print(days, "day SHA256", hashlib.sha256(data).hexdigest(), flush=True)
            # One untimed warm-up for each variant doubles as the accuracy check.
            for stage, mode, binary, flags in tasks:
                dump = work / (mode if stage in ("C", "00") else "candidate")
                invoke(binary, inp, flags, work, None if mode == "no-output" else dump)
                if stage == "C":
                    continue
                for ref, target in [("EPANET", "collect"), ("RS00", mode)]:
                    for stats in compare(dump, work / target, 96*days+1, ref == "EPANET"):
                        checks.writerow([days, stage, mode, ref, *stats])
                accuracy.flush()
            print(days, "day validation complete", flush=True)
            for run in range(1, repeats+1):
                order = tasks.copy()
                rng.shuffle(order)
                for pos, (stage, mode, binary, flags) in enumerate(order, 1):
                    sample = invoke(binary, inp, flags, work)
                    times.writerow([days, run, pos, stage, mode, *sample])
                    raw.flush()
                print(days, "day round", run, "of", repeats, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", type=Path)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--rounds", type=int, nargs=2, default=[9, 5])
    parser.add_argument("--threads", type=int, default=10)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    os.environ["RAYON_NUM_THREADS"] = str(args.threads)
    with tempfile.TemporaryDirectory() as work:
        measure(args.binaries.resolve(), args.input, args.output, Path(work), args.rounds)
