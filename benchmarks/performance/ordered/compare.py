"""Benchmark ordered solves. The two durations differ only in the Duration record."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import random
import re
from statistics import median, quantiles
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from measure import compare, invoke


def variants(bins, days, serial):
    yield "EPANET", bins / "epanet-bench", []
    yield "baseline", bins / "orig-bin", []
    if serial:
        yield "grouped", bins / "stage1-bin", []
        yield "continuity", bins / "stage2-bin", []
        yield "final", bins / "ordered-bin", []
        yield "final-4", bins / "ordered-bin", ["--ordered-threads", "4"]
        return
    yield "patterns", bins / "stage1-bin", []
    yield "paths", bins / "stage2-bin", []
    for n in ([1, 2, 3, 4, 5, 6, 8, 10] if days == 1 else [1, 5]):
        yield f"ordered-{n}", bins / "ordered-bin", ["--ordered-threads", str(n)]
    yield "independent", bins / "ordered-bin", ["--parallel"]


def measure(bins, source, out, work, rounds, serial=False):
    original = source.read_bytes()
    rng = random.Random(273)
    with (out / "runs.csv").open("x", newline="") as raw, \
         (out / "accuracy.csv").open("x", newline="") as checks, \
         (out / "summary.csv").open("x", newline="") as results:
        times, accuracy, summary = [csv.writer(f, lineterminator="\n") for f in (raw, checks, results)]
        times.writerow(["days", "round", "order", "variant", "read_ns", "init_ns", "solve_ns"])
        accuracy.writerow(["days", "variant", "reference", "field", "count", "max_abs", "rmse",
                           "outside_tolerance"])
        summary.writerow(["days", "variant", "runs", "read_ms", "init_ms", "solve_ms", "total_ms",
                          "solve_q1_ms", "solve_q3_ms", "baseline_over_solve", "epanet_over_solve"])
        for days, repeats in zip((1, 5), rounds):
            inp = work / ("one.inp" if days == 1 else "five.inp")
            data, changes = re.subn(rb"(?im)^(\s*Duration[ \t]+)[15]([ \t]+DAY\b)",
                                    lambda m: m[1] + str(days).encode() + m[2], original)
            if changes != 1:
                raise ValueError("Expected one duration in days")
            inp.write_bytes(data)
            print(f"{days}d SHA256 {hashlib.sha256(data).hexdigest()}", flush=True)
            tasks = list(variants(bins, days, serial))
            # The warm-up exports full-precision values. Timed runs only retain them in RAM.
            refs = []
            for name, path, flags in tasks:
                dump = work / (name if name in ("EPANET", "baseline", "final") else "candidate")
                invoke(path, inp, flags, work, dump)
                for ref in refs:
                    for row in compare(dump, work / ref, 96 * days + 1, ref == "EPANET"):
                        accuracy.writerow([days, name, ref, *row])
                        # Continuity and gradient formulations can change rounding.
                        # Scheduling the same path blocks must still agree exactly.
                        exact = ref == "final" or (ref == "baseline" and (not serial or name == "grouped"))
                        if name != "independent" and (row[-1] or (exact and row[2])):
                            raise ValueError(f"{name} vs {ref} diverged at {days}d: {row}")
                if name in ("EPANET", "baseline", "final"):
                    refs.append(name)
            checks.flush()
            samples = {name: [] for name, _, _ in tasks}
            for run in range(1, repeats + 1):
                order = tasks.copy()
                rng.shuffle(order)
                for pos, (name, path, flags) in enumerate(order, 1):
                    sample = invoke(path, inp, flags, work)
                    times.writerow([days, run, pos, name, *sample])
                    samples[name].append((*sample, sum(sample)))
                raw.flush()
                print(f"{days}d round {run}/{repeats}", flush=True)
            med = {name: [median(xs) / 1e6 for xs in zip(*runs)] for name, runs in samples.items()}
            for name, runs in samples.items():
                solve = med[name][2]
                q1, _, q3 = quantiles([r[2] / 1e6 for r in runs], method="inclusive")
                values = [*med[name], q1, q3, med["baseline"][2] / solve, med["EPANET"][2] / solve]
                summary.writerow([days, name, repeats, *[f"{v:.6f}" for v in values]])
                print(f"{days}d {name:<12} {solve:.2f} ms", flush=True)
            results.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", type=Path)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--rounds", type=int, nargs=2, default=[9, 5])
    parser.add_argument("--serial", action="store_true", help="compare the single-thread optimization series")
    args = parser.parse_args()
    if min(args.rounds) < 2:
        parser.error("Use at least two rounds per duration")
    args.output.mkdir(parents=True, exist_ok=True)
    os.environ["RAYON_NUM_THREADS"] = "1" if args.serial else "10"
    with tempfile.TemporaryDirectory() as work:
        measure(args.binaries.resolve(), args.input, args.output, Path(work), args.rounds, args.serial)
