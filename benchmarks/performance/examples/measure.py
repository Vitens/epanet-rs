"""Time the example suite with one thread and verify full-precision hydraulic results."""
import argparse
import csv
import os
from pathlib import Path
import random
from statistics import median
import subprocess
import tempfile

import numpy as np

from summarize import PHASES, VARIANTS


def invoke(binary, inp, work, batch=1, dump=None):
    cmd = [binary, inp, "--raw" if binary.name == "epanet" else "--all-steps"]
    if dump:
        cmd.extend(["--dump", dump])
    # Small examples get one in-process warm-up followed by fresh simulations.
    if batch > 1:
        cmd.extend(["--repeat", str(batch + 1)])
    output = subprocess.check_output(cmd, cwd=work, text=True, timeout=120)
    samples = [tuple(map(int, row.split())) for row in output.splitlines()]
    if len(samples) != (batch + 1 if batch > 1 else 1):
        raise ValueError(f"Unexpected number of records from {cmd}")
    dimensions = samples[0][3:]
    if any(row[3:] != dimensions for row in samples):
        raise ValueError(f"Inconsistent runs of {cmd}")
    values = [(*s[:3], sum(s[:3])) for s in samples[-batch:]]
    return dimensions, tuple(map(median, zip(*values)))


def compare(work, dimensions):
    n, m, reports, junctions, _ = dimensions
    data = {}
    for variant in VARIANTS:
        values = np.fromfile(work / variant, dtype="=f8")
        if values.size != reports * (2*n + m) or not np.isfinite(values).all():
            raise ValueError(f"Bad result array from {variant}")
        data[variant] = np.split(values, (n*reports, (n+m)*reports))
    for variant in VARIANTS[:-1]:
        fields = zip(("head", "flow", "demand"), data["current"], data[variant])
        for field, a, b in fields:
            # EPANET places junctions before fixed-head nodes. validate.yml also
            # skips fixed-head demands, which have different semantics in Rust.
            if field == "demand" and variant == "epanet":
                a, b = [v.reshape(reports, n)[:, :junctions] for v in (a, b)]
            delta = np.abs(a-b)
            misses = delta > 0.1 + 0.01 * np.maximum(np.abs(a), np.abs(b))
            yield variant, field, delta.size, delta.max(initial=0), int(misses.sum())


def measure(bins, root, out, work, rounds):
    files = sorted(p for p in root.rglob("*.inp") if p.is_file())
    if not files:
        raise ValueError("No INP files")
    rng = random.Random(273)
    with (out / "runs.csv").open("x", newline="") as raw, \
         (out / "accuracy.csv").open("x", newline="") as checks:
        times, accuracy = [csv.writer(f, lineterminator="\n") for f in (raw, checks)]
        times.writerow(["file", "round", "order", "variant", "batch", *[p+"_ns" for p in PHASES],
                        "nodes", "links", "reports", "junctions", "epanet_warning_mask"])
        accuracy.writerow(["file", "reference", "field", "count", "max_abs", "outside_tolerance"])
        meta = {}
        for inp in files:
            dims = {}
            for name in VARIANTS:
                dims[name], _ = invoke(bins / name, inp, work, dump=work / name)
            if len({v[:3] for v in dims.values()}) != 1:
                raise ValueError(f"Different sizes for {inp}: {dims}")
            meta[inp] = dims
            for row in compare(work, dims["epanet"]):
                accuracy.writerow([inp.relative_to(root).as_posix(), *row])
            checks.flush()
            print("Checked", inp.name, dims["epanet"], flush=True)
        for rnd in range(1, rounds + 1):
            rng.shuffle(files)
            for inp in files:
                dims = meta[inp]["epanet"]
                batch = 15 if dims[0] < 1000 else 1
                variants = list(VARIANTS)
                rng.shuffle(variants)
                for pos, name in enumerate(variants, 1):
                    actual, sample = invoke(bins / name, inp, work, batch)
                    if actual != meta[inp][name]:
                        raise ValueError(f"{inp} changed during timing ({name})")
                    times.writerow([inp.relative_to(root).as_posix(), rnd, pos, name, batch, *sample, *dims])
                raw.flush()
            print(f"Finished round {rnd}/{rounds}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", type=Path)
    parser.add_argument("networks", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--rounds", type=int, default=11)
    args = parser.parse_args()
    if args.rounds < 3:
        parser.error("Use at least three rounds to compute quartiles")
    args.output.mkdir(parents=True, exist_ok=True)
    os.environ["RAYON_NUM_THREADS"] = "1"
    with tempfile.TemporaryDirectory() as work:
        measure(args.binaries.resolve(), args.networks.resolve(), args.output, Path(work), args.rounds)
