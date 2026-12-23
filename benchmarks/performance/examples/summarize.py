"""Combine complete, paired example runs with their workflow validation status."""
import argparse
from collections import defaultdict
import csv
from pathlib import Path
from statistics import median, quantiles

VARIANTS = ("epanet", "baseline", "prev", "current")
PHASES = ("read", "init", "solve", "total")


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def summarize(directory):
    status = {r["file"]: r["status"] for r in read(directory / "validation.csv")}
    meta = {}
    rounds = defaultdict(dict)
    for row in read(directory / "runs.csv"):
        key, name, rnd = row["file"], row["variant"], int(row["round"])
        info = {k: int(row[k]) for k in ("nodes", "links", "junctions", "reports", "batch", "epanet_warning_mask")}
        if meta.setdefault(key, info) != info or rnd in rounds[key, name]:
            raise ValueError(f"Duplicate or changed input {key} {name} {rnd}")
        rounds[key, name][rnd] = [int(row[p + "_ns"]) for p in PHASES]
    if not meta or set(meta) != set(status):
        raise ValueError("Validation and timing suites differ")
    count = max(max(samples) for samples in rounds.values())
    if count < 3 or len(rounds) != len(status)*len(VARIANTS):
        raise ValueError("Expected at least three complete, paired rounds")
    results = []
    for key in sorted(meta, key=lambda x: (meta[x]["nodes"], x)):
        result = dict(file=key, status=status[key], **meta[key], rounds=count)
        for name in VARIANTS:
            samples = rounds[key, name]
            if set(samples) != set(range(1, count+1)):
                raise ValueError(f"Missing rounds for {key} {name}")
            for phase, values in zip(PHASES, zip(*samples.values())):
                result[f"{name}_{phase}_us"] = median(values)/1000
                if phase == "solve":
                    q1, _, q3 = quantiles(values, method="inclusive")
                    result[f"{name}_solve_q1_us"] = q1/1000
                    result[f"{name}_solve_q3_us"] = q3/1000
        for name in VARIANTS[:-1]:
            for phase in ("solve", "total"):
                ratio = result[f"{name}_{phase}_us"]/result[f"current_{phase}_us"]
                result[f"{phase}_vs_{name}"] = round(ratio, 6)
        results.append(result)
    with (directory / "summary.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, results[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    summarize(parser.parse_args().directory)
