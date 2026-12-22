"""Write phase medians, quartiles and savings for a measure.py output directory."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median, quantiles

ROOT = Path(__file__).resolve().parent
COMMITS = dict(line.split() for line in (ROOT / "commits.txt").read_text().splitlines())
KEYS = [("C", "collect"), ("C", "no-output")]
KEYS += [(stage, mode) for stage in COMMITS for mode in ("seq", "par")]
PHASES = ["read", "init", "solve", "total"]


def load_samples(directory):
    samples = defaultdict(list)
    with (directory / "runs.csv").open() as f:
        for row in csv.DictReader(f):
            key = int(row["days"]), row["stage"], row["mode"]
            values = [int(row[k + "_ns"]) / 1e6 for k in PHASES[:3]]
            samples[key].append(values + [sum(values)])
    for days in (1, 5):
        count = len(samples[days, "C", "collect"])
        for stage, mode in KEYS:
            rows = samples[days, stage, mode]
            if count < 3 or len(rows) != count:
                raise ValueError(f"Expected at least three complete rounds for {days} days")
    medians = {key: [median(col) for col in zip(*values)] for key, values in samples.items()}
    return samples, medians


def saving(medians, days, stage, mode, phase):
    old = medians[days, f"{int(stage)-1:02}", mode][phase]
    return (1 - medians[days, stage, mode][phase] / old) * 100


def summarize(directory):
    samples, medians = load_samples(directory)
    with (directory / "summary.csv").open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["days", "stage", "commit", "mode", "runs"] +
                     [name + "_ms" for name in PHASES] +
                     ["solve_q1_ms", "solve_q3_ms", "solve_vs_c"] +
                     [name + "_saving_pct_vs_previous" for name in PHASES])
        for days in (1, 5):
            for stage, mode in KEYS:
                key = days, stage, mode
                rows = samples[key]
                q1, _, q3 = quantiles([v[2] for v in rows], method="inclusive")
                ratio = medians[days, "C", "collect"][2] / medians[key][2]
                gains = ([""] * 4 if stage in ("C", "00") else
                         [f"{saving(medians, *key, i):.3f}" for i in range(4)])
                out.writerow([days, stage, COMMITS.get(stage, "444725f")[:7], mode, len(rows)] +
                             [f"{v:.4f}" for v in medians[key] + [q1, q3, ratio]] + gains)
    return samples, medians


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    summarize(parser.parse_args().directory)
