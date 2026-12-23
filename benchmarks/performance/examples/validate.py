"""Run the checks from .github/workflows/validate.yml on a local example checkout."""

import argparse
from collections import Counter
import csv
import os
from pathlib import Path
import re
import signal
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[3]
COUNTS = re.compile(r"(\d+) head mismatches, (\d+) flow mismatches, (\d+) demand mismatches")


def validate(network, rust, reference, ignored):
    # The validator and runepanet share a fixed validate.out filename.
    with tempfile.TemporaryDirectory() as work:
        env = dict(os.environ, TMPDIR=work, PATH=str(reference.parent) + os.pathsep + os.environ["PATH"])
        cmd = [rust, "validate", network, "--rtol", "0.01", "--atol", "0.1"]
        with subprocess.Popen(cmd, cwd=work, env=env, start_new_session=True,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              text=True, errors="replace") as process:
            try:
                log, _ = process.communicate(timeout=120)
            except subprocess.TimeoutExpired:
                os.killpg(process.pid, signal.SIGKILL)
                process.communicate()
                return "timeout", "", "", "", "Exceeded 120 s"
    if process.returncode == 0:
        return "pass", 0, 0, 0, ""
    status = "ignored" if network.name in ignored else "fail"
    log = re.sub(r"\x1b\[[\d;]*m", "", log)
    counts = COUNTS.search(log)
    if counts:
        # The CLI lists the largest absolute mismatch first in each category.
        examples = re.findall(r"\[WARN\] ((?:Head|Flow|Demand) mismatch at .+)", log)
        first = {}
        for line in examples:
            first.setdefault(line.split()[0], line)
        return status, *counts.groups(), " | ".join(first.values())
    panic = re.search(r"panicked at (.+):\n(.+)", log)
    error = re.search(r"\[ERROR\] (.+)", log)
    if panic:
        detail = f"Panic at {panic[1]}: {panic[2]}"
    elif error:
        detail = error[1]
    else:
        detail = log.strip().splitlines()[-1] if log.strip() else f"Exit {process.returncode}"
    return status, "", "", "", detail


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("networks", type=Path)
    parser.add_argument("runepanet", type=Path, help="Path to the workflow's runepanet executable")
    parser.add_argument("--rust", type=Path, default=ROOT / "target/release/epanet-rs")
    parser.add_argument("--output", type=Path, default=Path("validation.csv"))
    args = parser.parse_args()
    if args.runepanet.name != "runepanet" or not os.access(args.runepanet, os.X_OK):
        parser.error("Expected an executable named runepanet")
    files = sorted(path for path in args.networks.rglob("*.inp") if path.is_file())
    if not files:
        parser.error("No .inp files found")
    ignore_file = ROOT / ".github/validate-ignore.list"
    lines = ignore_file.read_text().splitlines() if ignore_file.exists() else []
    ignored = {line.partition("|")[0].strip() for line in lines if not line.lstrip().startswith("#")}
    totals = Counter()
    with args.output.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["file", "status", "head_mismatches", "flow_mismatches", "demand_mismatches", "diagnostic"])
        for path in files:
            row = validate(path.resolve(), args.rust.resolve(), args.runepanet.absolute(), ignored)
            writer.writerow([path.relative_to(args.networks).as_posix(), *row])
            totals[row[0]] += 1
    print(", ".join(f"{totals[key]} {key}" for key in ("pass", "fail", "timeout", "ignored")))
    return int(totals["fail"] > 0)


if __name__ == "__main__":
    raise SystemExit(main())
