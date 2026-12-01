"""Use the frozen 32-setting LiH estimator on product-Pauli measurement counts."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def primary():
    lock = json.loads((HERE / "freeze.json").read_bytes())
    filename = HERE / "frozen" / (lock["primary"] + ".npz")
    expected = lock["panels"][lock["primary"]]["sha256"]
    if hashlib.sha256(filename.read_bytes()).hexdigest() != expected:
        raise ValueError("The primary score-table checksum differs.")
    with np.load(filename, allow_pickle=False) as saved:
        return saved["bases"], saved["scores"], float(saved["constant"])


def energy_from_counts(rows, tables, constant):
    count = np.zeros(len(tables), dtype=np.int64)
    means = np.zeros(len(tables))
    deviations = np.zeros(len(tables))
    for row in rows:
        i, y, n = (int(row[key]) for key in ("setting", "outcome", "count"))
        if not (0 <= i < len(tables) and 0 <= y < tables.shape[1] and n >= 0):
            raise ValueError(f"Invalid histogram row: {row}")
        if n == 0:
            continue
        previous = int(count[i])
        total = previous + n
        delta = tables[i, y] - means[i]
        means[i] += n / total * delta
        deviations[i] += n * (previous / total) * delta**2
        count[i] = total
    missing = np.flatnonzero(count == 0)
    if len(missing):
        raise ValueError(f"No measurements for setting(s) {missing.tolist()}")
    # Sample variance of a setting mean is M2 / (n*(n-1)).
    standard_error = None
    if np.all(count > 1):
        standard_error = float(np.sqrt(np.sum(deviations / count / (count - 1))))
    return dict(
        energy_hartree=float(constant + means.sum()),
        standard_error_hartree=standard_error,
        total_shots=int(count.sum()),
        shots_by_setting=count.tolist(),
        means_by_setting_hartree=means.tolist(),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--score", nargs=2, type=int, metavar=("SETTING", "OUTCOME"))
    action.add_argument(
        "--counts", type=Path, help="CSV with columns setting,outcome,count"
    )
    action.add_argument(
        "--settings",
        action="store_true",
        help="Show ordered measurement axes and shot budgets",
    )
    args = parser.parse_args()
    bases, tables, constant = primary()
    if args.settings:
        print((HERE / "settings.json").read_text(encoding="utf-8"))
        return
    if args.score:
        k, y = args.score
        if not (0 <= k < len(bases) and 0 <= y < tables.shape[1]):
            parser.error(
                "Setting must be between 0 and 31 and outcome between 0 and 4095."
            )
        output = dict(
            setting=k,
            basis=str(bases[k]),
            outcome=y,
            score_hartree=float(tables[k, y]),
            energy_constant_hartree=constant,
        )
    else:
        with args.counts.open(encoding="utf-8-sig", newline="") as f:
            output = energy_from_counts(csv.DictReader(f), tables, constant)
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
