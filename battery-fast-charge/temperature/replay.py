"""Recheck the validation measurements, optionally rebuilding them from the raw archive."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory


def measure(arrays):
    import numpy as np

    t, current, temperature, q = [
        np.asarray(arrays[k], dtype=float) for k in ("t", "I", "T", "Qc")
    ]
    assert len(t) == len(current) == len(temperature) == len(q)
    current = 1.1 * current
    onsets = np.flatnonzero(current > 1.0)
    if not len(onsets):
        return {"error": "missing charge onset"}
    first = int(onsets[0])
    s = 60 * (t - t[first])
    window = (np.arange(len(t)) >= first) & (s >= 0) & (s <= 600)
    if not np.any(window & (s <= 5)) or not np.any(window & (s >= 590)):
        return {"error": "incomplete window"}
    temp = temperature[window]
    if not np.isfinite(temp).all() or min(temp) < 10 or max(temp) > 80:
        return {"error": "thermocouple outside range or missing"}
    ts = s[window]
    assert np.min(np.diff(ts)) >= 0
    return dict(
        rise=float(max(temp) - temperature[first]),
        baseline=float(temperature[first]),
        peak=float(max(temp)),
        last_s=float(ts[-1]),
        samples=len(temp),
        longest_gap_s=float(max(np.diff(ts))),
        charge_Ah=float(q[window][-1] - q[first]),
        integrated_Ah=float(np.trapezoid(current[window], x=ts) / 3600),
    )


def verify_source(rows, folder):
    import numpy as np
    from archive import records

    count = 0
    for ix, k, policy, arrays in records(folder):
        expected = rows[count]
        assert (ix, k, policy) == (
            expected["index"],
            expected["cycle"],
            expected["policy"],
        )
        digest = sha256()
        for name in ("I", "t", "T", "Qc"):
            a = np.asarray(arrays[name], dtype="<f8").ravel()
            digest.update(name.encode())
            digest.update(len(a).to_bytes(8, "little"))
            digest.update(a.tobytes())
        assert digest.hexdigest() == expected["array_sha256"]
        observed = measure(arrays)
        if "error" in expected:
            assert observed.get("error") == expected["error"]
        else:
            assert "error" not in observed
            assert all(
                abs(expected[key] - value) < 1e-9 for key, value in observed.items()
            )
        count += 1
    assert count == len(rows) == 90
    print("Matched the raw arrays and all measured values for 45 cells at two cycles.")


def heat(policy):
    first = [F(v) for v in policy.split("-")[:3]]
    last = 1 / (F(5, 6) - sum(1 / u for u in first))
    return sum(first) + last


def compare(rows, k):
    groups = defaultdict(list)
    excluded = []
    for row in rows:
        if row["cycle"] != k:
            continue
        if "error" in row:
            excluded.append(row["index"])
        else:
            groups[row["policy"]].append(row["rise"])
    assert len(groups) == 9
    good = reverse = tied = 0
    paired = []
    for early, late in combinations(sorted(groups), 2):
        difference = mean(groups[early]) - mean(groups[late])
        ordering = difference * float(heat(early) - heat(late))
        good += ordering > 0
        reverse += ordering < 0
        tied += ordering == 0
        if heat(early) == heat(late):
            paired.append((early, late))
    assert paired == [("4.8-5.2-5.2-4.16", "5.2-5.2-4.8-4.16")]
    later, earlier = paired[0]
    values = groups[earlier] + groups[later]
    assert len(values) == 10
    gap = mean(groups[earlier]) - mean(groups[later])
    count = sum(
        abs((2 * sum(values[i] for i in selected) - sum(values)) / 5)
        >= abs(gap) - 1e-12
        for selected in combinations(range(10), 5)
    )
    assert (good, reverse, tied, count) == (
        (19, 16, 1, 84) if k == 1 else (24, 11, 1, 78)
    )
    assert excluded == ([4, 7, 22, 27] if k == 1 else [])
    print(
        f"Cycle {k}: {45 - len(excluded)} cells, {good} agreements, {reverse} reversals, {tied} tie."
    )
    print(
        f"Mean rise, 5.2C first minus later: {gap:.6f} C; {count}/252 labelings at least as extreme."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-archive", action="store_true")
    parser.add_argument(
        "--cache",
        type=Path,
        help="Optional dedicated directory for the 128 KiB source blocks",
    )
    args = parser.parse_args()
    rows = json.loads(Path(__file__).with_name("cell-summaries.json").read_text())
    if args.from_archive:
        with TemporaryDirectory() as tmp:
            verify_source(rows, args.cache or tmp)
    for cycle in (1, 10):
        compare(rows, cycle)
