"""Independent finite-menu check of the Attia nominal current profiles and measured endpoints."""

import argparse
import csv
from hashlib import sha256
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import re


def menu():
    rates = [Q(n, 10) for n in (36, 40, 44, 48, 52, 56, 60, 70, 80)]
    result = []
    for a, b, c in product(rates, rates[:-1], rates[:-3]):
        remaining = Q(5, 6) - sum(1 / v for v in (a, b, c))
        if remaining > 0 and Q(1, 10) <= 1 / remaining <= Q(481, 100):
            if (a, b, c) != (Q(24, 5),) * 3:  # official policies.py exclusion
                result.append((a, b, c, 1 / remaining))
    assert len(result) == 224
    return result


def quantile(rate):
    """Linear pieces of integrated current quantile, highest currents first."""
    weights = Counter()
    for v in rate:
        weights[v] += Q(6, 5) / v
    end = Q(0)
    integral = Q(0)
    segments = []
    for v, mass in sorted(weights.items(), reverse=True):
        end += mass
        integral += v * mass
        segments.append((end, integral, v))
    assert end == 1 and integral == Q(24, 5)
    return segments


def at(segments, x):
    for end, integral, slope in segments:
        if end >= x:
            return integral - slope * (end - x)
    raise AssertionError


def weakly_less_spread(left, right):
    breaks = {seg[0] for seg in left + right}
    return all(at(left, x) <= at(right, x) for x in breaks)


def compare_validation(file, classes):
    with file.open(encoding="utf-8") as f:
        raw = list(csv.reader(f))[1:]
    measures = {}
    for row in raw:
        triple = tuple(map(Q, row[:3]))
        scores = tuple(map(int, row[3:]))
        assert len(scores) == 5
        rate = triple + (1 / (Q(5, 6) - sum(1 / v for v in triple)),)
        assert rate in classes
        measures[rate] = scores
    assert len(measures) == 9
    heat_correct = heat_wrong = heat_tie = 0
    cell_concordance = Q(0)
    for (a, x), (b, y) in combinations(measures.items(), 2):
        sa = sum(a)
        sb = sum(b)
        rel = (sb > sa) - (sb < sa)
        score = rel * (sum(x) - sum(y))
        heat_correct += score > 0
        heat_wrong += score < 0
        heat_tie += score == 0
        cell_concordance += sum(
            Q(1 + rel * ((xx > yy) - (xx < yy)), 2) for xx, yy in product(x, y)
        )
    assert (heat_correct, heat_wrong, heat_tie, cell_concordance) == (34, 1, 1, 722)
    return measures


def external_check(file):
    groups = defaultdict(lambda: defaultdict(list))
    barcodes = set()
    with file.open(encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            assert row["Cell barcode"] not in barcodes
            barcodes.add(row["Cell barcode"])
            p = re.fullmatch(
                r"([0-9.]+)C\(([0-9.]+)%\)-([0-9.]+)C", row["Charging policy"]
            )
            a, s, b = map(Q, p.groups())
            groups[row["Batch date"]][(a, s / 100, b)].append(int(row["Cycle life"]))
    assert len(barcodes) == 124
    expected = {
        "5/12/17": (22, Q(14), Q(11)),
        "6/30/17": (780, Q(1059, 2), Q(487)),
        "4/12/18": (21, Q(33, 2), Q(9)),
    }

    def sign(x):
        return (x > 0) - (x < 0)

    for batch, arms in groups.items():
        metrics = []
        for (a, s, b), ys in arms.items():
            time = 60 * (s / a + (Q(4, 5) - s) / b)
            heat = s * a + (Q(4, 5) - s) * b
            metrics.append((time, heat, Q(sum(ys), len(ys))))
        near = [
            (a, b) for a, b in combinations(metrics, 2) if abs(a[0] - b[0]) <= Q(3, 20)
        ]
        hc = sum(Q(1 + sign(a[2] - b[2]) * sign(b[1] - a[1]), 2) for a, b in near)
        tc = sum(Q(1 + sign(a[2] - b[2]) * sign(a[0] - b[0]), 2) for a, b in near)
        assert (len(near), hc, tc) == expected[batch]
        print(
            batch, "matched comparisons:", len(near), "heating:", hc, "charge time:", tc
        )


def audit(data=None):
    result = menu()
    hist = {p: tuple(sorted(p)) for p in result}
    curves = {p: quantile(p) for p in set(hist.values())}
    winners = [
        p
        for p, c in curves.items()
        if all(weakly_less_spread(c, d) for d in curves.values())
    ]
    assert len(curves) == 91
    assert winners == [(Q(156, 35), Q(24, 5), Q(24, 5), Q(26, 5))]
    winners = [p for p in result if hist[p] == winners[0]]
    assert len(winners) == 3
    baseline = quantile((Q(24, 5),) * 4)
    assert all(
        weakly_less_spread(baseline, c) and not weakly_less_spread(c, baseline)
        for c in curves.values()
    )
    print(
        "224 protocols; 91 distributions; 3 permutations at the common convex minimum."
    )
    if data is not None:
        for filename, expected in {
            "policies_all.csv": "b2ecf3955bc08d6982f830dfee4f8f092560e4aa249d117c9eff427373414109",
            "final_results.csv": "4656ab11497c2bef9cfe9d35fc9824df645738cda02e95c054293e5eafc87ad5",
        }.items():
            assert sha256((data / filename).read_bytes()).hexdigest() == expected
        with (data / "policies_all.csv").open() as f:
            raw = [tuple(map(Q, s)) for s in csv.reader(f)]
        assert len(raw) == len(result)
        for row, p in zip(raw, result):
            assert row[:3] == p[:3] and abs(p[3] - row[3]) <= Q(1, 2000)
        max_rounding = max(abs(sum(720 / v for v in row) - 600) for row in raw)
        assert max_rounding == Q(150, 3619)
        validation = compare_validation(data / "final_results.csv", hist)
        assert not set(winners) & validation.keys()
        print("Rounded CSV charge-time deviation, worst case (s):", max_rounding)
        print(
            "9 validation protocols, 45 cells: heating ranks 34 pairs correctly, 1 wrongly, 1 tie."
        )
        if (data / "external.csv").exists():
            external_check(data / "external.csv")
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "data",
        type=Path,
        nargs="?",
        help="Optional folder containing the unmodified source CSVs.",
    )
    audit(parser.parse_args().data)
