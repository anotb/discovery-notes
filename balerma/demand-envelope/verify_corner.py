"""Verify a pressure floor for the full withdrawal box with rational and ball arithmetic."""

import argparse
from collections import defaultdict
import csv
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen
from flint import arb, ctx, fmpq
from hydraulic_law import coefficients, loss

HERE = Path(__file__).resolve().parent
URL = "https://www.exeter.ac.uk/v8media/universityofexeter/emps/research/cws/downloads/data/3-epanet/BIN.inp"
SOURCE = "4fcd41b5da07b4e4b77cb90b86e97e1a6dea307a864269030d9e32172054d3af"
PRICE = dict(
    zip(
        map(
            Fraction, "113 126.6 144.6 162.8 180.8 226.2 285 361.8 452.2 581.8".split()
        ),
        map(
            Fraction,
            "7.22 9.10 11.92 14.84 18.38 28.60 45.39 76.32 124.64 215.85".split(),
        ),
    )
)


def ball(x):
    q = Fraction(x)
    return arb(fmpq(q.numerator, q.denominator))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--network", type=Path)
    p.add_argument(
        "--reference",
        action="store_true",
        help="Check the older design and its pressure upper bound instead.",
    )
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Use ordinary Python with assertions enabled.")
    raw = args.network.read_bytes() if args.network else urlopen(URL, timeout=30).read()
    assert sha256(raw).hexdigest() == SOURCE
    sec = {}
    for text in raw.decode("latin-1").splitlines():
        row = text.partition(";")[0].strip()
        if row == "[END]":
            break
        if row.startswith("["):
            tab = sec.setdefault(row, [])
        elif row:
            tab.append(row.split())
    assert all(
        not sec.get(s)
        for s in (
            "[DEMANDS]",
            "[PUMPS]",
            "[VALVES]",
            "[TANKS]",
            "[EMITTERS]",
            "[CONTROLS]",
            "[RULES]",
            "[PATTERNS]",
            "[STATUS]",
        )
    )
    options = [" ".join(v).upper() for v in sec["[OPTIONS]"]]
    assert all(
        s in options
        for s in (
            "UNITS LPS",
            "HEADLOSS D-W",
            "VISCOSITY 1",
            "SPECIFIC GRAVITY 1",
            "DEMAND MULTIPLIER 0.45",
        )
    )
    cert = json.loads(
        (
            HERE
            / ("reference-upper.json" if args.reference else "corner-certificate.json")
        ).read_bytes()
    )
    heads = {k: Fraction(v) for k, v in cert["trial_head_m"].items()}
    elev = {n: Fraction(e) for n, e, *_ in sec["[JUNCTIONS]"]}
    assert set(heads) == set(elev) and len(elev) == 443
    supply = {r[0]: Fraction(r[1]) for r in sec["[RESERVOIRS]"]}
    assert len(supply) == 4 and all(len(r) == 2 for r in sec["[RESERVOIRS]"])
    dhmap = {**heads, **supply}
    want = {
        row[0]: Fraction(row[2]) * Fraction(45, 100) * Fraction(3, 2)
        for row in sec["[JUNCTIONS]"]
    }
    assert (
        all(v >= 0 for v in want.values()) and sum(v > 0 for v in want.values()) == 442
    )
    diameter = {k: Fraction(v) for k, v in cert["diameter_mm"].items()}
    with (HERE / "pipe-sizes.csv").open(newline="") as stream:
        label = "growth_design_mm" if args.reference else "new_design_mm"
        assert diameter == {
            r["pipe_id"]: Fraction(r[label]) for r in csv.DictReader(stream)
        }
    if args.reference:
        ref = HERE.parent / "certificate.csv"
        with ref.open(newline="") as stream:
            assert diameter == {
                r["pipe_id"]: Fraction(r["demand_growth_search_mm"])
                for r in csv.DictReader(stream)
            }
    boxes = cert["flow_brackets_lps"]
    assert (
        set(diameter) == set(boxes) == {r[0] for r in sec["[PIPES]"]}
        and len(boxes) == 454
    )
    ctx.prec = 128
    pi = arb.pi()
    ln = lambda x: x.log()
    incoming = defaultdict(Fraction)
    graph = defaultdict(set)
    tested = set()
    cost = Fraction(0)
    for pipe, i, j, length, old, rough, minor, status, *_ in sec["[PIPES]"]:
        assert (
            status.upper() == "OPEN"
            and Fraction(minor) == 0
            and Fraction(length) > 0
            and diameter[pipe] in PRICE
        )
        graph[i].add(j)
        graph[j].add(i)
        cost += PRICE[diameter[pipe]] * Fraction(length)
        coef = coefficients(diameter[pipe], length, rough, ball, pi, ln)
        combo = (diameter[pipe], rough)
        if combo not in tested:
            tested.add(combo)
            s, resistance, a, alpha, c = coef
            assert s > 0 and resistance > 0 and a > 0
            # Above Re=4000, -log(a+b)>1 and b/(a+b)<1 give positive slope for q²f.
            b = ball("5.74") / ball(4000) ** ball("0.9")
            assert -(a + b).log() > 1
            # In transition the derivative of r² f(r) divided by r has this cubic.
            # Cover 1<=r<=2. The endpoint formulas f(1)=0.032 and f(2)=fa
            # follow by collecting coefficients in the Dunlop polynomial.
            for m in range(256):
                r = arb(ball(Fraction(513 + 2 * m, 512)), ball(Fraction(1, 512)))
                deriv = 2 * c[0] + r * (3 * c[1] + r * (4 * c[2] + r * 5 * c[3]))
                assert deriv > 0
        low, high = map(Fraction, boxes[pipe])
        head_drop = ball(dhmap[i] - dhmap[j])
        assert low < high and loss(ball(low), coef, ball, pi, ln) < head_drop < loss(
            ball(high), coef, ball, pi, ln
        )
        incoming[i] -= low if args.reference else high
        incoming[j] += high if args.reference else low
    reached = set(supply)
    pending = list(supply)
    while pending:
        v = pending.pop()
        for n in graph[v] - reached:
            reached.add(n)
            pending.append(n)
    assert reached == set(dhmap)
    minp = min(h - elev[n] for n, h in heads.items())
    sign = -1 if args.reference else 1
    slack = min(sign * (incoming[n] - v) for n, v in want.items())
    assert slack > 0
    if args.reference:
        assert minp < Fraction(14036, 1000) and cost == Fraction("2499905.212")
    else:
        assert minp > Fraction(20017, 1000) and cost == Fraction("2565554.152")
    print("All 454 flow intervals and commercial pipe sizes checked.")
    print("Corner request L/s", float(sum(want.values())), "pipe cost EUR", float(cost))
    print("Exact minimum trial pressure (m)", minp, "=", float(minp))
    print("Minimum signed inflow margin (L/s)", slack, "=", float(slack))


if __name__ == "__main__":
    main()
