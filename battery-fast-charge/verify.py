"""Convex-order and minimax peak-temperature certificates for the Attia design space."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

from flint import arb, ctx

F = Fraction
ctx.prec = 112


def ball(v):
    v = F(v)
    return arb(v.numerator) / v.denominator


def make_menu():
    c1 = tuple(F(v) / 10 for v in (36, 40, 44, 48, 52, 56, 60, 70, 80))
    c2, c3 = c1[:-1], c1[:-3]
    constant = (F(24, 5),) * 4
    policies = []
    for a, b, c in product(c1, c2, c3):
        residual = F(5, 6) - 1 / a - 1 / b - 1 / c
        if residual <= 0:
            continue
        policy = (a, b, c, 1 / residual)
        if F(1, 10) <= policy[3] <= F(481, 100) and policy != constant:
            policies.append(policy)
    assert len(policies) == 224
    assert all(sum(720 / q for q in p) == 600 for p in policies)
    return policies, constant


def compare_convex(policies, candidate):
    knots = sorted({q for p in policies for q in p})

    def hinges(profile):
        return tuple(
            sum(720 * max(0, q - strike) / q for q in profile) for strike in knots
        )

    counts = Counter(tuple(sorted(p)) for p in policies)
    reference = hinges(candidate)
    minimizers = []
    for rates in counts:
        costs = hinges(rates)
        assert all(a <= b for a, b in zip(reference, costs))
        if costs == reference:
            minimizers.append(rates)
        else:
            assert any(a < b for a, b in zip(reference, costs))
    assert minimizers == [tuple(sorted(candidate))]
    return len(knots), len(counts), counts[minimizers[0]]


def thermal(policies, candidate, lower, upper, witness, other_floor, restored):
    """Enclose every peak on the continuous interval; separate all competing policies."""
    knots = sorted({q for p in policies for q in p})
    ix = {q: i for i, q in enumerate(knots)}
    indices = [[ix[q] for q in p] for p in policies]
    squared = [ball(q * q) for q in knots]
    duration = [ball(720 / q) for q in knots]
    idx = policies.index(candidate)

    @lru_cache(maxsize=256)
    def peaks(time):
        tau = ball(time)
        decay = [(-h / tau).exp() for h in duration]
        influx = [-tau * s * (-h / tau).expm1() for h, s in zip(duration, squared)]
        lbs, ubs = [], []
        for row in indices:
            q = arb(0)
            lb = ub = arb(0)
            for i in row:
                q = decay[i] * q + influx[i]
                lb = max(lb, q.lower())
                ub = max(ub, q.upper())
            lbs.append(lb)
            ubs.append(ub)
        return lbs, ubs

    # At either tail the exact thermal recurrence is unnecessary.
    # Each policy has a stage >= candidate's peak current, lasting >=90 s.
    assert all(
        max(p) >= max(candidate) and min(720 / q for q in p) >= 90 for p in policies
    )
    assert 1 / (1 - (-ball(90) / 20).exp()) < ball(upper)
    # Q(T) lies between exp(-600/tau)*H and H; the peak is no larger than H.
    assert all(sum(candidate) <= sum(p) for p in policies)
    tmax = max(sum(720 / q for q in p) for p in policies)
    assert (ball(tmax) / 10000).exp() < ball(upper)

    stack = [(F(20), F(10000))]
    certificates = 0
    while stack:
        a, b = stack.pop()
        lb = min(peaks(a)[0])
        ub = peaks(b)[1][idx]
        if ub < ball(upper) * lb:
            certificates += 1
        else:
            assert b - a > F(1, 1_000_000)
            mid = (a + b) / 2
            stack.extend(((a, mid), (mid, b)))
    lbs, ubs = peaks(witness)
    assert lbs[idx] > ball(lower) * min(ubs)

    if restored:
        # In the tau -> 0 limit each ratio tends to the squared peak-rate ratio.
        assert all(
            (max(p) / max(candidate)) ** 2 >= other_floor
            for i, p in enumerate(policies)
            if i != idx
        )
    else:
        unseen = set(range(len(policies))) - {idx}
        for time in (
            1,
            40,
            60,
            F(145, 2),
            100,
            F("133.282"),
            160,
            240,
            375,
            500,
            1000,
            2000,
        ):
            lbs, ubs = peaks(F(time))
            cutoff = ball(other_floor) * min(ubs)
            unseen.difference_update(i for i in list(unseen) if lbs[i] > cutoff)
        assert not unseen, [policies[i] for i in unseen]
    assert lower < upper < other_floor
    return dict(
        policy=list(map(str, candidate)),
        whole_positive_axis=True,
        worst_ratio_interval=list(map(str, (lower, upper))),
        every_other_worst_ratio_at_least=str(other_floor),
        lower_witness_seconds=str(witness),
        certified_middle_intervals=certificates,
    )


def main():
    policies, const = make_menu()
    winner = (F(26, 5), F(24, 5), F(24, 5), F(156, 35))
    conv = compare_convex(policies, winner)
    conv_const = compare_convex(policies + [const], const)
    assert conv == (82, 91, 3) and conv_const == (82, 92, 1)
    results = {
        "original": thermal(
            policies,
            winner,
            F("1.0803960"),
            F("1.0803965"),
            F("386.4438"),
            F("1.1290"),
            False,
        ),
        "constant_restored": thermal(
            policies + [const],
            const,
            F("1.1289255"),
            F("1.1289265"),
            F("303.1356"),
            F(169, 144),
            True,
        ),
        "convex_minimizers": [
            list(map(str, p)) for p in policies if sorted(p) == sorted(winner)
        ],
    }
    # Table entries print the fourth C-rate to three decimal places. Replaying
    # those rates at exactly 20% SOC per stage slightly changes elapsed time.
    rounded = [p[:3] + (round(p[3], 3),) for p in policies]
    wr = winner[:3] + (round(winner[3], 3),)
    times = [sum(720 / q for q in p) for p in rounded]
    largest = rounded[times.index(max(times))]
    assert max(times) > sum(720 / q for q in wr)
    # At phi(I)=(I-1)_+, accumulated cost equals the common charge minus
    # elapsed time. Its unique minimizer differs from all quadratic minimizers.
    heat_min = min(map(sum, rounded))
    assert times.count(max(times)) == 1 and sum(largest) > heat_min
    results["rounded_rates"] = dict(
        duration_range_seconds=[float(min(times)), float(max(times))],
        hinge_minimizer=list(map(str, largest)),
        original=thermal(
            rounded, wr, F("1.080"), F("1.081"), F(386), F("1.128"), False
        ),
        constant_restored=thermal(
            rounded + [const], const, F("1.128"), F("1.130"), F(303), F(169, 144), True
        ),
    )
    return results


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    result = json.dumps(main(), indent=2)
    print(result)
    if args.output:
        args.output.write_text(result + "\n", encoding="utf-8")
