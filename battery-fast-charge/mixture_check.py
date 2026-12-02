"""Second verification of positive-mixture dual weights using interval monotonicity in tau."""

from fractions import Fraction as F
from functools import lru_cache
import json
from pathlib import Path
import argparse
from verify import ball, make_menu
from flint import arb


def verify(path, restored, cap):
    policies, const = make_menu()
    winner = (F(26, 5), F(24, 5), F(24, 5), F(156, 35))
    if restored:
        policies.append(const)
        winner = const
    idx = policies.index(winner)
    assert all(a >= b for a, b in zip(winner, winner[1:]))
    weights = json.loads(path.read_text())
    assert len(weights) == len(policies)
    for block in weights:
        assert len(block) == 4
        for w in block:
            assert (
                len(w) == 4 and all(type(x) == int and x >= 0 for x in w) and sum(w) > 0
            )
    knots = sorted({q for p in policies for q in p})
    labels = {q: i for i, q in enumerate(knots)}
    ids = [[labels[q] for q in p] for p in policies]
    times = [ball(720 / q) for q in knots]
    sq = [ball(q * q) for q in knots]
    # All endpoints have reached the current step for at least 90 seconds.
    cold, hot = F(5), F(100000000)
    eta = F(1, 10000000)
    assert (-ball(90 / cold)).exp() < ball(eta)
    assert (ball(600 / hot)).exp() < ball(F(100001, 100000))
    assert min(720 / q for q in knots) >= 90

    def heats(row):
        out = []
        total = 0
        for rate in row:
            total += 720 * rate
            out.append(total)
        return out

    h0 = heats(winner)
    for p, block in zip(policies, weights):
        other = heats(p)
        for j, w in enumerate(block):
            assert sum(w) * (winner[j] ** 2 + eta * (64 - winner[j] ** 2)) < cap * (
                1 - eta
            ) * sum(k * x * x for k, x in zip(w, p))
            assert sum(w) * F(100001, 100000) * h0[j] < cap * sum(
                k * x for k, x in zip(w, other)
            )
    # Outward-rounded integer endpoints allow exact dot products with the supplied
    # integer weights. q(tau)=integral of I² exponential kernel is increasing in tau.
    scale = 2**32

    @lru_cache(maxsize=100)
    def table(t):
        tau = ball(t)
        decay = [(-h / tau).exp() for h in times]
        influx = [-tau * s * (-h / tau).expm1() for h, s in zip(times, sq)]
        all_lower = []
        win_upper = []
        for i, p in enumerate(ids):
            q = arb(0)
            values = []
            for k in p:
                q = decay[k] * q + influx[k]
                values.append(int((scale * q).lower().floor().unique_fmpz()))
                if i == idx:
                    win_upper.append(int((scale * q).upper().ceil().unique_fmpz()))
            all_lower.append(values)
        return all_lower, win_upper

    def valid(a, b):
        other = table(a)[0]
        own = table(b)[1]
        for scores, block in zip(other, weights):
            for j, w in enumerate(block):
                if sum(w) * own[j] * cap.denominator >= cap.numerator * sum(
                    k * x for k, x in zip(w, scores)
                ):
                    return False
        return True

    # Factor-two intervals keep the monotonic ratio enclosure well-scaled.
    edges = [cold]
    while edges[-1] < hot:
        edges.append(min(hot, 2 * edges[-1]))
    segs = list(zip(edges, edges[1:]))
    count = 0
    while segs:
        a, b = segs.pop()
        if valid(a, b):
            count += 1
        else:
            assert (b - a) / a > F(1, 10**9)
            mid = (a + b) / 2
            segs.extend(((a, mid), (mid, b)))
    print(
        path.name,
        "certified mixed-mode peak rise ratio <",
        float(cap),
        "using",
        count,
        "finite intervals",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--weights", type=Path, default=Path(__file__).resolve().parent / "independent"
    )
    args = parser.parse_args()
    verify(args.weights / "official-dual.json", False, F("1.091"))
    verify(args.weights / "restored-dual.json", True, F("1.155"))
