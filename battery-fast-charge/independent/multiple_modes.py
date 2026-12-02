"""Rigorous comparison for arbitrary positive mixtures of exponential cooling kernels."""

from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import json
from thermal import ball, table_at, menu

HERE = Path(__file__).resolve().parent


def check_menu(restored, upper, lower, knots, amplitudes, rival):
    policies = menu()
    constant = (Q(24, 5),) * 4
    winner = (Q(26, 5), Q(24, 5), Q(24, 5), Q(156, 35))
    file = "official-dual.json"
    if restored:
        policies.append(constant)
        winner = constant
        file = "restored-dual.json"
    assert all(a >= b for a, b in zip(winner, winner[1:]))
    wi = policies.index(winner)
    weights = json.loads((HERE / file).read_text())
    assert len(weights) == len(policies)
    for wset in weights:
        assert len(wset) == 4
        for w in wset:
            assert (
                len(w) == 4 and all(type(x) == int and x >= 0 for x in w) and sum(w) > 0
            )

    @lru_cache(maxsize=256)
    def table(lam):
        return table_at(lam, policies)

    @lru_cache(maxsize=256)
    def largest(lam):
        # Upper bound on the worst endpoint ratio over all frozen comparison
        # weights. Fractions are compared as integers without approximate exp.
        vals = table(lam)
        worst_num, worst_den = 0, 1
        for comp, wset in zip(vals, weights):
            for j, ws in enumerate(wset):
                den = sum(w * z[0] for w, z in zip(ws, comp))
                num = sum(ws) * vals[wi][j][1]
                assert den > 0
                if num * worst_den > worst_num * den:
                    worst_num, worst_den = num, den
        return Q(worst_num, worst_den)

    def cover(a, b, depth=0):
        assert depth < 20
        # log H_target is convex; chord interpolation overestimates it.
        # log weighted H_rival has second derivative <=1/4, so its chord
        # overestimates it by <=(b-a)^2/32 for λ dimensionless.
        if max(largest(a), largest(b)) < upper * (1 - (b - a) ** 2 / 32):
            return 1
        mid = (a + b) / 2
        return cover(a, mid, depth + 1) + cover(mid, b, depth + 1)

    count = sum(cover(Q(i), Q(i + 1)) for i in range(120))

    # λ>120, every segment has length d>=0.15 in ten-minute units.
    eta = Q(1, 10**7)
    assert (-ball(18)).exp() < ball(eta)
    for comp, wset in zip(policies, weights):
        assert min(Q(6, 5) / v for v in comp) >= Q(3, 20)
        for j, ws in enumerate(wset):
            a = winner[j] ** 2 + eta * (64 - winner[j] ** 2)
            b = (1 - eta) * sum(w * r * r for w, r in zip(ws, comp)) / sum(ws)
            assert a < upper * b

    # A concrete positive mixture and single comparison schedule bound the
    # optimal candidate's worst regret from below. Both schedules are
    # nonincreasing so their true continuous-time maxima are endpoints.
    rival = next(i for i, row in enumerate(policies) if row[:3] == rival)
    assert all(a >= b for a, b in zip(policies[rival], policies[rival][1:]))
    assert all(x > 0 for x in knots + amplitudes)
    lo = [Q(0)] * 4
    hi = [Q(0)] * 4
    for lam, amp in zip(knots, amplitudes):
        vals = table(lam)
        for j in range(4):
            lo[j] += amp * vals[wi][j][0]
            hi[j] += amp * vals[rival][j][1]
    assert max(lo) > lower * max(hi)
    print(
        file,
        "intervals",
        count,
        "mixture lower",
        float(max(lo) / max(hi)),
        "upper",
        float(upper),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    knots = list(map(Q, [".16910", "9.37024"]))
    amps = list(map(Q, [".19741", "1"]))
    check_menu(
        False,
        Q("1.0879"),
        Q("1.087579"),
        knots,
        amps,
        tuple(map(Q, ["7", "5.2", "4.4"])),
    )
    knots = list(map(Q, [".0000001", "5.66241"]))
    amps = list(map(Q, [".15851", "1"]))
    check_menu(
        True, Q("1.1499"), Q("1.14909"), knots, amps, tuple(map(Q, ["7", "4.8", "4.4"]))
    )
