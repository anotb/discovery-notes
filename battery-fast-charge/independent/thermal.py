"""Certify thermal minimax rankings with log-Laplace interpolation between rational knots."""

from fractions import Fraction as Q
from functools import cache
from flint import arb, fmpq, ctx
from verify import menu

ctx.prec = 100
SCALE = 10**9


def ball(f):
    f = Q(f)
    return arb(fmpq(f.numerator, f.denominator))


def table_at(lam, policies):
    decay = {}
    source = {}
    for rate in {v for row in policies for v in row}:
        depth = Q(6, 5) / rate
        if lam:
            decay[rate] = (-ball(lam * depth)).exp()
            source[rate] = ball(rate * rate / lam) * (1 - decay[rate])
        else:
            decay[rate] = arb(1)
            source[rate] = ball(depth * rate * rate)
    rows = []
    for rates in policies:
        v = arb(0)
        limits = []
        for r in rates:
            v = v * decay[r] + source[r]
            limits.append(
                (
                    int((v * SCALE).lower().floor().unique_fmpz()),
                    int((v * SCALE).upper().ceil().unique_fmpz()),
                )
            )
        rows.append(tuple(limits))
    return rows


def certify():
    official = menu()
    baseline = (Q(24, 5),) * 4
    all_p = official + [baseline]
    win = (Q(26, 5), Q(24, 5), Q(24, 5), Q(156, 35))
    i_win = all_p.index(win)
    i_base = len(official)

    # Any stage attaining the profile maximum receives current for >=90 s.
    # λ>=30 means τ<=20 s. In each menu the winner attains its minimum I_max.
    assert (1 - (-ball(Q(9, 2))).exp()) * ball(Q(10804, 10000)) > 1
    assert max(win) == min(map(max, official))
    assert max(baseline) == min(map(max, all_p))
    assert min(max(row) ** 2 / max(baseline) ** 2 for row in official) == Q(169, 144)

    @cache
    def rows(k):
        return table_at(k, all_p)

    def interpolation_ok(a, b, limit, winner, total):
        left, right = rows(a), rows(b)
        # A single-mode temperature moves monotonically towards the constant
        # forcing equilibrium on each stage. Its peak is a stage endpoint.
        u, v = max(y for _, y in left[winner]), max(y for _, y in right[winner])
        fac = limit * (1 - (b - a) ** 2 / 32)  # <= limit exp(-h²/32)
        for r, s in zip(left[:total], right[:total]):
            if not any(
                u * fac.denominator <= z[0] * fac.numerator
                and v * fac.denominator <= w[0] * fac.numerator
                for z, w in zip(r, s)
            ):
                return False
        return True

    def cover(start, end, limit, w, n, depth=0):
        assert depth < 18
        if interpolation_ok(start, end, limit, w, n):
            return 1
        mid = (start + end) / 2
        return cover(start, mid, limit, w, n, depth + 1) + cover(
            mid, end, limit, w, n, depth + 1
        )

    for limit, w, n in [
        (Q(10804, 10000), i_win, len(official)),
        (Q(112895, 100000), i_base, len(all_p)),
    ]:
        pieces = sum(cover(Q(a), Q(a + 1), limit, w, n) for a in range(30))
        print(
            f"Max regret < {float(limit):.6f}: {pieces} intervals and an analytic fast-cooling tail"
        )

    def point_lower(index, lam, n):
        t = rows(lam)
        return Q(
            max(x for x, y in t[index]), min(max(y for x, y in row) for row in t[:n])
        )

    assert point_lower(i_win, Q(6000, 3868), len(official)) > Q(108027, 100000)
    assert point_lower(i_base, Q(600, 303), len(all_p)) > Q(11288, 10000)
    witnesses = [Q(n, 5) for n in range(0, 55)] + [Q(60000, 13324), Q(20), Q(30)]
    lower = [
        max(point_lower(i, l, len(official)) for l in witnesses)
        for i in range(len(official))
    ]
    # Candidate for the small-τ competitor witness if other protocols tie at infinity.
    print(
        "Nearest certified loser regret exceeds",
        f"{float(min(x for i, x in enumerate(lower) if i != i_win)):.7f}",
    )
    assert min(x for i, x in enumerate(lower) if i != i_win) > Q(1128, 1000)
    print(
        "Optimum with baseline restored: constant 4.8C; all 224 alternatives >=169/144"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    certify()
