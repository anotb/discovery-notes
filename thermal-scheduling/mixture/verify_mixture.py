"""Finite-pole dual lower bound for the universal thermal scheduling problem."""
import json
from pathlib import Path
from flint import arb, ctx, fmpq


def rational(a, b):
    return arb(fmpq(a, b))


def verify(path=Path(__file__).with_name("witness.json"), pieces=32,
           fast=100_000_000, slow_denominator=1_000_000, cap_scalar=False):
    ctx.prec = 110
    inp = json.loads(Path(path).read_text())
    n = inp["n"]
    edge = [rational(i**inp["power"], n**inp["power"]) for i in range(n+1)]
    widths = [b-a for a, b in zip(edge, edge[1:])]
    entries = inp["sources"]
    assert len(entries) == n
    log2 = arb(2).log()
    slow = rational(1, slow_denominator)
    fast = arb(fast)
    slow_fraction = (-slow).exp()

    # Scalar peaks use the known one-rate oracle. For mixed rates we only
    # need an upper bound on the oracle, furnished by an explicit waveform.
    scalar = []
    local = [arb(0) for _ in range(n)]
    slow_mass = [arb(0) for _ in range(n)]
    mass = arb(0)
    for j, (kind, code, units) in enumerate(entries):
        weight = rational(units, inp["weight_units"])
        par = rational(code, inp["rate_units"])
        assert weight >= 0 and par > 0
        mass += weight
        if kind == "inf" or (cap_scalar and kind == "s" and par > fast):
            # The witness's fast-only tag is realized here at finite F.
            # F * H_*(F) < 1, so using 1 in its place is conservative.
            assert fast > log2
            local[j] = weight / widths[j]
        elif kind == "m":
            assert fast > par
            if par < 2 * log2:
                charge = 2 * (-(-par/2).expm1()) / par
            else:
                assert par >= 2 * log2
                charge = (par + 1 - 2 * log2).sqrt() / par
            inverse_upper_peak = charge**2 * (1 - par/fast)
            local[j] = weight * inverse_upper_peak / widths[j]
            slow_mass[j] = weight * inverse_upper_peak * par * slow_fraction
        else:
            assert kind in ("s", "atom") and par > log2
            inverse_peak = (par + 1 - log2)**2 / par
            if kind == "s":
                scale = weight * inverse_peak / (par * widths[j])
                peak = scale * (-(-par * widths[j]).expm1())
            else:
                scale = peak = weight * inverse_peak
            scalar.append((j, kind, par, scale, peak))

    # Keep the uniform fast contribution at least local[k] on bin k.
    # Its own sources give C_k*(1-exp(-F*(b-s))). At b the later
    # bins already supply C_{k+1}. An endpoint atom of mass
    # max(0,C_k-C_{k+1})/F supplies the shortfall, since 1/H_*(F)>F.
    # Backward induction handles every bin, including the terminal one.
    # max on the rational enclosures uses the Arb absolute value.
    for lhs, rhs in zip(local, local[1:] + [arb(0)]):
        delta = lhs - rhs
        mass += (delta + abs(delta)) / (2*fast)
    assert mass > 0
    integral = arb(0)
    for k, h in enumerate(widths):
        step = h / pieces
        offsets = [i*step for i in range(pieces+1)]
        lengths = [step] * pieces
        future = sum(slow_mass[k+1:], arb(0))
        values = [future + slow_mass[k] * (1 - u/h) for u in offsets]
        curvature = [arb(0) for _ in lengths]
        for j, kind, rate, scale, peak in scalar:
            if j < k:
                continue
            if j == k and kind == "s":
                # This contribution is concave, so costs no upper curvature.
                for m, u in enumerate(offsets):
                    values[m] += scale * (-(-rate * (h-u)).expm1())
                continue
            where = edge[j+1] if kind == "atom" else edge[j]
            value = peak * (-rate * (where - edge[k])).exp()
            values[0] += value
            growth = (rate * step).exp()
            square_rate = rate**2
            for m in range(len(lengths)):
                value *= growth
                values[m+1] += value
                curvature[m] += square_rate * value
        for m, dx in enumerate(lengths):
            instantaneous = local[k]
            error = curvature[m] * dx**2 / 8
            left = values[m] + instantaneous - error
            right = values[m+1] + instantaneous - error
            assert left > 0 and right > 0
            integral += dx * (1/left + 1/right) / 2

    lower = 1/(mass*integral)
    if not cap_scalar and fast == 100_000_000 and slow_denominator == 1_000_000:
        assert lower > rational(1112091, 1000000)
    if cap_scalar and fast == 1000 and slow_denominator == 50:
        assert lower > rational(110488, 100000)
    return lower


if __name__ == "__main__":
    print("Single- and two-rate lower bound:", verify())
    print("Rates in [0.02, 1000]:", verify(fast=1000, slow_denominator=50,
                                            cap_scalar=True))
