"""A checkable lower bound against every unit-charge waveform.

Read the rational dual measure in witness.json. Every exponential and sum
is enclosed by Arb. The fitting code is not part of the certificate.
"""
import json
from pathlib import Path
from flint import arb, ctx, fmpq


def rational(a, b):
    return arb(fmpq(a, b))


def check(path=Path(__file__).with_name("witness.json"), subdivisions=64):
    ctx.prec = 100
    data = json.loads(Path(path).read_text())
    n = data["N"]
    power = data["power"]
    cut = data["cut"]
    assert len(data["rates"]) == len(data["weights"]) == n + 1
    assert power >= 1 and 0 <= cut < n and subdivisions > 0
    edge = [rational(i**power, n**power) for i in range(n + 1)]
    widths = [b - a for a, b in zip(edge, edge[1:])]
    rates = [rational(v, data["rate_units"]) for v in data["rates"]]
    weights = [rational(v, data["weight_units"]) for v in data["weights"]]
    log_two = arb(2).log()
    assert all(rate > log_two for rate in rates)
    assert all(w >= 0 for w in weights)
    mass = sum(weights)
    assert mass > 0
    inverse_peaks = [(l + 1 - log_two)**2 / l for l in rates]

    # Source j<n is uniform in time over grid interval j. The first
    # cut intervals use the infinite cooling rate (the current cap).
    # Source n is a unit-time atom at the final finite cooling rate.
    peak = []
    for j in range(n + 1):
        if j == n:
            peak.append(weights[j] * inverse_peaks[j])
        elif j < cut:
            peak.append(weights[j] / widths[j])
        else:
            rate = rates[j]
            factor = weights[j] * inverse_peaks[j] / (rate * widths[j])
            peak.append(factor * (-(-rate * widths[j]).expm1()))

    reciprocal_integral = arb(0)
    for k in range(n):
        step = widths[k] / subdivisions
        endpoints = [arb(0) for _ in range(subdivisions + 1)]
        curvature = [arb(0) for _ in range(subdivisions)]
        if k < cut:
            endpoints = [peak[k] for _ in endpoints]
        else:
            rate = rates[k]
            scale = weights[k] * inverse_peaks[k] / (rate * widths[k])
            # The active uniform source is concave within its interval.
            # The descending order avoids subtractive cancellation at its end.
            for m in range(subdivisions):
                remaining = (subdivisions - m) * step
                endpoints[m] += scale * (-(-rate * remaining).expm1())

        for j in range(max(cut, k+1), n + 1):
            rate = rates[j]
            # To the left of its support every finite source is exponential.
            value = peak[j] * (-rate * (edge[j] - edge[k])).exp()
            growth = (rate * step).exp()
            endpoints[0] += value
            for m in range(subdivisions):
                value *= growth
                endpoints[m+1] += value
                curvature[m] += rate**2 * value

        for m in range(subdivisions):
            # If W'' <= M, then W is at least the endpoint chord minus
            # M*h^2/8. The reciprocal of that positive affine minorant
            # is convex, so its trapezoid bounds the integral from above.
            error = curvature[m] * step**2 / 8
            left = endpoints[m] - error
            right = endpoints[m+1] - error
            assert left > 0 and right > 0
            reciprocal_integral += step * (1/left + 1/right) / 2

    bound = 1 / (mass * reciprocal_integral)
    assert bound > rational(11030590, 10000000)
    return bound


if __name__ == "__main__":
    print(f"Every unit-charge waveform has competitive ratio at least {check()}.")
