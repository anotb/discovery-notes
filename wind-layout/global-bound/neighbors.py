"""Bound the high-deficit tail from turbine-to-turbine distance and the official wind rose."""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import chain
from pathlib import Path
import json
import numpy as np
from flint import arb, fmpq
import cover

HERE = Path(__file__).resolve().parent
TURBINES = 81
PPM_STEP = 100


def hull(points):
    """Integer monotone-chain convex hull in tenths of a metre."""
    points = sorted(set(points))

    def lower(seq):
        h = []
        for x, y in seq:
            while len(h) >= 2:
                (ax, ay), (bx, by) = h[-2:]
                if (bx - ax) * (y - ay) > (by - ay) * (x - ax):
                    break
                h.pop()
            h.append((x, y))
        return h[:-1]

    return lower(points) + lower(reversed(points))


def footprints():
    source = cover.file("iea37-boundary-cs4.yaml")["boundaries"]

    def decimetres(v):
        z = 10 * F(v)
        assert z.denominator == 1
        return int(z)

    sets = [
        [(decimetres(x), decimetres(y)) for x, y in ring] for ring in source.values()
    ]
    out = {}
    for m in range(1, 1 << len(sets)):
        p = hull(chain.from_iterable(s for i, s in enumerate(sets) if m >> i & 1))
        twice = 0
        perimeter = arb(0)
        for (x, y), (u, v) in zip(p, p[1:] + p[:1]):
            twice += x * v - y * u
            perimeter += arb((x - u) ** 2 + (y - v) ** 2).sqrt() / 10
        assert twice > 0
        out[m] = (arb(twice) / 200, perimeter)
    return out


def neighbor_count(r, footprints):
    """Count at least this many turbines with a neighbor at distance <= r."""
    caps = [0]
    for mask, (area, perimeter) in footprints.items():
        c = 2 * area / (arb(3).sqrt() * r * r) + perimeter / (2 * r) + 1
        upper = int(float(c))
        assert c < upper + 1
        choices = [upper]
        choices.extend(
            caps[a] + caps[mask ^ a] for a in range(1, mask) if a & mask == a
        )
        caps.append(min(choices))
    return max(0, TURBINES - caps[-1])


def angular_group(r, offset):
    """Integer units of 100 ppm in a guaranteed single upstream wake."""
    angle = fmpq(2 * abs(offset) + 1, 360)
    sine, cosine = arb.sin_cos_pi_fmpq(angle)
    sigma0 = arb(198) / arb(8).sqrt()
    kr = cover.rat(".0324555") * r
    amplitude = 1 - (1 - (66 / (sigma0 + kr)) ** 2).sqrt()
    value = amplitude * (-((r * sine / (sigma0 + kr * cosine)) ** 2) / 2).exp()
    lower = max(0, int(float(value) * 10000) - 1)
    assert value >= arb(lower) / 10000
    return lower


def hours_and_power(ranks):
    rose = cover.file("iea37-windrose-cs4.yaml")["definitions"]["wind_inflow"][
        "properties"
    ]
    assert list(map(F, rose["direction"]["bins"])) == list(range(360))
    speed = list(map(F, rose["speed"]["bins"]))
    assert all(0 < v < 25 for v in speed)
    # Time weights round down to microhours per year. Power bounds round
    # outward to whole watts (one millionth of a megawatt).
    hours = np.array(
        [
            [int(8760 * 10**6 * F(a) * F(b)) for b in p]
            for a, p in zip(rose["direction"]["frequency"], rose["speed"]["frequency"])
        ],
        dtype=np.int64,
    )
    assert hours.shape == (360, len(speed)) and hours.min() >= 0
    assert int(hours.max()) * len(speed) * 10**7 < 2**62
    assert ranks.shape == (180, 81) and ranks.min() >= 0
    caps = np.tile(ranks[:, -1], 2)
    assert np.all(caps % PPM_STEP == 0)
    caps = caps // PPM_STEP
    cache = {}

    def curve(q):
        if q not in cache:
            v = [
                10**7
                * (min(F(1), max(F(0), (s * (1 - F(int(q), 10000)) - 4) / 7))) ** 3
                for s in speed
            ]
            cache[q] = (
                np.array([a.numerator // a.denominator for a in v], dtype=np.int64),
                np.array([-(-a.numerator // a.denominator) for a in v], dtype=np.int64),
            )
        return cache[q]

    base = np.vstack([curve(q)[0] for q in caps])
    by_q = {}

    def excess(q):
        if q not in by_q:
            # Nonnegative excess energy in milli-MWh (kWh), rounded down
            # separately in each direction. 10^6 microhours x 10^6 micro-MW.
            by_q[q] = np.sum(np.maximum(0, base - curve(q)[1]) * hours, axis=1) // 10**9
        return by_q[q]

    return excess


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, default=cover.inputs)
    p.add_argument("--ranks", type=Path, default=HERE / "strip-ranks.json")
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    cover.inputs = args.inputs
    footprints_by_group = footprints()
    ranks = np.array(
        json.loads(args.ranks.read_bytes())["deficits_ppm"], dtype=np.int64
    )
    assert np.all(np.diff(ranks, axis=1) >= 0)
    excess = hours_and_power(ranks)
    receipts = []
    previous = 0
    total = 0
    assert (
        neighbor_count(1500, footprints_by_group) >= 42
        and angular_group(1500, 3) >= 1200
    )
    for radius in range(800, 6001, 50):
        count = neighbor_count(radius, footprints_by_group)
        assert count >= previous
        if count == previous:
            continue
        extra = np.zeros(360, dtype=np.int64)
        for j in range(-30, 31):
            q = angular_group(radius, j)
            extra += np.roll(excess(q), -j)
        floor = int(np.min(extra))
        total += (count - previous) * floor
        receipts.append(
            dict(
                radius_m=radius,
                receivers_with_a_neighbor_at_least=count,
                extra_kwh_per_receiver=floor,
            )
        )
        previous = count
    gross, strip_upper = cover.score(ranks)
    correction = arb(total) / 1000
    upper = strip_upper - correction
    assert gross - upper > 50000
    print("Extra loss (MWh/year):", correction)
    print(
        "Gross:",
        gross,
        "upper:",
        upper,
        "unavoidable:",
        gross - upper,
        "percent:",
        100 * (gross - upper) / gross,
    )
    print(
        "At least 42 turbines each have at least seven bearings with >=12% speed deficit."
    )
    if args.output:
        args.output.write_text(
            json.dumps(
                dict(
                    extra_kwh=total,
                    receivers=receipts,
                    gross=str(gross),
                    upper=str(upper),
                    loss=str(gross - upper),
                ),
                indent=2,
            )
            + "\n"
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    main()
