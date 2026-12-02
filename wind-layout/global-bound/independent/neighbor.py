"""Independent nearest-neighbor high-wake certificate on top of a strip cap."""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from pathlib import Path
import json
import numpy as np
from flint import arb, ctx
from verify import read_inputs, score, ball

ctx.prec = 128
N = 81


def hull(points):
    def half(pts):
        out = []
        for c in pts:
            while len(out) > 1:
                a, b = out[-2:]
                if (b[0] - a[0]) * (c[1] - a[1]) > (b[1] - a[1]) * (c[0] - a[0]):
                    break
                out.pop()
            out.append(c)
        return out[:-1]

    pts = sorted(set(points))
    v = half(pts) + half(pts[::-1])
    assert len(v) >= 3
    area2 = 0
    perimeter = F(0)
    for (x, y), (u, w) in zip(v, v[1:] + v[:1]):
        area2 += x * w - y * u
        perimeter += F(isqrt(((x - u) ** 2 + (y - w) ** 2) * 10**16) + 1, 10**8)
    assert area2 > 0
    # Coordinates are integer decimetres.
    return F(area2, 200), perimeter / 10


def partitions(items):
    if not items:
        yield ()
        return
    first = items[0]
    for r in range(len(items)):
        for rest in combinations(items[1:], r):
            group = (first, *rest)
            for partition in partitions([i for i in items if i not in group]):
                yield (group,) + partition


def pack_counts(polygons, radii):
    parts = list(partitions(list(range(5))))
    assert len(parts) == 52
    pts = []
    for poly in polygons.values():
        v = [(10 * F(x), 10 * F(y)) for x, y in poly]
        assert all(x.denominator == y.denominator == 1 for x, y in v)
        pts.append([(int(x), int(y)) for x, y in v])
    measures = {
        sub: hull([p for idx in sub for p in pts[idx]])
        for partition in parts
        for sub in partition
    }
    upper_two_root3 = F(115470054, 10**8)
    assert upper_two_root3**2 * 3 >= 4
    count = []
    for radius in radii:
        capacities = {
            subset: int(upper_two_root3 * a / (radius * radius) + p / (2 * radius) + 1)
            for subset, (a, p) in measures.items()
        }
        count.append(
            max(0, N - min(sum(capacities[g] for g in part) for part in parts))
        )
    assert all(x <= y for x, y in zip(count, count[1:]))
    return count


def wake_ppm(radius, eights):
    # Source separation r <= R, absolute misalignment <= a < pi/2.
    # sigma <= s+kR; r*sin(a)/(s+kr*cos(a)) increases in r and a.
    angle = arb.pi() * eights / 1440
    sn, cs = angle.sin_cos()
    s = arb(198) / arb(8).sqrt()
    k = ball(".0324555")
    t = arb(4356) / (s + k * radius) ** 2
    q = (
        t
        / (1 + (1 - t).sqrt())
        * (-(((radius * sn) / (s + k * radius * cs)) ** 2) / 2).exp()
    )
    v = int(float(q) * 1000000)
    if not arb(v) < 1000000 * q:
        v -= 1
    assert v >= 0 and arb(v) < 1000000 * q
    return v


def energy_floor(rose, base, radii, counts):
    # The stored joint probabilities, rounded downward in 1e-8 increments.
    weights = np.array(
        [
            [int(10**8 * F(d) * F(v)) for v in s]
            for d, s in zip(rose["direction"]["frequency"], rose["speed"]["frequency"])
        ],
        dtype=np.int64,
    )
    speeds = [int(F(v) * 100) for v in rose["speed"]["bins"]]
    assert max(speeds) < 2500 and all(
        F(v) * 100 == s for v, s in zip(rose["speed"]["bins"], speeds)
    )
    assert np.max(weights) * 10_000_000 * len(speeds) * 61 < 2**62
    den = (7 * 10**8) ** 3
    cache = {}

    def watts(lower, ceil=False):
        if (lower, ceil) not in cache:
            cache[lower, ceil] = np.array(
                [
                    (
                        10**7
                        * min(7 * 10**8, max(0, s * (10**6 - lower) - 4 * 10**8)) ** 3
                        + (den - 1 if ceil else 0)
                    )
                    // den
                    for s in speeds
                ],
                dtype=np.int64,
            )
        return cache[lower, ceil]

    qmax = np.tile(base.max(axis=1), 2)
    start_power = np.array([watts(v.item()) for v in qmax])
    total = 0
    prev = 0
    details = []
    for radius, number in zip(radii, counts):
        if number == prev:
            continue
        # Every nearest-source azimuth lies in one of 1440 bins. The center
        # bearing is b+f/4; each bin has half width 1/8 degree.
        smallest = None
        for quarter in range(4):
            energy = np.zeros(360, dtype=np.int64)
            for shift in range(-30, 31):
                tick = wake_ppm(radius, abs(8 * shift - 2 * quarter) + 1)
                delta = np.maximum(0, start_power - watts(tick, True))
                by_angle = np.sum(delta * weights, axis=1)
                energy += np.roll(by_angle, -shift)
            lowest = int(np.min(energy))
            smallest = lowest if smallest is None else min(smallest, lowest)
        total += (number - prev) * smallest
        details.append((radius, number, smallest))
        prev = number
    # The products above are 1e-8 probability ticks times watts.
    return F(8760 * total, 10**14), details


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("strip", type=Path)
    p.add_argument("--output", type=Path)
    a = p.parse_args()
    polygons, rose = read_inputs(a.inputs)
    ranks = np.array(json.loads(a.strip.read_bytes())["deficits_ppm"])
    radii = range(800, 8001, 50)
    counts = pack_counts(polygons, radii)
    affected = counts[radii.index(1500)]
    seven_bin_ppm = wake_ppm(1500, 28)
    assert affected >= 42 and seven_bin_ppm >= 120000
    extra, details = energy_floor(rose, ranks, radii, counts)
    gross, cap = score(rose, ranks)
    print(
        "Extra loss",
        float(extra),
        "MWh/y; total unavoidable",
        float(gross - cap + extra),
        "MWh/y; cap",
        float(cap - extra),
        "MWh/y",
    )
    if a.output:
        a.output.write_text(
            json.dumps(
                dict(
                    gross=str(gross),
                    strip_upper=str(cap),
                    extra=str(extra),
                    combined_upper=str(cap - extra),
                    combined_loss=str(gross - cap + extra),
                    receivers_with_seven_bins=affected,
                    seven_bin_deficit_ppm=seven_bin_ppm,
                    radii_counts_watt_ticks=details,
                ),
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
