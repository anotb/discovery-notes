"""Independent strip-cover upper bound for the IEA Task 37 CS4 energy benchmark."""

from argparse import ArgumentParser
from decimal import Decimal, getcontext
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, fmpq, ctx
from numba import njit
import numpy as np
import yaml

ctx.prec = 128
getcontext().prec = 90
N = 81
LEVELS = np.arange(1, 101, dtype=np.int64) * 1500
MM = 1000
NEAR = 396
FILES = {
    "iea37-boundary-cs4.yaml": "3e7cbe4701395feadb0d03538403168606ffb0077ae905c195c79e5ba7d2b038",
    "iea37-windrose-cs4.yaml": "5dd4a697dcf6ad49699c9054e06614b73292e48a89d33678501a3dad305879bb",
    "iea37-10mw.yaml": "3ff132ad619f5b978718ec203b88f5850b86bb17d879f381e757a54d391568b9",
}


def read_inputs(folder):
    data = {}
    for name, digest in FILES.items():
        content = (folder / name).read_bytes().replace(b"\r\n", b"\n")
        assert sha256(content).hexdigest() == digest
        data[name] = yaml.load(content, Loader=yaml.BaseLoader)
    turbine = data["iea37-10mw.yaml"]["definitions"]
    assert Decimal(turbine["wind_turbine"]["rated_power"]["maximum"]) == 10000000
    assert Decimal(turbine["rotor"]["diameter"]["default"]) == 198
    ops = turbine["operating_mode"]
    assert [
        Decimal(ops[n]["default"])
        for n in ["cut_in_wind_speed", "rated_wind_speed", "cut_out_wind_speed"]
    ] == [4, 11, 25]
    return data["iea37-boundary-cs4.yaml"]["boundaries"], data[
        "iea37-windrose-cs4.yaml"
    ]["definitions"]["wind_inflow"]["properties"]


def ball(x):
    q = Fraction(x)
    return arb(fmpq(q.numerator, q.denominator))


def wind_edges(polygons, angle):
    # Meteorological bearing: downwind = (-sin(b),-cos(b)),
    # crosswind = (cos(b),-sin(b)). All edge endpoints on an integer mm grid
    # with <1 mm enclosure in each coordinate.
    rad = arb.pi() * angle / 180
    sn, cs = rad.sin_cos()
    edges = []
    min_y, max_y = 10**9, -(10**9)
    for k, poly in enumerate(polygons.values()):
        vertices = []
        for xs, ys in poly:
            x, y = ball(xs), ball(ys)
            xx, yy = -sn * x - cs * y, cs * x - sn * y
            xp, yp = round(float(xx * MM)), round(float(yy * MM))
            assert abs(xx * MM - xp) < 1 and abs(yy * MM - yp) < 1
            snapped = round(float(yy))
            assert abs(yy - snapped) < 1
            min_y, max_y = min(min_y, snapped - 1), max(max_y, snapped + 1)
            vertices.append((xp, yp))
        for (x, y), (u, v) in zip(vertices, vertices[1:] + vertices[:1]):
            edges.append((k, x, y, u, v) if y <= v else (k, u, v, x, y))
    return np.array(edges, dtype=np.int64), min_y, max_y


def kernel_table():
    # A finer 5 metre grid than used in the reference, with the amplitude
    # computed as t/(1+sqrt(1-t)) to avoid subtracting near-one numbers.
    bounds = np.empty((16, 801), dtype=np.int64)
    bounds[0, :] = 0
    for h in range(1, 16):
        dy = h * 25
        xmin = arb(NEAR**2 - dy**2).sqrt()
        q = 1000000
        bounds[h, 0] = q
        for L in range(5, 20001, 5):
            if not xmin > L:
                x0 = max(xmin, arb(L - 5))
                siglow = arb(198) / arb(8).sqrt() + x0 * ball("0.0324555")
                sighigh = arb(198) / arb(8).sqrt() + L * ball("0.0324555")
                t = 4356 / sighigh**2
                w = (t / (1 + (1 - t).sqrt())) * (-((arb(dy) / siglow) ** 2) / 2).exp()
                tick = int(float(w) * 1000000)
                if not arb(tick) < 1000000 * w:
                    tick -= 1
                assert tick >= 0 and arb(tick) < 1000000 * w
                q = min(q, tick)
            if L % 25 == 0:
                bounds[h, L // 25] = q
    return bounds


@njit
def capacities(wakes):
    # For downstream rank j=0,..., >=w*sqrt(j). For deficits strictly
    # below level t, at most ceil(t*t/(w*w)) may occupy each box.
    costs = np.full((16, 801, len(LEVELS)), N, dtype=np.uint8)
    for h in range(1, 16):
        for width in range(801):
            for m in range(1, N):
                w = wakes[h, (width + m - 1) // m]
                if w == 0:
                    continue
                for k, t in enumerate(LEVELS):
                    cap = m * (1 + (t * t - 1) // (w * w))
                    if cap < costs[h, width, k]:
                        costs[h, width, k] = cap
    return costs


@njit
def spans(edges, bottom, top):
    # A point on the original segment is within 1 mm of the same affine
    # fraction of the snapped segment. Clip the latter to the expanded band;
    # x extrema of a polygon's intersection with a band occur on its edges.
    l = np.full(5, 10**9, dtype=np.int64)
    r = np.full(5, -(10**9), dtype=np.int64)
    bot, hi = bottom * MM - 1, top * MM + 1
    for k, x, y, u, v in edges:
        lo_y, hi_y = max(y, bot), min(v, hi)
        if lo_y > hi_y:
            continue
        if y == v:
            left, right = min(x, u), max(x, u)
        else:
            den = v - y
            a = x * den + (u - x) * (lo_y - y)
            b = x * den + (u - x) * (hi_y - y)
            left, right = min(a, b) // den, -((-max(a, b)) // den)
        l[k] = min(l[k], left - 1)
        r[k] = max(r[k], right + 1)
    return l, r


@njit
def counts(edges, low, high, box):
    nstep = (high - low + 24) // 25
    # Work backwards in crosswind, then backwards through each sorted list of
    # parcel spans. Overlapping covers are allowed, since capacities add.
    best = np.full((nstep + 1, len(LEVELS)), N, dtype=np.int64)
    best[-1, :] = 0
    for j in range(nstep - 1, -1, -1):
        for h in range(1, min(15, nstep - j) + 1):
            l, r = spans(edges, low + 25 * j, low + 25 * (j + h))
            order = np.argsort(l)
            n = np.count_nonzero(l <= r)
            local = np.full((n + 1, len(LEVELS)), N, dtype=np.int64)
            local[n, :] = 0
            for a in range(n - 1, -1, -1):
                xmax = -(10**9)
                for b in range(a, n):
                    xmax = max(xmax, r[order[b]])
                    width = (xmax - l[order[a]] + 25 * MM - 1) // (25 * MM)
                    assert 0 <= width <= 800
                    for k in range(len(LEVELS)):
                        local[a, k] = min(
                            local[a, k], int(box[h, width, k]) + local[b + 1, k]
                        )
            for k in range(len(LEVELS)):
                best[j, k] = min(best[j, k], local[0, k] + best[j + h, k])
    return best[0, :]


def score(rose, ranks):
    # Rational upper bound for turbine MW expressed as numerator / (7e8)^3.
    # Every wind speed has <=2 decimals. The deficit denominator is 1e6.
    bins = rose["direction"]["bins"]
    assert list(map(Decimal, bins)) == list(range(360))
    speeds = [Fraction(s) for s in rose["speed"]["bins"]]
    assert all(0 < s < 25 and (100 * s).denominator == 1 for s in speeds)
    nums = [int(100 * s) for s in speeds]
    denominator = (7 * 10**8) ** 3
    cache = {}

    def row(upper):
        if upper not in cache:
            cache[upper] = [
                10 * min(7 * 10**8, max(0, v * (10**6 - upper) - 4 * 10**8)) ** 3
                for v in nums
            ]
        return cache[upper]

    # Convert published probabilities to integer numerators with exact common units.
    directions = list(map(Fraction, rose["direction"]["frequency"]))
    speed_probs = [[Fraction(s) for s in a] for a in rose["speed"]["frequency"]]
    assert len(directions) == len(speed_probs) == 360 and all(
        w >= 0 for w in directions
    )
    assert all(len(a) == len(nums) and min(a) >= 0 for a in speed_probs)
    from math import lcm

    den_dir = lcm(*(q.denominator for q in directions))
    den_prob = lcm(*(q.denominator for a in speed_probs for q in a))
    total = 0
    gross = 0
    for a, (dr, sp) in enumerate(zip(directions, speed_probs)):
        f = [int(q * den_prob) for q in sp]
        w = int(dr * den_dir)
        for value, mult in zip(*np.unique(ranks[a % 180], return_counts=True)):
            total += int(mult) * w * sum(y * g for y, g in zip(row(int(value)), f))
        gross += N * w * sum(y * g for y, g in zip(row(0), f))
    return tuple(
        Fraction(x * 8760, denominator * den_dir * den_prob) for x in (gross, total)
    )


def compare_layouts(folder, ranks):
    layouts = {
        "DEBO": yaml.safe_load((folder / "debo.yaml").read_bytes())["definitions"][
            "position"
        ]["items"],
        "reoptimized": json.loads((folder / "earlier-coordinates.json").read_bytes()),
    }
    margins = {}
    for name, pts in layouts.items():
        xy = np.asarray(pts)
        assert xy.shape == (N, 2)
        x, y = xy.T
        margin = np.inf
        for bearing in range(360):
            b = np.deg2rad(bearing)
            downwind, crosswind = (
                -(x * np.sin(b) + y * np.cos(b)),
                x * np.cos(b) - y * np.sin(b),
            )
            dx = downwind[:, None] - downwind[None, :]
            dy = crosswind[:, None] - crosswind[None, :]
            sig = 198 / np.sqrt(8) + 0.0324555 * np.maximum(0.0, dx)
            w = np.where(
                dx > 0,
                (1 - np.sqrt(1 - (66 / sig) ** 2)) * np.exp(-0.5 * (dy / sig) ** 2),
                0.0,
            )
            losses = np.sort(np.sqrt(np.sum(w**2, axis=1)))
            lower = ranks[bearing % 180] / 1e6
            assert np.all(losses >= lower)
            use = lower > 0
            if np.any(use):
                margin = min(margin, float(np.min(losses[use] - lower[use])))
        margins[name] = margin
    print(
        "Smallest deficits above positive rank bounds in the two layout controls:",
        margins,
    )
    return margins


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("--compare", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    polygons, rose = read_inputs(args.inputs)
    box = capacities(kernel_table())
    rows = []
    for a in range(180):
        ed, lo, hi = wind_edges(polygons, a)
        cap = counts(ed, lo, hi, box)
        assert np.all(cap[:-1] <= cap[1:])
        rows.append([max([0] + LEVELS[cap <= i].tolist()) for i in range(N)])
    ranks = np.array(rows)
    gross, upper = score(rose, ranks)
    print(
        f"Gross {float(gross):.9f}; cap {float(upper):.9f}; unavoidable {float(gross - upper):.9f} MWh/y"
    )
    out = dict(
        gross=str(gross), upper=str(upper), loss=str(gross - upper), deficits_ppm=rows
    )
    out["two_layout_controls"] = compare_layouts(args.inputs, ranks)
    if args.compare:
        prior = np.array(json.loads(args.compare.read_bytes())["deficits_ppm"])
        assert prior.shape == ranks.shape and np.all(ranks >= prior)
        g, cap = score(rose, prior)
        assert g == gross
        out["compared_upper"] = str(cap)
        print("All 14,580 rank bounds independently met; reference cap", float(cap))
    if args.output:
        args.output.write_text(json.dumps(out) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    main()
