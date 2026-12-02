"""Global wake-loss bounds on CS4 from a cover of every permitted site."""

from pathlib import Path
from argparse import ArgumentParser
from hashlib import sha256
import json
import numpy as np
from numba import njit
from flint import arb, fmpq, ctx
import yaml

ctx.prec = 100
D = Path(__file__).resolve().parent
inputs = D.parent / "continuous-directions/inputs"
HASHES = {
    "iea37-boundary-cs4.yaml": "3e7cbe4701395feadb0d03538403168606ffb0077ae905c195c79e5ba7d2b038",
    "iea37-windrose-cs4.yaml": "5dd4a697dcf6ad49699c9054e06614b73292e48a89d33678501a3dad305879bb",
    "iea37-10mw.yaml": "3ff132ad619f5b978718ec203b88f5850b86bb17d879f381e757a54d391568b9",
}


def file(name):
    data = (inputs / name).read_bytes().replace(b"\r\n", b"\n")
    assert sha256(data).hexdigest() == HASHES[name]
    return yaml.load(data, Loader=yaml.BaseLoader)


def rat(x):
    from fractions import Fraction

    f = Fraction(str(x))
    return arb(fmpq(f.numerator, f.denominator))


def polygons():
    return [
        [(rat(x), rat(y)) for x, y in p]
        for p in file("iea37-boundary-cs4.yaml")["boundaries"].values()
    ]


def vertices(ang, polys):
    s, c = arb.sin_cos_pi_fmpq(fmpq(270 - ang, 180))
    xy = np.zeros((len(polys), max(map(len, polys)), 2), dtype=np.int64)
    for i, poly in enumerate(polys):
        for j, (x, y) in enumerate(poly):
            for axis, z in enumerate((c * x + s * y, -s * x + c * y)):
                a = round(float(z))
                assert abs(z - a) < 1
                xy[i, j, axis] = a
    return xy


# Heights in multiples of 25m. Every downwind span is rounded up to 25m.
STEP = 25
HMAX = 15
T = np.arange(1, 101, dtype=np.int64) * 1500


def kernels():
    bound = np.zeros((HMAX + 1, 801), dtype=np.int64)
    for hi in range(1, HMAX + 1):
        h = STEP * hi
        xmin = (arb(396**2 - h**2)).sqrt()
        amplitude = 1000000
        for i in range(801):
            L = STEP * i
            if xmin > L:
                bound[hi, i] = 1000000
                continue
            lo = max(arb(max(0, L - STEP)), xmin)
            s0 = arb(198) / arb(8).sqrt() + rat(".0324555") * lo
            s1 = arb(198) / arb(8).sqrt() + rat(".0324555") * L
            w = (1 - (1 - (66 / s1) ** 2).sqrt()) * (-arb(h * h) / (2 * s0 * s0)).exp()
            b = int(float(w) * 1000000) - 1
            assert b >= 0 and arb(b) / 1000000 < w
            amplitude = min(amplitude, b)
            bound[hi, i] = amplitude
    return bound


@njit
def subset_costs(bounds):
    result = np.zeros((HMAX + 1, 801, len(T)), dtype=np.int64)
    for h in range(1, HMAX + 1):
        for l in range(801):
            for ti, t in enumerate(T):
                best = 81
                for m in range(1, 82):
                    if m >= best:
                        break
                    radius = (l + m - 1) // m
                    a = bounds[h, radius]
                    if a == 0:
                        continue
                    # Strictly below t. Slot k is admitted only if (k-1)*a^2 < t^2.
                    cost = m * ((t * t + a * a - 1) // (a * a))
                    if cost < best:
                        best = cost
                result[h, l, ti] = best
    return result


@njit
def enclosing_box(p, n, bottom, top):
    low = 100000
    high = -100000
    # A rounded true vertex differs from its approximation by <1m per coordinate.
    for j in range(n):
        x, y = p[j]
        u, v = p[(j + 1) % n]
        if bottom - 1 <= y <= top + 1:
            low = min(low, x - 1)
            high = max(high, x + 1)
        if y == v:
            continue
        if y > v:
            x, u = u, x
            y, v = v, y
        for b in (bottom - 1, top + 1):
            if y <= b <= v:
                numer = x * (v - y) + (b - y) * (u - x)
                den = v - y
                low = min(low, numer // den - 1)
                high = max(high, -((-numer) // den) + 1)
    return low, high


@njit
def cover(xy, ns, cost):
    lo = 100000
    hi = -100000
    for i, n in enumerate(ns):
        lo = min(lo, np.min(xy[i, :n, 1]) - 1)
        hi = max(hi, np.max(xy[i, :n, 1]) + 1)
    steps = (hi - lo + STEP - 1) // STEP
    dp = np.full((steps + 1, len(T)), 81, dtype=np.int64)
    dp[0, :] = 0
    for k in range(steps):
        for h in range(1, min(HMAX, steps - k) + 1):
            ends = np.empty((len(ns), 2), dtype=np.int64)
            count = 0
            for i, n in enumerate(ns):
                l, r = enclosing_box(xy[i], n, lo + k * STEP, lo + (k + h) * STEP)
                if l <= r:
                    j = count
                    while j > 0 and ends[j - 1, 0] > l:
                        ends[j, :] = ends[j - 1, :]
                        j -= 1
                    ends[j, 0] = l
                    ends[j, 1] = r
                    count += 1
            # Cover contiguous groups of projected parcel intervals with rectangles.
            sub = np.full((count + 1, len(T)), 81, dtype=np.int64)
            sub[0, :] = 0
            for a in range(count):
                right = ends[a, 0]
                for b in range(a, count):
                    right = max(right, ends[b, 1])
                    width = (right - ends[a, 0] + STEP - 1) // STEP
                    assert 0 <= width < 801
                    for ti in range(len(T)):
                        sub[b + 1, ti] = min(
                            sub[b + 1, ti], sub[a, ti] + cost[h, width, ti]
                        )
            for ti in range(len(T)):
                dp[k + h, ti] = min(dp[k + h, ti], dp[k, ti] + sub[count, ti])
    return dp[-1, :]


def power(v):
    if v <= 4:
        return arb(0)
    if v >= 11:
        return arb(10)
    return 10 * ((v - 4) / 7) ** 3


def score(ranks):
    rose = file("iea37-windrose-cs4.yaml")["definitions"]["wind_inflow"]["properties"]
    speed = list(map(rat, rose["speed"]["bins"]))
    assert all(v > 0 and v < 25 for v in speed)
    pf = list(map(rat, rose["direction"]["frequency"]))
    assert all(f >= 0 for f in pf)
    weights = [[rat(f) for f in row] for row in rose["speed"]["frequency"]]
    assert all(f >= 0 for row in weights for f in row)
    pw = {
        (v, i): power(s * (1 - arb(fmpq(v, 1000000))))
        for v in set(ranks.ravel().tolist() + [0])
        for i, s in enumerate(speed)
    }
    gross = arb(0)
    cap = arb(0)
    for a in range(360):
        vals, counts = np.unique(ranks[a % 180], return_counts=True)
        for i, f in enumerate(weights[a]):
            factor = 8760 * pf[a] * f
            gross += factor * 81 * pw[0, i]
            cap += factor * sum(int(c) * pw[int(v), i] for v, c in zip(vals, counts))
    return gross, cap


def main():
    global inputs
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=inputs)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    inputs = args.inputs
    turbine = file("iea37-10mw.yaml")["definitions"]
    assert rat(turbine["rotor"]["diameter"]["default"]) == 198
    assert rat(turbine["wind_turbine"]["rated_power"]["maximum"]) == 10000000
    assert [
        rat(turbine["operating_mode"][k]["default"])
        for k in ("cut_in_wind_speed", "rated_wind_speed", "cut_out_wind_speed")
    ] == [4, 11, 25]
    polys = polygons()
    ns = np.array(list(map(len, polys)))
    cost = subset_costs(kernels())
    bounds = []
    for a in range(180):
        cap = cover(vertices(a, polys), ns, cost)
        ranks = np.max(
            np.where(np.arange(81)[:, None] >= cap[None, :], T[None, :], 0), axis=1
        )
        bounds.append(ranks.tolist())
        if not a % 30:
            print("angles", a, flush=True)
    gross, cap = score(np.array(bounds))
    print(
        "gross",
        gross,
        "upper",
        cap,
        "loss",
        gross - cap,
        "percent",
        100 * (gross - cap) / gross,
        flush=True,
    )
    assert cap < 3404873 and gross - cap > 41662
    frozen = json.loads((D / "strip-ranks.json").read_bytes())
    assert bounds == frozen["deficits_ppm"]
    if args.output:
        args.output.write_text(
            json.dumps(
                dict(
                    gross=str(gross),
                    upper=str(cap),
                    loss=str(gross - cap),
                    percent=str(100 * (gross - cap) / gross),
                    deficits_ppm=bounds,
                )
            )
            + "\n"
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    main()
