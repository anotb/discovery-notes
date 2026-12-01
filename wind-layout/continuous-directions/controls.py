# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.9.0", "PyYAML==6.0.3"]
# ///
"""Independent direct Arb controls for a narrow bearing interval and exact upwind ties."""

import json
import math
from flint import arb, fmpq
from prepare import HERE, ROOT, ARCHIVE, load, q


def data(previous=False):
    x = (
        load(
            ARCHIVE / "earlier-coordinates.json",
            "2b7db095169e3bfce44381c1af987c5ba8575deadb83f5999773a7a951472255",
            "json",
        )
        if previous
        else load(
            ROOT / "coordinates.json",
            "6ee01842d51ebeaab3ad8de593e32059badb8ced2a506063f7d4a91210f9f6c7",
            "json",
        )
    )
    y = load(
        ARCHIVE / "debo.yaml",
        "fab704ba71aedebc79f91e5341cada67ef3fd4bff7a0ebea04c8ed47846d3c99",
        "yaml",
    )["definitions"]["position"]["items"]
    w = load(
        ARCHIVE / "iea37-windrose-cs4.yaml",
        "5dd4a697dcf6ad49699c9054e06614b73292e48a89d33678501a3dad305879bb",
        "yaml",
    )["definitions"]["wind_inflow"]["properties"]["speed"]
    pairs = []
    for xy in [x, y]:
        rr = [(q(a), q(b)) for a, b in xy]
        pairs.append(
            [
                (i, j, a - c, b - d)
                for i, (a, b) in enumerate(rr)
                for j, (c, d) in enumerate(rr[:i])
            ]
        )
    return (
        pairs,
        [arb(q(z)) for z in w["bins"]],
        [[arb(q(z)) for z in r] for r in w["frequency"]],
    )


def direct(pairset, speeds, cos, sin, scale):
    loss2 = [arb(0)] * 81
    zero = arb(0)
    one = arb(1)
    for i, j, dx, dy in pairset:
        # For an exact upstream tie, cos and sin are rational before normalization.
        u = (dx * cos + dy * sin) * scale
        if u.is_zero():
            continue
        cross = (dy * cos - dx * sin) * scale
        width = arb(198) / arb(8).sqrt() + arb(q(".0324555")) * abs(u)
        m = (one - (one - arb(4356) / width**2).sqrt()) ** 2 * (
            -((cross / width) ** 2)
        ).exp()
        if u > 0:
            loss2[i] += m
        elif u < 0:
            loss2[j] += m
        else:
            loss2[i] += m.union(zero)
            loss2[j] += m.union(zero)
    speed_factor = [one - x.nonnegative_part().sqrt() for x in loss2]
    powers = [
        87600
        * sum(((((v * x - 4) / 7).max(zero).min(one)) ** 3 for x in speed_factor), zero)
        for v in speeds
    ]
    return powers, speed_factor


def bounds(x, scale=10**9):
    a = x * scale
    return [int(a.lower().floor().unique_fmpz()), int(a.upper().ceil().unique_fmpz())]


def evaluate(bearing, cos, sin, length, pairs, speeds, weights):
    k = int(float(bearing))
    fr = bearing - k
    p0, s0 = direct(pairs[0], speeds, cos, sin, length)
    p1, s1 = direct(pairs[1], speeds, cos, sin, length)
    v = [a - b for a, b in zip(p0, p1)]
    gains = [sum(a * b for a, b in zip(v, weights[i])) for i in [k, (k + 1) % 360]]
    g = (1 - fr) * gains[0] + fr * gains[1]
    return {
        "bearing_deg": bounds(bearing),
        "unmixed_raw": [bounds(x) for x in gains],
        "linear_mix_raw": bounds(g),
    }, (s0, s1)


def main():
    pair, speed, probs = data()
    samples = {}
    factors = {}
    for b in (
        "266.204",
        "266.20463",
        "266.204638",
        "266.20464",
        "266.20465",
        "266.2045",
        "359.9999999",
    ):
        t = q(b)
        sin, cos = arb.sin_cos_pi_fmpq((270 - t) / 180)
        samples[b], factors[b] = evaluate(arb(t), cos, sin, arb(1), pair, speed, probs)
    cross = []
    for j, layout in enumerate(["candidate", "debo"]):
        for i, (a, b) in enumerate(
            zip(factors["266.20463"][j], factors["266.20465"][j])
        ):
            for k, v in enumerate(speed):
                if (a * v - 11) * (b * v - 11) < 0:
                    cross.append(
                        {
                            "layout": layout,
                            "turbine_1based": i + 1,
                            "freestream_mps": str(float(v)),
                            "threshold": 11,
                        }
                    )
    # Closed angular interval straddling the observed nonsmooth local minimum.
    t = arb(q("266.20464"), q("0.00001"))
    a = arb.pi() * (270 - t) / 180
    sin, cos = a.sin_cos()
    samples["small interval across 266.20464"], _ = evaluate(
        t, cos, sin, arb(1), pair, speed, probs
    )
    assert samples["266.204638"]["linear_mix_raw"][1] < 7190000000
    ties = []
    for layout, edges in enumerate(pair):

        def angular(e):
            dx, dy = e[2:]
            return (270 - math.degrees(math.atan2(-float(dx), float(dy)))) % 180 + 180

        i, j, dx, dy = min(edges, key=lambda e: abs(angular(e) - 266.204))
        c, s = dy, -dx
        if s < 0:
            c, s = -c, -s
        t = 270 - arb.atan2(arb(s), arb(c)) * 180 / arb.pi()
        assert 260 < t < 270 and dx * c + dy * s == 0
        result, _ = evaluate(t, c, s, 1 / arb(c * c + s * s).sqrt(), pair, speed, probs)
        ties.append(
            dict(
                layout=["candidate", "debo"][layout],
                turbines_1based=[i + 1, j + 1],
                **result,
            )
        )
    old, speed, probs = data(True)
    failures = {}
    for val in ["157.96", "157.97"]:
        t = q(val)
        s, c = arb.sin_cos_pi_fmpq((270 - t) / 180)
        row, _ = evaluate(arb(t), c, s, arb(1), old, speed, probs)
        assert row["linear_mix_raw"][1] < 0
        failures[val] = row["linear_mix_raw"]
    result = {
        "scale": 10**9,
        "point_and_interval_controls": samples,
        "crossings_between_266.20463_and_266.20465": cross,
        "exact_upstream_ties": ties,
        "older_layout_negative_points": failures,
    }
    return result


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
