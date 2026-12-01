# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.9.0", "PyYAML==6.0.3"]
# ///
"""Direct 160-bit interval measurements over closed arcs, independent of the homotopy bound."""

import argparse
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import time

import yaml
from flint import arb, fmpq, ctx

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
REF = BASE / "inputs/debo.yaml"
ROSE = BASE / "inputs/iea37-windrose-cs4.yaml"
NEW = BASE / "coordinates.json"
OLD = BASE / "inputs/earlier-coordinates.json"


def decimal(x):
    x = F(x)
    return arb(fmpq(x.numerator, x.denominator))


def read(path, sha):
    s = path.read_bytes().replace(b"\r\n", b"\n")
    assert hashlib.sha256(s).hexdigest() == sha
    if path.suffix == ".json":
        return json.loads(s, parse_float=F)
    return yaml.load(s, Loader=yaml.BaseLoader)


def edges(rows):
    coords = [tuple(map(F, row)) for row in rows]
    return [
        (i, j, decimal(x - a), decimal(y - b))
        for i, (x, y) in enumerate(coords)
        for j, (a, b) in enumerate(coords[:i])
    ]


def control():
    ref = read(REF, "fab704ba71aedebc79f91e5341cada67ef3fd4bff7a0ebea04c8ed47846d3c99")
    new = read(NEW, "6ee01842d51ebeaab3ad8de593e32059badb8ced2a506063f7d4a91210f9f6c7")
    old = read(OLD, "2b7db095169e3bfce44381c1af987c5ba8575deadb83f5999773a7a951472255")
    rose = read(
        ROSE, "5dd4a697dcf6ad49699c9054e06614b73292e48a89d33678501a3dad305879bb"
    )
    a = rose["definitions"]["wind_inflow"]["properties"]
    assert list(map(F, a["direction"]["bins"])) == list(range(360))
    speeds = list(map(decimal, a["speed"]["bins"]))
    assert max(speeds) < 25
    return (
        [edges(ref["definitions"]["position"]["items"]), edges(new), edges(old)],
        speeds,
        [list(map(decimal, row)) for row in a["speed"]["frequency"]],
    )


def model(pairs, s, c, speeds):
    loss = [arb(0) for _ in range(81)]
    diam = arb(198)
    s0 = diam / arb(8).sqrt()
    k = decimal(".0324555")
    ct = arb(8) / 9
    for i, j, x, y in pairs:
        down = x * c + y * s
        if down.is_zero():
            continue
        cross = y * c - x * s
        sigma = s0 + k * abs(down)
        radical = (1 - ct / (8 * (sigma / diam) ** 2)).sqrt()
        # Compute each wake amplitude directly, including its exp(-v²/2σ²).
        amp = (1 - radical) * (-((cross / sigma) ** 2) / 2).exp()
        mass = (amp**2).nonnegative_part()
        if down > 0:
            loss[i] += mass
        elif down < 0:
            loss[j] += mass
        else:
            undecided = arb(0).union(mass)
            loss[i] += undecided
            loss[j] += undecided
    factors = [1 - z.nonnegative_part().sqrt() for z in loss]
    return [
        sum((((v * f - 4) / 7).max(0).min(1) ** 3 for f in factors), arb(0)) * 87600
        for v in speeds
    ]


def measure(t, r, layouts, speeds, rows):
    lo, hi = t - r, t + r
    sector = int(lo // 1)
    assert 0 <= sector <= 359 and hi <= sector + 1
    theta = decimal(lo).union(decimal(hi))
    s, c = ((270 - theta) * arb.pi() / 180).sin_cos()
    law0, law1 = rows[sector], rows[(sector + 1) % 360]
    alpha = theta - sector
    law = [(1 - alpha) * p + alpha * q for p, q in zip(law0, law1)]
    reference = model(layouts[0], s, c, speeds)
    result = []
    for layout in layouts[1:]:
        other = model(layout, s, c, speeds)
        diff = [a - b for a, b in zip(other, reference)]
        bounds = sum((v * w for v, w in zip(diff, law)), arb(0)) / sum(law)
        result.append(bounds)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--r", default="1/16777216")
    p.add_argument(
        "centers", nargs="*", default=["157.96", "157.97", "266.204", "359.75", "0.25"]
    )
    args = p.parse_args()
    ctx.prec = 160
    ctx.threads = 1
    inputs = control()
    for center in map(F, args.centers):
        new, old = measure(center, F(args.r), *inputs)

        def bounds(z):
            return [
                int((z * 10**9).lower().floor().unique_fmpz()),
                int((z * 10**9).upper().ceil().unique_fmpz()),
            ]

        print(
            "center",
            str(center),
            "halfwidth_deg",
            args.r,
            "new/old normalized nanomegawatt-hours",
            bounds(new),
            bounds(old),
            flush=True,
        )
        assert new > 7
        if center in [F("157.96"), F("157.97")]:
            assert old < 0
