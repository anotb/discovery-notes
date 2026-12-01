# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.9.0", "PyYAML==6.0.3"]
# ///
"""Emit outward binary64 bounds for rational model inputs and transcendental constants."""

import hashlib
import json
import math
import struct
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx, fmpq
import yaml

ctx.prec = 128
HERE = Path(__file__).resolve().parent
ROOT = HERE
ARCHIVE = HERE / "inputs"


def load(path, digest, fmt):
    raw = path.read_bytes().replace(b"\r\n", b"\n")
    assert hashlib.sha256(raw).hexdigest() == digest
    return (
        json.loads(raw, parse_float=str)
        if fmt == "json"
        else yaml.load(raw, Loader=yaml.BaseLoader)
    )


def q(x):
    f = Fraction(str(x))
    return fmpq(f.numerator, f.denominator)


def endpoints(x):
    x = arb(x)
    lo = math.nextafter(float(x.lower()), -math.inf)
    hi = math.nextafter(float(x.upper()), math.inf)
    assert arb(lo) <= x and x <= arb(hi)
    return " ".join(str(struct.unpack(">Q", struct.pack(">d", v))[0]) for v in (lo, hi))


def main(destination=None):
    test = load(
        ROOT / "coordinates.json",
        "6ee01842d51ebeaab3ad8de593e32059badb8ced2a506063f7d4a91210f9f6c7",
        "json",
    )
    ref = load(
        ARCHIVE / "debo.yaml",
        "fab704ba71aedebc79f91e5341cada67ef3fd4bff7a0ebea04c8ed47846d3c99",
        "yaml",
    )["definitions"]["position"]["items"]
    rose = load(
        ARCHIVE / "iea37-windrose-cs4.yaml",
        "5dd4a697dcf6ad49699c9054e06614b73292e48a89d33678501a3dad305879bb",
        "yaml",
    )["definitions"]["wind_inflow"]["properties"]
    turb = load(
        ARCHIVE / "iea37-10mw.yaml",
        "3ff132ad619f5b978718ec203b88f5850b86bb17d879f381e757a54d391568b9",
        "yaml",
    )["definitions"]
    assert (
        q(turb["rotor"]["diameter"]["default"]) == 198
        and q(turb["wind_turbine"]["rated_power"]["maximum"]) == 10000000
    )
    assert [
        q(turb["operating_mode"][name]["default"])
        for name in ["cut_in_wind_speed", "rated_wind_speed", "cut_out_wind_speed"]
    ] == [4, 11, 25]
    p = lambda tab: [(q(x), q(y)) for x, y in tab]
    ref = p(ref)
    test = p(test)
    assert len(ref) == len(test) == 81
    assert list(map(q, rose["direction"]["bins"])) == list(range(360))
    speeds = list(map(q, rose["speed"]["bins"]))
    assert len(speeds) == 20 and 0 < min(speeds) <= max(speeds) < 25
    rows = []
    add = lambda *items: rows.append(" ".join(endpoints(x) for x in items))
    add(arb.pi() / 180, arb(198) / arb(8).sqrt(), q(".0324555"))
    for i in range(360):
        add(*arb.sin_cos_pi_fmpq(fmpq(539 - 2 * i, 360)))  # (270-(i+1/2))/180
    for j in range(161):
        add(arb(fmpq(-j, 2)).exp())
    for j in range(20):
        add(speeds[j])
    for row in rose["speed"]["frequency"]:
        freq = list(map(q, row))
        assert len(freq) == 20 and min(freq) >= 0 and sum(freq) > 0
        assert q("0.9999999995") <= sum(freq) <= q("1.0000000005")
        add(*freq)
    for i in range(81):
        for j in range(i):
            x, y = ref[i][0] - ref[j][0], ref[i][1] - ref[j][1]
            add(x, y, test[i][0] - test[j][0] - x, test[i][1] - test[j][1] - y)
    (destination or HERE / "input-bits.txt").write_text(
        "\n".join(rows) + "\n", encoding="ascii"
    )


if __name__ == "__main__":
    main()
