# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.9.0", "PyYAML==6.0.3"]
# ///
from fractions import Fraction as F
import math
import struct
import argparse
from flint import arb, ctx
from pathlib import Path
from direct import OLD, REF, NEW, decimal, read


def rational_rows(rows):
    return [tuple(map(F, row)) for row in rows]


def interval(x):
    a = decimal(x)
    lo = math.nextafter(float(a.lower()), -math.inf)
    hi = math.nextafter(float(a.upper()), math.inf)
    assert arb(lo) <= a and a <= arb(hi)
    return " ".join(
        str(struct.unpack(">Q", struct.pack(">d", value))[0]) for value in (lo, hi)
    )


if __name__ == "__main__":
    ctx.prec = 160
    ref = rational_rows(
        read(REF, "fab704ba71aedebc79f91e5341cada67ef3fd4bff7a0ebea04c8ed47846d3c99")[
            "definitions"
        ]["position"]["items"]
    )
    old = rational_rows(
        read(OLD, "2b7db095169e3bfce44381c1af987c5ba8575deadb83f5999773a7a951472255")
    )
    new = rational_rows(
        read(NEW, "6ee01842d51ebeaab3ad8de593e32059badb8ced2a506063f7d4a91210f9f6c7")
    )
    parser = argparse.ArgumentParser()
    parser.add_argument("new_input", type=Path)
    parser.add_argument("old_output", type=Path)
    args = parser.parse_args()
    source = args.new_input.read_text().splitlines()

    def trailing(cand):
        rows = []
        for i, (x, y) in enumerate(ref):
            for j, (a, b) in enumerate(ref[:i]):
                dx, dy = x - a, y - b
                ox, oy = cand[i]
                px, py = cand[j]
                rows.append(
                    " ".join(map(interval, (dx, dy, ox - px - dx, oy - py - dy)))
                )
        return rows

    assert len(source) == 1 + 360 + 161 + 20 + 360 + 3240 and source[
        -3240:
    ] == trailing(new)
    args.old_output.write_text(
        "\n".join(source[:-3240] + trailing(old)) + "\n", encoding="ascii"
    )
