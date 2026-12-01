# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.9.0", "PyYAML==6.0.3"]
# ///
"""Independently prove one difficult closed bearing interval with direct Arb, without pruning."""

import argparse
from fractions import Fraction as F
from time import perf_counter
from flint import ctx
from direct import control, decimal, measure


def cover(a, b, target):
    ctx.prec = 112
    ctx.threads = 1
    layouts, speeds, laws = control()
    bits = [(a, b, 0)]
    leaves = 0
    lower = None
    start = perf_counter()
    while bits:
        left, right, depth = bits.pop()
        mid = (left + right) / 2
        (val,) = measure(mid, (right - left) / 2, layouts[:2], speeds, laws)
        if val > decimal(target):
            bound = val.lower()
            lower = bound if lower is None or bound < lower else lower
            leaves += 1
            if leaves % 1000 == 0:
                print(
                    "leaves",
                    leaves,
                    "last_rational",
                    right,
                    "seconds",
                    round(perf_counter() - start, 1),
                    flush=True,
                )
        else:
            assert depth < 25, (left, right, val)
            bits.extend(((mid, right, depth + 1), (left, mid, depth + 1)))
    print(
        "FULL_COVER",
        a,
        b,
        "leaves",
        leaves,
        "conditional_MWh_lower",
        lower,
        "seconds",
        round(perf_counter() - start, 1),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("a", nargs="?", default="266.20")
    p.add_argument("b", nargs="?", default="266.21")
    p.add_argument("--target", default="7")
    a = p.parse_args()
    cover(F(a.a), F(a.b), F(a.target))
