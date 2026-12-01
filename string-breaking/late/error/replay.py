# /// script
# requires-python = ">=3.13,<3.14"
# dependencies = ["numpy==2.5.2", "scipy==1.18.1"]
# ///
"""Dense controls and an optional repeat of the late-time error calculation."""

import argparse
import json
from pathlib import Path

from effect import Effect, sandwich
from hybrid import run as hybrid, State
from witness import run as witness
import numpy as np


def dense_control():
    target = [1, 4]
    gates = [
        ("X", (0, 2, 4), 0.19),
        ("X", (1, 2), -0.11),
        ("Z", (0,), -0.27),
        ("Z", (1, 3, 4), 0.35),
        ("X", (1, 3), 0.16),
        ("X", (0, 1, 2, 4), -0.07),
    ]
    effect = Effect(target, 96, 1e-15)
    for k, q, theta in reversed(gates):
        effect.gate(q, -theta, k, "L")
        effect.gate(q, theta, k, "R")
    vectors = []
    states = []
    for bit, sig in [(1, 0.31), (5, -0.52)]:
        bits = [bool((bit >> (4 - i)) & 1) if i < 5 else False for i in range(49)]
        st = State(bits, 8, 1e-15)
        st.gate((0, 2), sig, "X")
        st.gate((1, 3, 4), -0.21 * sig, "Z")
        v = st.a[0][0]
        for t in st.a[1:5]:
            v = np.tensordot(v, t, axes=1)
        v = v.reshape(32)
        for k, q, theta in gates:
            mask = sum(1 << (4 - j) for j in q)
            if k == "X":
                acted = v[np.arange(32) ^ mask]
            else:
                acted = v * np.array(
                    [(-1) ** ((j & mask).bit_count()) for j in range(32)]
                )
            v = np.cos(theta) * v + 1j * np.sin(theta) * acted
        for j in range(32):
            if any(not (j >> (4 - i) & 1) for i in target):
                v[j] = 0
        vectors.append(v)
        states.append(st)
    assert abs(sandwich(states[0], effect, states[1]) - np.vdot(*vectors)) < 2e-12


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--run", choices=["control", "six", "eight"], default="control")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    dense_control()
    result = hybrid(2, 32, 32, 3, "order-none", 96, partial=True)
    assert abs(result["base"] - 0.5062672685) < 1e-8
    if args.run == "six":
        result = hybrid(6, 256, 112, 3, "order-none", 96, partial=True)
    if args.run == "eight":
        result = witness(8, 128, 128, 1, "order-none")
    if args.output:
        args.output.write_text(json.dumps(result, indent=2) + "\n")
