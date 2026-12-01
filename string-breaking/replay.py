# /// script
# requires-python = ">=3.13,<3.14"
# dependencies = ["numpy==2.5.2", "scipy==1.18.1"]
# ///
"""Check both published controls and the four-step estimate in two all-sector encodings."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import sys

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from simulate import State, parse_rotations, run

ROOT = Path(__file__).resolve().parent
SHA256 = "0527cb5090dd5420a6169f0fc7b34394f0aac0c7aac686534ba9847ad7538541"


def exact_one_step(data):
    """Expand the nine commuting projectors into 512 Z strings."""
    from math import cos, prod
    from fractions import Fraction

    dt = float(Fraction(data["params"]["dt"]))
    gates = [
        (sum(1 << i for i in support), angle * dt)
        for support, angle in parse_rotations(data)["X"]
    ]
    total = 0.0
    for subset in range(1 << 9):
        z = sum(1 << q for i, q in enumerate(data["string_qubits"]) if subset >> i & 1)
        active = [(g, angle) for g, angle in gates if (g & z).bit_count() % 2]
        # Each nonempty product of these X strings flips at least one physical bit.
        pivots = {}
        for g, _ in active:
            while g and g.bit_length() in pivots:
                g ^= pivots[g.bit_length()]
            if not g:
                raise ValueError("nontrivial identity term in one-step expansion")
            pivots[g.bit_length()] = g
        total += prod(cos(2 * angle) for _, angle in active)
    return total / (1 << 9)


def dense_control():
    """Exercise nonadjacent strings, the canonical gauge and the parity projector at full rank."""
    bits = [1, 0, 1, 1, 0]
    state = State(bits, 32, 1e-14)
    vector = np.zeros(32, dtype=complex)
    vector[sum(b << i for i, b in enumerate(bits))] = 1
    for sites, angle, kind in [
        ((1, 4), -0.21, "X"),
        ((0, 2, 4), 0.4, "Z"),
        ((1,), 0.12, "X"),
        ((2, 3, 4), 0.67, "X"),
        ((0, 3), 0.27, "Z"),
        ((0, 2), 0.47, "X"),
    ]:
        state.gate(sites, angle, kind)
        mask = sum(1 << i for i in sites)
        if kind == "X":
            operated = vector[np.arange(32) ^ mask]
        else:
            operated = vector * np.array(
                [(-1) ** ((i & mask).bit_count()) for i in range(32)]
            )
        vector = np.cos(angle) * vector + 1j * np.sin(angle) * operated
    checks = [{0, 2}, {1, 3, 4}]
    estimated, norm = state.observe(checks)
    selected = [
        i
        for i in range(32)
        if all(sum(i >> q & 1 for q in check) % 2 for check in checks)
    ]
    exact = np.sum(np.abs(vector[selected]) ** 2)
    if max(abs(estimated - exact), abs(norm - 1)) > 5e-13 or exact < 1e-5:
        raise RuntimeError(
            f"dense Pauli/parity control disagrees: {estimated}, {exact}, {norm}"
        )
    return float(exact)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--full",
        action="store_true",
        help="also reproduce the direct bond-dimension 384 run",
    )
    ap.add_argument("--report", type=Path, help="optional path to a fresh JSON report")
    args = ap.parse_args()
    instance = ROOT / "inputs" / "lgt49-t4-cap33.json"
    if hashlib.sha256(instance.read_bytes()).hexdigest() != SHA256:
        sys.exit("instance checksum does not match")
    data = json.loads(instance.read_bytes())
    experiments = [("none", 192), ("vertical-2", 192)]
    if args.full:
        experiments.append(("none", 384))
    report = {
        "dense_control": dense_control(),
        "analytic_one_step": exact_one_step(data),
        "runs": {},
    }
    for tree, cap in experiments:
        rows = run(data, cap, 4, f"order-{tree}", 1e-13, None, tree)
        values = [row["p"] for row in rows]
        if abs(values[0] - report["analytic_one_step"]) > 5e-12:
            raise RuntimeError(
                "one-step MPS disagrees with the independent 512-term expression"
            )
        for estimate, reference in zip(values, (0.843432, 0.506267)):
            if abs(estimate - reference) > 0.5e-6:
                raise RuntimeError(
                    f"control differs from board precision: {estimate} vs {reference}"
                )
        archived = json.loads(
            (ROOT / "results" / f"ordered-{tree}-{cap}.json").read_bytes()
        )
        if abs(values[-1] - archived[-1]["p"]) > 5e-7:
            raise RuntimeError(
                f"finite-rank replay differs from archived result: {values[-1]}"
            )
        report["runs"][f"{tree}-{cap}"] = rows
    p4 = [r[-1]["p"] for r in report["runs"].values()]
    if max(p4) - min(p4) > 3e-6:
        raise RuntimeError(
            "independent finite-rank representations differ by over 3e-6"
        )
    if args.report:
        args.report.write_text(json.dumps(report, indent=2))
    print(
        f"Controls passed. Four-step estimates range from {min(p4):.10f} to {max(p4):.10f}."
    )


if __name__ == "__main__":
    main()
