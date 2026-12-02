"""Evaluate the archived 863-basis schedule on the same restricted ground state."""

import argparse
import json
from pathlib import Path

import numpy as np

from noise import molecule


def simulate(source, certificate, auditor):
    h = molecule(source, auditor)
    values, vectors = np.linalg.eigh(h)
    ground = vectors[:, 0]
    n = 10
    size = 2 * n
    states = [
        (1 << size) - 1 - (1 << i) - (1 << (n + j)) for i in range(n) for j in range(n)
    ]
    rows = source.read_text(encoding="ascii").splitlines()
    groups = json.loads(certificate.read_text(encoding="utf-8"))["bases"]
    assert len(groups) == 863

    def bits(word, letters):
        return sum(1 << i for i, char in enumerate(word) if char in letters)

    def masks(word):
        return bits(word, "XY"), bits(word, "YZ")

    axes = [masks(g) for g in groups]
    contributions = [{} for _ in axes]
    for word, weight in zip(rows[::2], rows[1::2]):
        f, z = masks(word)
        axis_mask = f | z
        # Use the first compatible setting, in the frozen certificate order.
        index = next(
            k for k, (a, b) in enumerate(axes) if ((f ^ a) | (z ^ b)) & axis_mask == 0
        )
        target = contributions[index]
        multiplier = float(weight) * (-1) ** (word.count("Y") // 2)
        assert word.count("Y") % 2 == 0
        for state, amplitude in zip(states, ground):
            out = state ^ f
            sign = -1 if (state & z).bit_count() % 2 else 1
            target[out] = target.get(out, 0.0) + multiplier * sign * amplitude
    mean = 0
    deviations = []
    for target in contributions:
        expectation = sum(a * target.get(x, 0.0) for x, a in zip(states, ground))
        mean += expectation
        # Compute the norm of (group operator minus its mean) acting on the
        # full-space state. Keep transitions leaving the particle sector.
        for x, a in zip(states, ground):
            target[x] = target.get(x, 0.0) - a * expectation
        deviations.append(np.linalg.norm(list(target.values())))
    assert abs(mean - values[0]) < 1e-9
    return dict(
        settings=len(groups),
        ground_energy=mean,
        oracle_allocation=sum(deviations) ** 2,
        equal_allocation=len(groups) * sum(s * s for s in deviations),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("certificate", type=Path)
    parser.add_argument(
        "--auditor", type=Path, default=Path(__file__).resolve().parent / "independent"
    )
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = json.dumps(simulate(args.source, args.certificate, args.auditor), indent=2)
    print(report)
    if args.output:
        args.output.write_text(report + "\n", encoding="utf-8")
