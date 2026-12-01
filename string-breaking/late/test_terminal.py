"""Dense controls for terminal parity selection, including rotations that cancel."""

import numpy as np
from terminal import exact_last_layer, State


def main():
    goals = [{0, 3}, {2, 4}]
    mixed = [
        ((2, 3), 0.23, "X"),
        ((0, 4), 0.29, "X"),
        ((1, 3, 4), -0.45, "Z"),
        ((1, 2), 0.22, "X"),
    ]
    last = [
        ((0, 2), 0.10),
        ((0, 3), -0.27),
        ((1,), 0.2),
        ((0, 2, 4), 0.12),
        ((4,), -0.14),
    ]
    bits = [1, 0, 1, 1, 0]
    n = len(bits)
    state = State(bits, 32, 1e-14)
    psi = np.zeros(2**n, complex)
    psi[sum(b << i for i, b in enumerate(bits))] = 1.0
    for s, a, k in mixed + [(s, a, "X") for s, a in last]:
        mask = sum(1 << i for i in s)
        if k == "X":
            operated = psi[np.arange(2**n) ^ mask]
        else:
            operated = psi * np.array(
                [(-1) ** ((i & mask).bit_count()) for i in range(2**n)]
            )
        psi = np.cos(a) * psi + 1j * np.sin(a) * operated
    for s, a, k in mixed:
        state.gate(s, a, k)
    p, raw, width = exact_last_layer(state, last, goals)
    expected = sum(
        abs(x) ** 2
        for i, x in enumerate(psi)
        if all(sum((i >> q) & 1 for q in g) % 2 for g in goals)
    )
    if not (
        abs(expected - p) < 1e-13 and abs(raw - expected) < 1e-13 and expected > 1e-4
    ):
        raise ValueError((expected, p, raw))
    print(f"dense={expected:.15f} exact-terminal={p:.15f} final-dimension={width}")


if __name__ == "__main__":
    main()
