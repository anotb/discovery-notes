"""Certify finite three-particle schedules directly from their product measurement effects."""

import json
from itertools import combinations
from math import comb, isqrt
from pathlib import Path

import numpy as np
from flint import nmod_mat


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def rank(m, marks, period):
    # Send a primitive complex 1009th root to an element of the same order
    # modulo 10091. A nonzero minor remains nonzero over the cyclotomic field.
    p = 10091
    root = pow(2, (p - 1) // period, p)
    assert prime(p) and prime(period) and (p - 1) % period == 0
    assert root != 1 and pow(root, period, p) == 1
    masks = [sum(1 << i for i in sites) for sites in combinations(range(m), 3)]
    basis = (np.array(masks)[:, None] >> np.arange(m)) & 1
    signs = 1 - 2 * ((np.arange(1 << m)[:, None] >> np.arange(m)) & 1)
    rows = []
    for setting in marks:
        assert len(setting) == m
        effects = np.ones((1 << m, len(masks), len(masks)), dtype=np.int64)
        for i, mark in enumerate(setting):
            assert 0 <= mark < period
            z = pow(root, mark, p)
            axis = np.array([[3, 4 * pow(z, -1, p)], [4 * z, -3]], dtype=np.int64)
            ket = basis[:, i]
            identity = 5 * (ket[:, None] == ket[None, :])
            spin = axis[ket[:, None], ket[None, :]]
            # Ten times the local outcome projector. Each partial product is
            # reduced, so neither its multiplication nor its sum can overflow.
            effects *= (
                identity[None, :, :] + signs[:, i, None, None] * spin[None, :, :]
            ) % p
            effects %= p
        rows.extend(effects.reshape(1 << m, -1).tolist())
    return nmod_mat(rows, p).rank()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    data = json.loads(Path(__file__).with_name("phases.json").read_text())
    for m, size in [(6, 20), (7, 21), (8, 23)]:
        settings = data["marks"][str(m)]
        assert len(settings) == size
        result = rank(m, settings, data["period"])
        assert result == comb(m, 3) ** 2
        print(f"{m} orbitals, {size} settings, rank {result}", flush=True)
