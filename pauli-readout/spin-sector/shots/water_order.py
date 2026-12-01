"""Check the separate, full-Hilbert-space 356 vs 322 water readout comparison."""

import argparse
import json
from pathlib import Path

from freeze import HERE, build, digest, read
from score import ground, score
import numpy as np

HASH = "366d854719a102b97ef4f269d525fb7993f17ce788b6b27630ef67156e4d52b7"


def conjugate(terms, order, ids, parity):
    target = np.zeros_like(ids)
    phase = np.ones(len(ids), dtype=np.int8)
    for j, old in enumerate(order):
        bit = (ids >> old) & 1
        target |= bit << j
        for previous in order[:j]:
            if previous > old:
                phase *= 1 - 2 * (bit & ((ids >> previous) & 1))
    out = {}
    for (x, z), c in terms.items():
        xx = int(target[x])
        zz = 0
        sign = (-1) ** ((x & z).bit_count() // 2)
        at_zero = sign * int(phase[x])
        for j, k in enumerate(order):
            b = 1 << k
            if sign * parity[b & z] * phase[b] * phase[b ^ x] != at_zero:
                zz |= 1 << j
        scale = int(at_zero * (-1) ** ((xx & zz).bit_count() // 2))
        assert np.array_equal(target[ids ^ x], target ^ xx)
        assert np.array_equal(
            sign * parity[ids & z] * phase * phase[ids ^ x],
            scale * (-1) ** ((xx & zz).bit_count() // 2) * parity[target & zz],
        )
        out[xx, zz] = scale * c
    return out, target, phase


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Original RAR or extracted directory")
    args = parser.parse_args()
    lock = HERE / "water-order-allocation.json"
    assert digest(lock) == HASH
    cfg = json.loads(lock.read_bytes())
    ref = json.loads((HERE / "water-order-results.json").read_bytes())
    terms, n = read("H2O", args.source)
    ids, par, sector, src, psi, _ = ground(terms, n, 5)
    reordered, target, phase = conjugate(terms, cfg["order"], ids, par)
    for arm, table in [("original", terms), ("reordered", reordered)]:
        arr, _ = build("H2O", table, n, cfg[arm]["bases"], "literal")
        assert all(
            np.array_equal(arr[key], cfg[arm][key])
            for key in ["uniform", "coefficient_only"]
        )
        if arm == "reordered":
            psi[target] = psi.copy() * phase
            src = src * phase[sector, None] * phase[None, sector]
            sector = target[sector]
        r = score(table, arr, ids, par, sector, src, psi)
        for name, v in r["policies"].items():
            np.testing.assert_allclose(
                v["variance_hartree_squared"],
                ref["schedules"][arm]["policies"][name]["variance_hartree_squared"],
                rtol=1e-11,
            )
            print(arm, name, f"{v['variance_hartree_squared']:.12g}")
