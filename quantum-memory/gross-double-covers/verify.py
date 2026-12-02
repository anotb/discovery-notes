"""Verify every upper witness and all six equivalences to Gross, using ordinary Python."""

import json
from collections import Counter
from pathlib import Path
from covers import bicycle, matrices, pivots, voltage_system

HERE = Path(__file__).resolve().parent
A = [(3, 0), (0, 1), (0, 2)]
B = [(0, 3), (1, 0), (2, 0)]
EXPECTED = {
    (12, 6): 174,
    (12, 8): 228,
    (12, 12): 6,
    (14, 6): 36,
    (16, 6): 31,
    (16, 8): 27,
    (18, 6): 9,
    (24, 6): 1,
}


def bits(positions):
    return sum(1 << j for j in positions)


def check_witness(witness, detectors, stabilizers):
    assert witness and len(witness) == len(set(witness))
    assert all(0 <= j < 144 for j in witness)
    word = bits(witness)
    assert all((word & row).bit_count() % 2 == 0 for row in detectors)
    assert len(pivots(stabilizers + [word])) == len(pivots(stabilizers)) + 1


def check_map(permutation, checks, target):
    assert sorted(permutation) == list(range(144))
    permuted = Counter(
        bits(permutation[j] for j in range(144) if row >> j & 1) for row in checks
    )
    assert permuted == Counter(target)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable all proof checks.")
    reports = json.loads((HERE / "direct-distances.json").read_text())
    maps = json.loads((HERE / "gross-maps.json").read_text())
    X, Z = bicycle(6, 6, A, B)
    edges, basis, overlap = voltage_system(X, Z, 72)
    assert len(edges) == 432 and len(basis) == 9 and overlap == {2: 324}
    gx, gz = (list(map(bits, sector)) for sector in bicycle(12, 6, A, B))
    counts = Counter()
    for mask in range(512):
        s = 0
        for j, v in enumerate(basis):
            if mask >> j & 1:
                s ^= v
        x, z = matrices(X, Z, 72, edges, s)
        assert all(not (r & t).bit_count() % 2 for r in x for t in z)
        rec = reports[str(mask)]
        k = 144 - len(pivots(x)) - len(pivots(z))
        assert k == rec["k"]
        check_witness(rec["X"], z, x)
        check_witness(rec["Z"], x, z)
        upper = min(len(rec["X"]), len(rec["Z"]))
        if str(mask) in maps:
            assert upper == 12
            check_map(maps[str(mask)], x, gx)
            check_map(maps[str(mask)], z, gz)
        else:
            assert upper <= 8
        counts[k, upper] += 1
    assert len(maps) == 6 and counts == EXPECTED
    print(
        "All 512 covers checked. Six map onto IBM Gross. The other 506 have explicit logical errors of weight at most eight."
    )
    print(
        "For independent lower bounds on the whole distance table, run the exact distance replay."
    )


if __name__ == "__main__":
    main()
