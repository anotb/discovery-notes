"""Explicit periodic realization on 864 diamond edges; checks block bond accounting."""

from collections import Counter
from itertools import combinations, product
import verify


def wrap(p):
    return tuple(x % 6 for x in p)


def main():
    belongs = {}
    within = Counter()
    reps = list(product(range(6), repeat=3))
    shifts = [p for p in reps if verify.cell(p) == (0, 0, 0)]
    assert len(shifts) == 18
    for anchor in shifts:
        for block, (left, right, offset) in enumerate(verify.PAIRS):
            for index, extra in [(left, (0, 0, 0)), (right, offset)]:
                ring = verify.hexagon(verify.TYPES[index], verify.LABELS[index])
                for position, color in ring:
                    edge = (
                        wrap(verify.add(verify.add(position, extra), anchor)),
                        color,
                    )
                    assert edge not in belongs
                    belongs[edge] = (anchor, block)
    assert set(belongs) == set(product(reps, range(4)))
    n_cross, n_internal = 0, 0
    for position in reps:
        # One four-edge tetrahedron at each of the two diamond sublattices.
        for star in [
            [(position, c) for c in range(4)],
            [(wrap(verify.add(position, verify.D[c], -1)), c) for c in range(4)],
        ]:
            for u, v in combinations(star, 2):
                a, b = belongs[u], belongs[v]
                if a == b:
                    n_internal += 1
                    within[a] += 1
                else:
                    n_cross += 1
    assert len(within) == 72 and set(within.values()) == {16}
    assert 2 * (n_cross + n_internal) == 6 * 864
    print("864 spins, 72 twelve-spin blocks, 16 exchange bonds per block.")
    print(f"{n_internal} internal bonds, {n_cross} cross-block bonds.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    main()
