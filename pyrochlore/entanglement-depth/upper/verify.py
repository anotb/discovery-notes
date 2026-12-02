"""Check a tensor product of dressed hard-hexagon pairs using integer arithmetic."""

from fractions import Fraction
from itertools import combinations, product

# A-site coordinate p and one of four B-site offsets specify each diamond edge.
D = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))
# q(x,y,z)=(y+z mod 3,z mod 2,x mod 2), 12 primitive four-spin cells.
TYPES = (
    (0, 1, 2),
    (0, 1, 3),
    (0, 1, 2),
    (0, 1, 3),
    (0, 2, 3),
    (0, 2, 3),
    (1, 2, 3),
    (1, 2, 3),
)
LABELS = (
    (0, 0, 0),
    (0, 0, 1),
    (0, 1, 0),
    (0, 1, 1),
    (2, 0, 0),
    (2, 0, 1),
    (2, 1, 1),
    (2, 1, 0),
)
PAIRS = ((0, 1, (0, 0, 0)), (2, 3, (0, 0, 0)), (4, 6, (-2, 0, 0)), (5, 7, (0, 0, 0)))


def add(p, q, sg=1):
    return tuple(a + sg * b for a, b in zip(p, q))


def cell(p):
    x, y, z = p
    return ((y + z) % 3, z % 2, x % 2)


def representative(label):
    return next(p for p in product(range(3), range(4), range(3)) if cell(p) == label)


def hexagon(colors, label):
    start = representative(label)
    p = start
    out = []
    for col, sg in zip(colors * 2, (1, -1) * 3):
        if sg < 0:
            p = add(p, D[col], -1)
        out.append((p, col))
        if sg > 0:
            p = add(p, D[col])
    assert p == start and len(set(out)) == 6
    return out


def neighbors(p, q):
    x, c = p
    y, d = q
    return x == y or add(x, D[c]) == add(y, D[d])


def build():
    rings = [hexagon(t, l) for t, l in zip(TYPES, LABELS)]
    residues = [(cell(p), c) for r in rings for p, c in r]
    expected = set(product(product(range(3), range(2), range(2)), range(4)))
    assert len(residues) == len(expected) == 48 and set(residues) == expected
    assert sorted(i for a, b, _ in PAIRS for i in (a, b)) == list(range(8))
    for a, b, shift in PAIRS:
        assert cell(shift) == (0, 0, 0)
        sites = rings[a] + [(add(x, shift), col) for x, col in rings[b]]
        edges = [
            (i, j)
            for i, j in combinations(range(12), 2)
            if neighbors(sites[i], sites[j])
        ]
        internal = {(i, j) for i, j in edges if i // 6 == j // 6}
        assert internal == {
            tuple(sorted((6 * r + k, 6 * r + (k + 1) % 6)))
            for r in (0, 1)
            for k in range(6)
        }
        assert len(edges) == 16
        yield edges


def trial_energy(edges, steps):
    # 4 H has diagonal +1/-1 for equal/opposite bits on each bond, and exchange +2.
    ids = [s for s in range(1 << 12) if s.bit_count() == 6]
    rev = {s: i for i, s in enumerate(ids)}
    diag = []
    off = []
    for s in ids:
        neighbors = [
            rev[s ^ (1 << i) ^ (1 << j)] for i, j in edges if ((s >> i) ^ (s >> j)) & 1
        ]
        diag.append(len(edges) - 2 * len(neighbors))
        off.append(neighbors)

    def act(x):
        return [d * a + 2 * sum(x[j] for j in row) for d, a, row in zip(diag, x, off)]

    # Six two-spin singlets. Applying any polynomial in H preserves spin zero.
    def singlets(s):
        if any(((s >> (2 * k)) & 1) == ((s >> (2 * k + 1)) & 1) for k in range(6)):
            return 0
        return (-1) ** sum((s >> (2 * k)) & 1 for k in range(6))

    x = list(map(singlets, ids))
    for _ in range(steps):
        hx = act(x)
        x = [16 * a - b for a, b in zip(x, hx)]
    assert all(x[i] == x[rev[s ^ 4095]] for i, s in enumerate(ids))
    hx = act(x)
    return Fraction(sum(a * b for a, b in zip(x, hx)), 4 * sum(a * a for a in x))


def main():
    for steps in (0, 16, 32, 64):
        vals = [trial_energy(edges, steps) for edges in build()]
        e = sum(vals) / 48
        if steps == 0:
            assert e == Fraction(-3, 8)
        print(f"{steps} integer filter steps: {float(e):.12f} J/spin", flush=True)
    assert Fraction(-47121612, 100000000) < e < Fraction(-47121610, 100000000)
    assert e < Fraction(-47121, 100000)
    print("Certified per-spin upper bound: e/J < -0.47121610.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    main()
