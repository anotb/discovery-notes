"""Exhaust centered completions and replay 37 inert-prime certificates. Python 3.10+."""

import json
from functools import cache
from itertools import combinations
from math import isqrt
from pathlib import Path


def mask(indices):
    return sum(1 << i for i in indices)


def profiles(p):
    residues = {i * i % p for i in range(1, p)}
    nonresidues = set(range(1, p)) - residues
    yield 'one', mask(nonresidues - {p - 1})
    for t in sorted(residues - {1}):
        if t <= pow(t, -1, p):
            yield f'two-{t}', mask(set(range(p)) - (nonresidues | {1, t}))


def rotate(word, offset, p):
    offset %= p
    return ((word << offset) & ((1 << p) - 1)) | (word >> (p - offset))


def differences(word, p):
    return [(word & rotate(word, s, p)).bit_count() for s in range(p)]


def targets(p, b, weight_c, weight_d):
    sizes = [(p - 1) // 2, b.bit_count(), weight_c, weight_d]
    assert sum((p - 2 * k) ** 2 for k in sizes) == 4 * p
    total = sum(sizes) - p
    return [weight_c + weight_d] + [total - (p - 3) // 4 - v for v in differences(b, p)[1:]]


def preimages(columns, rhs):
    """Find all coefficient vectors mapping to rhs in a binary linear system."""
    pivots = {}
    kernel = []
    for j, v in enumerate(columns):
        coeff = 1 << j
        while v:
            bit = v.bit_length() - 1
            if bit not in pivots:
                pivots[bit] = (v, coeff)
                break
            elim, combo = pivots[bit]
            v ^= elim
            coeff ^= combo
        if not v:
            kernel.append(coeff)

    solution = 0
    while rhs:
        bit = rhs.bit_length() - 1
        if bit not in pivots:
            return len(kernel), []
        elim, combo = pivots[bit]
        rhs ^= elim
        solution ^= combo
    all_solutions = [solution]
    for v in kernel:
        all_solutions += [x ^ v for x in all_solutions]
    return len(kernel), all_solutions


def candidates(p, target):
    # E=C xor D is forced by the Frobenius map i -> 2i modulo p.
    e = mask(i for i in range(p) if target[2 * i % p] % 2)
    assert all((e >> i & 1) == (e >> (-i % p) & 1) for i in range(p))
    e_squared = differences(e, p)  # E is reflection-symmetric.
    delta = [v - w for v, w in zip(target, e_squared)]
    assert all(v % 2 == 0 for v in delta)
    rhs = mask(i for i, v in enumerate(delta) if (v // 2) % 2)

    # Images of the centered basis elements under C -> C²+CE.
    basis = [1]
    images = [1 ^ e]
    for i in range(1, p // 2 + 1):
        basis.append((1 << i) | (1 << (p - i)))
        squared = (1 << (2 * i % p)) ^ (1 << (-2 * i % p))
        images.append(squared ^ rotate(e, i, p) ^ rotate(e, -i, p))
    dimension, solutions = preimages(images, rhs)

    pairs = []
    for v in solutions:
        c = sum(w for i, w in enumerate(basis) if (v >> i) & 1)
        d = c ^ e
        assert all((a + b - t) % 4 == 0 for a, b, t in zip(differences(c, p), differences(d, p), target))
        pairs.append((c, d))
    return dimension, pairs


def small_controls():
    cases = ((7, 2, 2), (11, 4, 3), (23, 11, 7))
    expected = {7: (mask((2, 5)), mask((3, 4))), 11: (mask((3, 5, 6, 8)), mask((0, 4, 7)))}
    for p, wc, wd in cases:
        def centered(weight):
            for xs in combinations(range(1, p // 2 + 1), weight // 2):
                yield (weight % 2) | mask(y for x in xs for y in (x, p - x))

        for label, b in profiles(p):
            target = targets(p, b, wc, wd)
            c_counts = [(c, differences(c, p)) for c in centered(wc)]
            d_counts = [(d, differences(d, p)) for d in centered(wd)]
            actual = {(c, d) for c, cs in c_counts for d, ds in d_counts if all(x + y == t for x, y, t in zip(cs, ds, target))}
            _, solutions = candidates(p, target)
            recovered = {(c, d) for c, d in solutions if c.bit_count() == wc and d.bit_count() == wd
                         and all(x + y == t for x, y, t in zip(differences(c, p), differences(d, p), target))}
            assert recovered == actual
            if label == 'one' and p in expected:
                assert expected[p] in recovered
                a = mask(i for i in range(1, p) if pow(i, (p - 1) // 2, p) == p - 1)
                verify_matrix(p, [a, b, *expected[p]])


def verify_matrix(p, blocks):
    """Build the Goethals–Seidel array and check all row inner products."""
    # The mode selects j-i (circulant), -j-i (circulant times reversal),
    # or j+i (transposed circulant times reversal).
    spec = [[(0, 1, 0), (1, 1, 1), (2, 1, 1), (3, 1, 1)],
            [(1, -1, 1), (0, 1, 0), (3, 1, 2), (2, -1, 2)],
            [(2, -1, 1), (3, -1, 2), (0, 1, 0), (1, 1, 2)],
            [(3, -1, 1), (2, 1, 2), (1, -1, 2), (0, 1, 0)]]
    matrix = []
    for stripe in spec:
        for i in range(p):
            row = []
            for index, sign, mode in stripe:
                for j in range(p):
                    offset = (j - i, -j - i, j + i)[mode] % p
                    row.append(sign * (1 - 2 * ((blocks[index] >> offset) & 1)))
            matrix.append(row)
    for i, row in enumerate(matrix):
        for j in range(i + 1):
            assert sum(x * y for x, y in zip(row, matrix[j])) == (4 * p if i == j else 0)


@cache
def is_prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    return all(n % d != 0 for d in range(3, isqrt(n) + 1, 2))


def check_prime_certificate(record, b, p):
    q, r = record['q'], record['r']
    assert is_prime(q) and q % 4 == 3 and q % p == p - 1
    counts = differences(b, p)
    modulus = q * q
    previous, current = 2, r
    minimal, value = 1, (3 * p - 1) // 4 - counts[0]
    for i in range(1, (p - 1) // 2 + 1):
        minimal = (minimal + current) % modulus
        value = (value - counts[i] * current) % modulus
        previous, current = current, (r * current - previous) % modulus
    assert minimal == 0 and value % q == 0 and value != 0


def main():
    if not __debug__:
        raise RuntimeError('Run without -O so that all verification assertions are active.')
    small_controls()
    p = 599
    counts = {'consistent': 0, 'candidates': 0, 'correct_weights': 0}
    rows = dict(profiles(p))
    assert len(rows) == 150
    # Powers of 7 enumerate nonzero shifts modulo reflection.
    shifts = [pow(7, i, p) for i in range(p // 2)]
    assert len({min(i, p - i) for i in shifts}) == p // 2
    distinct = set()
    for b in rows.values():
        values = differences(b, p)
        signature = tuple(values[i] for i in shifts)
        orbit = {signature[k:] + signature[:k] for k in range(len(signature))}
        assert len(orbit) == p // 2  # Stabilizer consists only of +1 and -1.
        distinct.add(min(orbit))
        dimension, pairs = candidates(p, targets(p, b, 290, 277))
        assert dimension == 2
        counts['consistent'] += bool(pairs)
        counts['candidates'] += len(pairs)
        counts['correct_weights'] += sum(c.bit_count() == 290 and d.bit_count() == 277 for c, d in pairs)
    assert len(distinct) == 150 and counts == {'consistent': 76, 'candidates': 304, 'correct_weights': 0}
    path = Path(__file__).with_name('phase-certificates.json')
    records = json.loads(path.read_text())
    assert len({record['B'] for record in records}) == len(records) == 37
    for record in records:
        check_prime_certificate(record, rows[record['B']], p)
    print('Verified 150 inequivalent profiles, 76 consistent systems, 304 candidates, zero weight matches.')
    print('Verified 37 cross-correlation exclusions, direct small-prime checks, and full matrices of orders 28 and 44.')


if __name__ == '__main__':
    main()
