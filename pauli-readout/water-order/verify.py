"""Check the exact shared-spatial-order minimum for water using the standard library."""

import argparse
import gzip
import json
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ORIGINAL_HASH = "6b2fb26912eca561e89492478575d2ff789c7b7a5a087823609585b79dc4aaa6"
WORDS_HASH = "5032d95a7264f73a2ddb24c22f7a422a0fe76e08172c277c00a612d8e9a535f5"
LABELS = (0, 0, 1, 2, 0, 3, 3)


def words(original):
    support_bytes = (ROOT / "inputs" / "H2OJW.txt").read_bytes()
    assert sha256(support_bytes).hexdigest() == WORDS_HASH
    support = support_bytes.decode("ascii").split()
    assert len(set(support)) == len(support) == 1858
    assert support.count("I" * 14) == 1
    assert all(len(word) == 14 and set(word) <= set("IXYZ") for word in support)
    if original is not None:
        raw = original.read_bytes()
        assert sha256(raw).hexdigest() == ORIGINAL_HASH
        fields = raw.decode("ascii").split()
        assert fields[::2] == support and len(fields) == 2 * len(support)
        assert all(Fraction(value) != 0 for value in fields[1::2])
    return sorted(set(support) - {"I" * 14})


def swap_basis(bits):
    return ((bits & 1) << 1) | (bits >> 1), -1 if bits == 3 else 1


def pauli_action(pair, bits):
    target, phase = bits, 1
    for i, axis in enumerate(pair):
        if axis in "XY":
            target ^= 1 << i
        if axis in "YZ" and bits & (1 << i):
            phase = -phase
        if axis == "Y":
            phase *= 1j
    return target, phase


def swapped_pair(pair):
    def image(bits):
        basis, a = swap_basis(bits)
        intermediate, b = pauli_action(pair, basis)
        target, c = swap_basis(intermediate)
        return target, a * b * c

    mask, phase = image(0)
    result = []
    for i in range(2):
        target, weight = image(1 << i)
        assert target == mask ^ (1 << i) and weight in (phase, -phase)
        result.append("IZXY"[(2 if mask & (1 << i) else 0) + (weight != phase)])
    sign = phase / pauli_action(result, 0)[1]
    assert sign in (1, -1)
    for bits in range(4):
        target, weight = pauli_action(result, bits)
        assert (target, sign * weight) == image(bits)
    return "".join(result)


PAIRS = {a + b: swapped_pair(a + b) for a, b in product("IXYZ", repeat=2)}


def reordered(support, order):
    target = [*order, *(q + 7 for q in order)]
    current = list(range(14))
    transformed = support.copy()
    for i, expected in enumerate(target):
        location = current.index(expected)
        for q in range(location - 1, i - 1, -1):
            transformed = [
                w[:q] + PAIRS[w[q : q + 2]] + w[q + 2 :] for w in transformed
            ]
            current[q], current[q + 1] = current[q + 1], current[q]
    assert current == target
    return transformed


def representatives(support):
    for a, b in ((0, 1), (0, 4), (5, 6)):
        order = list(range(7))
        order[a], order[b] = order[b], order[a]
        assert set(reordered(support, order)) == set(support)

    reverse = list(reversed(range(7)))
    xy = str.maketrans("XY", "YX")
    expected = [(w[:7][::-1] + w[7:][::-1]).translate(xy) for w in support]
    assert reordered(support, reverse) == expected

    orbits = {}
    for order in permutations(range(7)):
        labels = tuple(LABELS[q] for q in order)
        orbits.setdefault(min(labels, labels[::-1]), []).append(order)
    assert len(orbits) == 210 and {len(orbit) for orbit in orbits.values()} == {24}
    return {min(orbit) for orbit in orbits.values()}


def masks(word):
    return tuple(
        sum(1 << q for q, ch in enumerate(word) if ch == axis) for axis in "XYZ"
    )


def conflicts(a, b):
    x, y, z = a
    u, v, w = b
    return bool((x & (v | w)) | (y & (u | w)) | (z & (u | v)))


def check_weighted_lower(support, weights, cap, goal):
    assert weights and weights.keys() <= set(support)
    assert all(type(value) is int and value > 0 for value in weights.values())
    assert type(cap) is int and cap > 0
    assert sum(weights.values()) > (goal - 1) * cap
    value = list(weights.values())
    codes = list(map(masks, weights))
    after = [0] * len(codes)
    for i, code in enumerate(codes):
        after[i] = sum(
            1 << j for j in range(i + 1, len(codes)) if not conflicts(code, codes[j])
        )

    def check(remaining, weight):
        assert weight <= cap
        while remaining:
            low = remaining & -remaining
            remaining ^= low
            i = low.bit_length() - 1
            check(remaining & after[i], weight + value[i])

    check((1 << len(codes)) - 1, 0)


def check_cover(support, settings, goal):
    assert len(settings) == len(set(settings)) == goal
    assert all(len(word) == 14 and set(word) <= set("XYZ") for word in settings)
    by_axis = [
        {a: sum(1 << i for i, s in enumerate(settings) if s[q] == a) for a in "XYZ"}
        for q in range(14)
    ]
    for word in support:
        choices = (1 << goal) - 1
        for q, a in enumerate(word):
            if a != "I":
                choices &= by_axis[q][a]
        assert choices, word


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so the checker can enforce its assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--original", type=Path, help="Optional path to the raw Bravyi H2OJW.txt."
    )
    args = parser.parse_args()
    source = words(args.original)
    possible = representatives(source)
    baseline = json.loads((ROOT / "certificates" / "H2OJW.json").read_bytes())
    assert baseline["upper"] == baseline["lower"] == 356
    check_weighted_lower(source, baseline["weights"], baseline["dual_cap"], 356)
    check_cover(source, baseline["bases"], 356)

    data = json.loads(
        gzip.decompress((HERE / "lower-certificate.json.gz").read_bytes())
    )
    assert (
        data["source_sha256"] == ORIGINAL_HASH and data["support_sha256"] == WORDS_HASH
    )
    assert data["family_orders"] == 5040 and data["target"] == 322
    goal, counts = data["target"], {"clique": 0, "packing": 0}
    for entry in data["representatives"]:
        order = tuple(entry["order"])
        possible.remove(order)
        mapped = reordered(source, order)
        if "clique" in entry:
            members = entry["clique"]
            assert len(members) == len(set(members)) == goal
            assert all(type(i) is int and 0 <= i < len(source) for i in members)
            selected = [masks(mapped[i]) for i in members]
            assert all(conflicts(a, b) for a, b in combinations(selected, 2))
            counts["clique"] += 1
        else:
            check_weighted_lower(mapped, entry["weights"], entry["cap"], goal)
            counts["packing"] += 1
    assert not possible and counts == {"clique": 208, "packing": 2}

    upper = json.loads((HERE / "settings.json").read_bytes())
    assert upper["source_sha256"] == ORIGINAL_HASH and upper["upper"] == goal
    assert sorted(upper["spatial_order"]) == list(range(7))
    check_cover(reordered(source, upper["spatial_order"]), upper["bases"], goal)
    print(
        "Original: 356. Shared spatial orders: 5040. Exact minimum: 322. Reduction: 34."
    )
    print(
        "Verified 208 conflict cliques, two integer packings and a 322-setting cover."
    )


if __name__ == "__main__":
    main()
