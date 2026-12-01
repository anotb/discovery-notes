"""Verify the minimum over all 12! orbital orderings. Python 3.10+, standard library."""
from collections import Counter
from functools import lru_cache
import gzip
import hashlib
import json
from math import factorial
from pathlib import Path
import struct

HERE = Path(__file__).resolve().parent
SIGMA = ((0, 1, 2, 5), (6, 7, 8, 11))
PI = (3, 4, 9, 10)
ORDER = (0, 1, 4, 3, 2, 5, 6, 7, 10, 9, 8, 11)
IDENTITY = tuple(range(12))
WORD_DIGEST = "3f8297cca8a8c23bdf0aa27645233f60ec2bdd5140e0681d5682292bf448546b"
PACKET = struct.Struct("<100H")


def require(value, message):
    if not value:
        raise ValueError(message)


def masks(word):
    return (sum(1 << i for i, c in enumerate(word) if c in "XY"),
            sum(1 << i for i, c in enumerate(word) if c in "YZ"))


def terms():
    words = (HERE.parent.parent / "inputs/LiHJW.txt").read_text(encoding="ascii").splitlines()
    digest = hashlib.sha256(("\n".join(words) + "\n").encode("ascii")).hexdigest()
    require(digest == WORD_DIGEST, "Unexpected ordered Pauli support digest")
    require(len(words) == len(set(words)) == 631, "Unexpected support count")
    require(all(len(w) == 12 and not set(w) - set("IXYZ") for w in words), "Malformed word")
    support = [masks(w) for w in words]
    require(Counter(x.bit_count() for x, _ in support) == {0: 79, 2: 264, 4: 288},
            "Unexpected X/Y weight distribution")
    require((0, 0) in support, "Identity term missing")
    return support


def swaps(p):
    require(tuple(sorted(p)) == IDENTITY, "Invalid orbital ordering")
    current = list(IDENTITY)
    result = []
    for pos, old in enumerate(p):
        k = current.index(old)
        while k > pos:
            result.append(k - 1)
            current[k], current[k - 1] = current[k - 1], current[k]
            k -= 1
    return result


def adjacent_fswap(term, steps):
    x, z = term
    for i in steps:
        a, b = 1 << i, 2 << i
        z ^= ((x & a) << 1) | ((x & b) >> 1)
        if bool(x & a) != bool(x & b):
            x ^= a | b
        if bool(z & a) != bool(z & b):
            z ^= a | b
    return x, z


def check_group(support):
    generators = []
    for block in SIGMA:
        for i, j in zip(block, block[1:]):
            p = list(IDENTITY)
            p[i], p[j] = p[j], p[i]
            generators.append(tuple(p))
    p = list(IDENTITY)
    p[3], p[4], p[9], p[10] = 4, 3, 10, 9
    generators.append(tuple(p))
    generators.append(tuple((i + 6) % 12 for i in IDENTITY))
    for g in generators:
        steps = swaps(g)
        require({adjacent_fswap(w, steps) for w in support} == set(support),
                f"Generator changes Hamiltonian support: {g}")
    group = {IDENTITY}
    queue = [IDENTITY]
    while queue:
        p = queue.pop()
        for g in generators:
            q = tuple(g[i] for i in p)
            if q not in group:
                group.add(q)
                queue.append(q)
    require(len(group) == 2304, "Wrong support-stabilizer subgroup order")
    return len(group)


def multiset_orders():
    """Lexicographic next permutation visits each of 12!/(4!4!) strings once."""
    s = bytearray([0]*4 + [1]*4 + [2, 3, 4, 5])
    while True:
        yield bytes(s)
        i = len(s) - 2
        while i >= 0 and s[i] >= s[i + 1]:
            i -= 1
        if i < 0:
            return
        j = len(s) - 1
        while s[j] <= s[i]:
            j -= 1
        s[i], s[j] = s[j], s[i]
        s[i + 1:] = s[i + 1:][::-1]


def representatives(counts):
    tables = [bytes.maketrans(bytes(range(6)), bytes(pair)) for pair in
              [(1, 0, 4, 5, 2, 3), (0, 1, 3, 2, 5, 4), (1, 0, 5, 4, 3, 2)]]
    for t in multiset_orders():
        counts["multiset"] += 1
        orbit = [t] + [t.translate(tab) for tab in tables]
        if t != min(orbit):
            continue
        counts["labels"] += 1
        other = min(q[::-1] for q in orbit)
        if t > other:
            continue
        fixed = t == other
        counts["fixed"] += fixed
        counts["reps"] += 1
        counts["ordered_labels"] += 2304 if fixed else 4608
        sigma_a, sigma_b = map(iter, SIGMA)
        yield tuple(next(sigma_a) if x == 0 else next(sigma_b) if x == 1
                    else PI[x - 2] for x in t)


def inversion_rows(p):
    before = 0
    rows = [0]*12
    for old in p:
        rows[old] = before ^ ((1 << old) - 1)
        before |= 1 << old
    return rows


@lru_cache(maxsize=1024)
def set_bits(mask):
    indices = []
    while mask:
        bit = mask & -mask
        indices.append(bit.bit_length() - 1)
        mask ^= bit
    return tuple(indices)


def apply_inversions(selected, p):
    rows = inversion_rows(p)
    delta = {}
    result = []
    for x, z in selected:
        if x not in delta:
            change = 0
            for i in set_bits(x):
                change ^= rows[i]
            delta[x] = change
        result.append((x, z ^ delta[x]))
    return result


# The parallel lanes below evaluate precisely the ordinary conflict mask
# (x_a & z_b) ^ (z_a & x_b) independently against each of the 100 words.
# Each lane has 16 bits and holds a 12-bit value. Adding 0x7fff sets bit 15
# exactly when that value was nonzero, without a carry into the next lane.
ONES = sum(1 << (16*i) for i in range(100))
REPLICATE = tuple(i * ONES for i in range(4096))
OFFSET = 0x7fff * ONES
HIGH = 0x8000 * ONES
EXPECTED = tuple(HIGH ^ (0x8000 << (16*i)) for i in range(100))


def is_clique(words):
    if len(words) != 100:
        return False
    xs, zs = zip(*words)
    all_x = int.from_bytes(PACKET.pack(*xs), "little")
    all_z = int.from_bytes(PACKET.pack(*zs), "little")
    for i, (x, z) in enumerate(words):
        conflicts = (REPLICATE[x] & all_z) ^ (REPLICATE[z] & all_x)
        if ((conflicts + OFFSET) & HIGH) != EXPECTED[i]:
            return False
    return True


def check_controls(selected, p, support):
    steps = swaps(p)
    for (x, z), term in zip(apply_inversions(support, p), support):
        physical = tuple(sum(((mask >> old) & 1) << i for i, old in enumerate(p))
                         for mask in (x, z))
        require(physical == adjacent_fswap(term, steps), "Inversion formula disagrees with FSWAP")
    # Deliberately replace one member by a distinct compatible source term.
    transformed = apply_inversions(selected, p)
    x, z = transformed[0]
    outside = [w for w in support if w not in selected and w != (0, 0)]
    bad = next(q for q in apply_inversions(outside, p) if not ((x & q[1]) ^ (z & q[0])))
    transformed[-1] = bad
    require(len(set(transformed)) == 100 and not is_clique(transformed),
            "A damaged 100-element witness passed")


def check():
    support = terms()
    group_size = check_group(support)
    nonidentity = [w for w in support if w != (0, 0)]
    universes = ([w for w in support if w[0].bit_count() == 4], nonidentity)
    settings = json.loads((HERE.parent / "settings.json").read_bytes())
    require(len(settings) == len(set(settings)) == 100, "Invalid setting count")
    require(all(len(s) == 12 and not set(s) - set("XYZ") for s in settings), "Invalid setting")
    bases = list(map(masks, settings))
    steps = swaps(ORDER)
    for term in nonidentity:
        x, z = adjacent_fswap(term, steps)
        require(any(not ((x & b) ^ (z & a)) for a, b in bases), "Upper witness misses term")
    counts = Counter()
    with gzip.open(HERE / "cliques.bin.gz", "rb") as file:
        for idx, order in enumerate(representatives(counts)):
            tag = file.read(1)
            require(tag in (b"\x00", b"\x01"), f"Invalid tag or missing witness at row {idx}")
            variant = tag[0]
            source = universes[variant]
            size = (len(source) + 7) // 8
            data = file.read(size)
            require(len(data) == size, f"Truncated witness at row {idx}")
            mask = int.from_bytes(data, "little")
            require(mask.bit_length() <= len(source) and mask.bit_count() == 100,
                    f"Malformed 100-term mask at row {idx}")
            selected = [source[i] for i in set_bits(mask)]
            require(is_clique(apply_inversions(selected, order)), f"Failed clique at row {idx}")
            if idx in (0, 35562, 104519):
                check_controls(selected, order, support)
            counts["full" if variant else "quartic"] += 1
        require(not file.read(1), "Unexpected trailing records")
    require((counts["multiset"], counts["labels"], counts["fixed"], counts["reps"]) ==
            (831600, 207900, 1140, 104520), "Unexpected orbit census")
    require(counts["ordered_labels"] == factorial(12), "Incorrect coverage")
    print(f"Support group {group_size}; {counts['labels']} label orbits; {counts['fixed']} self-reverse.")
    print(f"Verified {counts['quartic']} quartic and {counts['full']} full-support cliques, "
          f"covering {counts['ordered_labels']:,} orderings.")
    print("100 settings cover all 630 nonidentity terms. Global minimum = 100.")
    print("Three direct FSWAP checks and three corrupted-clique controls passed.")


if __name__ == "__main__":
    check()
