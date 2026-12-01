"""Verify the best common spatial ordering over both spin blocks of archived LiH."""
import gzip
import hashlib
from itertools import permutations
import json
from pathlib import Path
import struct

HERE = Path(__file__).resolve().parent
SPATIAL_SWAP = (0, 1, 4, 3, 2, 5)
ROW = struct.Struct("<6B100H")


def masks(word):
    return (sum(1 << i for i, ch in enumerate(word) if ch in "XY"),
            sum(1 << i for i, ch in enumerate(word) if ch in "YZ"))


def adjacent_swaps(spatial):
    order = tuple(spatial) + tuple(i + 6 for i in spatial)
    initial = list(range(12))
    steps = []
    for i, old in enumerate(order):
        where = initial.index(old)
        while where > i:
            j = where - 1
            initial[j], initial[where] = initial[where], initial[j]
            steps.append(j)
            where -= 1
    return steps


def transform(term, steps):
    x, z = term
    for i in steps:
        # CZ then SWAP. Pauli signs do not affect compatibility or coverage.
        low, high = 1 << i, 2 << i
        z ^= ((x & low) << 1) | ((x & high) >> 1)
        if bool(x & low) != bool(x & high):
            x ^= low | high
        if bool(z & low) != bool(z & high):
            z ^= low | high
    return x, z


def conflict(p, q):
    return (p[0] & q[1]) ^ (p[1] & q[0])


def check():
    source = HERE.parent / "inputs" / "LiHJW.txt"
    words = source.read_text(encoding="ascii").splitlines()
    digest = hashlib.sha256(("\n".join(words) + "\n").encode("ascii")).hexdigest()
    manifest = json.loads((HERE.parent / "inputs" / "manifest.json").read_bytes())
    if digest != manifest["LiHJW"]["words_sha256"] or len(words) != 631:
        raise ValueError("Input differs from the archived 12-qubit Hamiltonian")
    terms = [masks(w) for w in words if w != "I"*12]
    if len(terms) != 630 or len(set(terms)) != 630:
        raise ValueError("Unexpected term count")
    bases = json.loads((HERE / "settings.json").read_bytes())
    if len(set(bases)) != 100 or any(len(w) != 12 or set(w) - set("XYZ") for w in bases):
        raise ValueError("Invalid upper witness")
    steps = adjacent_swaps(SPATIAL_SWAP)
    settings = [masks(w) for w in bases]
    for term in terms:
        transformed = transform(term, steps)
        if all(conflict(transformed, basis) for basis in settings):
            raise ValueError("A transformed term is uncovered")
    raw = gzip.decompress((HERE / "incompatibilities.bin.gz").read_bytes())
    if len(raw) != 720 * ROW.size:
        raise ValueError("Wrong number of permutation certificates")
    expected_orders = set(permutations(range(6)))
    for row in ROW.iter_unpack(raw):
        order, indices = row[:6], row[6:]
        if order not in expected_orders:
            raise ValueError("Missing or repeated ordering")
        expected_orders.remove(order)
        if len(set(indices)) != 100 or max(indices) >= len(terms):
            raise ValueError("Invalid lower witness")
        steps = adjacent_swaps(order)
        selected = [transform(terms[i], steps) for i in indices]
        if any(not conflict(p, q) for i, p in enumerate(selected) for q in selected[:i]):
            raise ValueError(f"Two lower-witness terms can share a setting in order {order}")
    if expected_orders:
        raise ValueError("Unverified orderings")
    print("100 settings cover every term after swapping the third and fifth spatial orbitals.")
    print("100 pairwise incompatible terms verified for each of the 720 common spatial orderings.")


if __name__ == "__main__":
    check()
