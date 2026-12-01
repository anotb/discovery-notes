"""Verify the exact eleven-setting LiH result. Python 3.10+ and NumPy."""
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import lcm
from pathlib import Path
import runpy
import struct
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE_LF = "204345ef1549387b51675825541d565e740d210029f0ae105f84c5ce210138b7"
PACKET_SHA = "5ed6991dd16415e26241db53aac341747a6b1944e2040d6effe767cd2fb8ea9a"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_hamiltonian():
    words = (HERE.parents[2] / "inputs/LiHJW.txt").read_text(encoding="ascii").splitlines()
    coefs = json.loads(gzip.decompress((HERE.parent / "universal/coefficients.json.gz").read_bytes()))
    raw = "".join(w + "\n" + c + "\n" for w, c in zip(words, coefs, strict=True)).encode("ascii")
    require(sha256(raw).hexdigest() == SOURCE_LF, "Coefficient-bearing source differs from archive")
    recipe = json.loads((HERE.parent / "scores-11.json").read_bytes())
    require(len(set(recipe["settings"])) == len(recipe["settings"]) == 11, "Wrong upper-bound setting count")
    runpy.run_path(str(HERE.parent / "verify.py"))["verify"](recipe, raw)

    values = list(map(Fraction, coefs))
    denominator = lcm(*(c.denominator for c in values))
    grouped = defaultdict(list)
    for word, value in zip(words, values):
        x = sum(1 << i for i, a in enumerate(word) if a in "XY")
        z = sum(1 << i for i, a in enumerate(word) if a in "YZ")
        ny = (x & z).bit_count()
        require(ny % 2 == 0, "Unexpected imaginary Pauli phase in source")
        grouped[x].append((z, int(value * denominator) * (-1 if ny % 4 == 2 else 1)))
    one_spin = [sum(1 << i for i in p) for p in combinations(range(6), 2)]
    sector = {a | (b << 6) for a in one_spin for b in one_spin}
    entries = {}
    for x, terms in grouped.items():
        entries[x] = {
            s: sum(-w if (s & z).bit_count() % 2 else w for z, w in terms)
            for s in sector if (s ^ x) in sector
        }
    return entries


def contrast_nonzero(entries, x, pairs):
    used = 0
    for d in pairs:
        mask = abs(d)
        require(0 < mask < 4096 and mask.bit_count() == 2 and not (mask & used), "Invalid pair")
        require(mask < 64 or not (mask & 63), "Pair crosses spin blocks")
        require((x & mask) in (0, mask) and (d > 0 or (x & mask) == mask), "Invalid pair type")
        used |= mask
    block = entries[x]
    for s in block:
        if any((s & abs(d)).bit_count() != 1 for d in pairs):
            continue
        terms = [(s, 1)]
        for d in pairs:
            terms += [(v ^ abs(d), -a if d > 0 else a) for v, a in terms]
        if sum(a * block[v] for v, a in terms):
            return True
    return False


def determinant(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def verify_orientation(entries, rows):
    expected = set()
    count = 0
    for x in (39, 2496):
        block = entries[x]
        orient = sorted({min(s & x, (s & x) ^ x) for s in block})
        spectators = sorted({s & ~x for s in block})
        require(len(orient) == 3 and len(spectators) == 15, "Unexpected orientation geometry")
        directions = {}
        for y in range(4096):
            if y & ~x or y.bit_count() % 2:
                continue
            vector = [(-1) ** ((o & y).bit_count() % 2) for o in orient]
            directions[y] = tuple(a * vector[0] for a in vector)
        distinct = sorted(set(directions.values()))
        require(len(distinct) == 4, "Expected four projective character directions")
        for s in spectators:
            target = tuple(block[s | o] for o in orient)
            require(all(block[s | (o ^ x)] == block[s | o] for o in orient), "Asymmetric transition")
            for a, b in combinations(distinct, 2):
                require(determinant(a, b, target) != 0, "Energy lies in span of two directions")
                count += 1
        expected.add((x, tuple(sorted(directions)), (), 3))
        for excluded in distinct:
            expected.add((x, tuple(sorted(y for y, v in directions.items() if v != excluded)), (), 2))
    actual = {(x, tuple(ys), tuple(ds), need) for x, ys, ds, need in rows}
    require(len(actual) == len(rows) == 10 and actual == expected, "Unsupported multicover demand")
    return count


def compare_all_settings(packet, entries):
    contrasts = json.loads(packet.read("contrasts.json"))
    ranks = json.loads(packet.read("orientation.json"))
    determinants = verify_orientation(entries, ranks)
    raw = packet.read("settings.bin")
    m, n, blocks = struct.unpack_from("<III", raw)
    require((m, n, blocks) == (1187, 1596, 19), "Unexpected incidence dimensions")
    require(m == len(contrasts) + len(ranks), "Missing incidence rows")
    data = np.frombuffer(raw[12:], dtype=[("id", "<u4"), ("mask", "<u8", (blocks,))])
    ids = data["id"].copy()
    require(len(ids) == len(set(map(int, ids))) == n and ids.max() < 3**12, "Bad retained settings")
    bits = data["mask"].copy().view(np.uint8).reshape(n, -1)
    incidence = np.unpackbits(bits, axis=1, bitorder="little")[:, :m].T.copy()
    owners = np.frombuffer(packet.read("dominating.bin"), dtype="<u4")
    require(len(owners) == 3**12 and owners.max() < n, "Invalid dominance mapping")

    code = np.arange(3**12, dtype=np.int32)
    y = np.zeros_like(code)
    z = np.zeros_like(code)
    for i in range(12):
        digit = code % 3
        code //= 3
        y |= (digit == 1).astype(np.int32) << i
        z |= (digit == 2).astype(np.int32) << i
    parity = np.array([k.bit_count() % 2 for k in range(4096)], dtype=np.uint8)
    for i in range(m):
        if i < len(contrasts):
            x, pairs = contrasts[i]
            require(contrast_nonzero(entries, x, pairs), "Functional annihilates actual energy")
            physical = ((z & x) == 0) & (parity[y & x] == 0)
            for d in pairs:
                mask = abs(d)
                physical &= ((parity[y & mask] == int(d > 0)) if (x & mask) else (z & mask) != 0)
        else:
            x, eligible_y, _, _ = ranks[i - len(contrasts)]
            physical = ((z & x) == 0) & np.isin(y & x, eligible_y)
        require(np.array_equal(physical[ids], incidence[i]), "Retained setting incidence mismatch")
        require(np.all(incidence[i, owners[physical]]), "Dominance fails for a physical setting")
    demands = np.array([1] * len(contrasts) + [r[-1] for r in ranks], dtype=np.int64)
    print(f"Checked {len(contrasts):,} energy contrasts, {determinants} determinants, "
          f"and all {3**12:,} settings against {n:,} retained patterns.", flush=True)
    return incidence, ids, demands


def verify_branches(proof, A, ids, initial):
    stats = Counter()
    row_count = A.shape[0]
    all_columns = np.arange(len(ids))

    def price(active, needed, slots, weights):
        require(len({i for i, w in weights}) == len(weights), "Duplicate weight")
        require(all(type(i) is int and 0 <= i < row_count and needed[i] > 0
                    and type(w) is int and w > 0 for i, w in weights), "Invalid integer weight")
        total = sum(int(needed[i]) * w for i, w in weights)
        require(0 < total < 2**48 and len(active) != 0, "Empty or overflowing pricing problem")
        loads = np.zeros(len(active), dtype=np.int64)
        for i, w in weights:
            loads += A[i, active].astype(np.int64) * w
        cap = int(loads.max())
        stats["pricings"] += 1
        return total > slots * cap, active[loads >= total - (slots - 1) * cap]

    def branch(node, active, needed, slots):
        stats["nodes"] += 1
        for weights in node["prices"]:
            if not len(active):
                return
            closed, active = price(active, needed, slots, weights)
            if closed:
                return
        if not len(active):
            return
        if "missing" in node:
            r = node["missing"]
            require(0 <= r < row_count and needed[r] > 0 and not A[r, active].any(), "False empty row")
            return
        r = node["row"]
        require(0 <= r < row_count and needed[r] > 0, "Branch on a satisfied row")
        options = active[A[r, active] != 0]
        if slots == 1:
            require(all(np.any(needed > A[:, j]) for j in options), "An allowed setting completes the cover")
            return
        children = node["children"]
        require([q for q, child in children] == ids[options].tolist(), "Missing or reordered child")
        for j, (_, child) in zip(options, children):
            # The chosen setting stays eligible. Only earlier siblings are excluded.
            remaining = np.maximum(0, needed - A[:, j].astype(np.int64))
            branch(child, active, remaining, slots - 1)
            active = active[active != j]

    root = proof["root"]
    closed, active = price(all_columns, initial, 10, root["weights"])
    require(not closed and 0 <= root["row"] < row_count, "Unexpected root")
    options = active[A[root["row"], active] != 0]
    expected = ids[options].tolist()
    require(root["basis_choices"] == expected, "Incomplete root choices")
    require(set(proof["branches"]) == {str(q) for q in expected}, "Missing root proof")
    for j in options:
        remaining = np.maximum(0, initial - A[:, j].astype(np.int64))
        branch(proof["branches"][str(ids[j])], active, remaining, 9)
        active = active[active != j]
    print(f"Excluded ten settings in {len(options)} cases, {stats['nodes']:,} proof nodes "
          f"and {stats['pricings']:,} integer pricing checks.")


def main():
    entries = read_hamiltonian()
    path = HERE / "certificate.zip"
    require(sha256(path.read_bytes()).hexdigest() == PACKET_SHA, "Certificate digest mismatch")
    with ZipFile(path) as packet:
        incidence, ids, demands = compare_all_settings(packet, entries)
        verify_branches(json.loads(packet.read("proof.json")), incidence, ids, demands)
    print("Exact minimum for the archived LiH energy on the specified sector: 11 local Pauli settings.")


if __name__ == "__main__":
    main()
