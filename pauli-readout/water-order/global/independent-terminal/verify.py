"""Verify terminal witnesses and transported Pauli supports using occupation-space fermionic signs."""

import argparse
import gzip
import json
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
from struct import iter_unpack

import numpy as np

HERE = Path(__file__).resolve().parent
GLOBAL = HERE.parent
DATA = GLOBAL.parent.parent
N = 14
BITS = 1 << np.arange(N, dtype=np.uint16)
OCC = np.arange(1 << N, dtype=np.uint16)
PARITY = np.array([v.bit_count() % 2 for v in range(1 << N)], dtype=np.uint16)


def fock(order, x, z):
    """Transformed Z masks, retaining old mode names for each wire."""
    assert sorted(order) == list(range(N))
    destination = np.argsort(order)
    sign = np.zeros(len(OCC), dtype=np.uint16)
    for j, pos in enumerate(destination):
        # Append occupied orbital j to all subsets of earlier old orbitals.
        # Each occupied orbital mapped to its right contributes one inversion.
        count = 1 << j
        passing = int(BITS[:j][destination[:j] > pos].sum())
        sign[count : 2 * count] = sign[:count] ^ PARITY[OCC[:count] & passing]
    out = z.copy()
    for j, bit in enumerate(BITS):
        # Relative Pauli action on the vacuum and one-particle old state j.
        out ^= (sign[x] ^ sign[x ^ bit]) << np.uint16(j)
    return out


def position_support(order, x, z):
    packed = np.zeros(len(x), dtype=np.uint32)
    for new, old in enumerate(order):
        packed |= np.uint32(1 << new) * ((z >> old) & 1)
        packed |= np.uint32(1 << (new + 14)) * ((x >> old) & 1)
    return np.sort(packed)


def terminal(rows, x, z):
    units = 0
    for order, cap, witness in rows:
        assert type(cap) == int and cap > 0
        ids = witness if cap == 1 else [i for i, w in witness]
        assert len(ids) == len(set(ids)) and all(
            type(i) == int and 0 <= i < len(x) for i in ids
        )
        xx = x[ids]
        zz = fock(order, xx, z[ids])
        if cap == 1:
            left, right = np.triu_indices(len(ids), 1)
            assert (
                np.all((xx[left] & zz[right]) ^ (xx[right] & zz[left]))
                and len(ids) >= 322
            )
            units += 1
        else:
            weights = [w for i, w in witness]
            assert (
                all(type(w) == int and w > 0 for w in weights) and sum(weights) < 2**63
            )
            scores = np.zeros((3,) * N, dtype=np.int64)
            for a, b, k in zip(xx.tolist(), zz.tolist(), weights):
                axes = tuple(
                    (slice(None), 0, 2, 1)[((a >> i) & 1) + 2 * ((b >> i) & 1)]
                    for i in range(N)
                )
                scores[axes] += k
            maximum = int(scores.max())
            assert 0 < maximum <= cap and (sum(weights) + maximum - 1) // maximum >= 322
    print(
        f"Verified {units} terminal cliques and {len(rows) - units} integer weight certificates."
    )


def canonical(order):
    order = tuple((v + 7) % 14 for v in order) if order[0] >= 7 else order
    by_label = {}
    for block in ((0, 1, 4), (5, 6), (7, 8, 11), (12, 13)):
        by_label.update(zip((v for v in order if v in block), block))
    return tuple(by_label.get(v, v) for v in order)


def switch_table():
    # Two modes exchange their relative order when the symmetric GF(2)
    # bilinear form specified by 'code' evaluates to one on their parity labels.
    labels = [(int(i < 7), int(i >= 7), int(i in (3, 10))) for i in range(N)]
    tables = []
    for code in range(64):
        rows = [0] * N
        for i in range(N):
            for j in range(i + 1, N):
                val = 0
                for k, (u, v) in enumerate(combinations_with_replacement(range(3), 2)):
                    if code >> k & 1:
                        val ^= labels[i][u] * labels[j][v]
                        if u != v:
                            val ^= labels[i][v] * labels[j][u]
                if val:
                    rows[i] |= 1 << j
                    rows[j] |= 1 << i
        tables.append(rows)
    return tables


def transport(x, z, orders, external):
    buf = gzip.decompress((HERE / "residual-nibbles.gz").read_bytes())
    assert len(buf) == 9767 * 7
    source = [
        tuple(v for c in buf[i : i + 7] for v in (c & 15, c >> 4))
        for i in range(0, len(buf), 7)
    ]
    assert source == sorted(set(source)) and all(canonical(p) == p for p in source)
    if external is not None:
        assert source == sorted(
            tuple(map(int, s.split())) for s in external.read_text().splitlines()
        )
    bridges = list(
        iter_unpack("<BH", gzip.decompress((GLOBAL / "transport.bin.gz").read_bytes()))
    )
    assert len(bridges) == len(source)
    switches = switch_table()
    open_set = set(source)
    used = set()
    rescued = 0
    targets = {}
    for p, (code, index) in zip(source, bridges):
        assert code < 64
        original = [0] * N
        prior = 0
        for v in p:
            original[v] = prior
            prior |= 1 << v
        flipped = [b ^ t for b, t in zip(original, switches[code])]
        q = tuple(sorted(range(N), key=lambda j: flipped[j].bit_count()))
        prior = 0
        for v in q:
            assert flipped[v] == prior
            prior |= 1 << v
        target = canonical(q)
        if index == 65535:
            assert target not in open_set
            rescued += 1
        else:
            assert index < len(orders) and target == orders[index]
            used.add(index)
        a = fock(p, x, z)
        b = fock(q, x, z)
        # For every site and every original term, check that its change can
        # be explained by either identity or a fixed local X/Y interchange.
        delta = a ^ b
        possible_yes = np.bitwise_or.reduce(delta)
        possible_no = np.bitwise_or.reduce(delta ^ x)
        assert not (possible_yes & possible_no)
        if target not in targets:
            targets[target] = position_support(target, x, fock(target, x, z))
        assert np.array_equal(position_support(q, x, b), targets[target])
    assert rescued == 7751 and len(used) == len(orders) == 267
    print(
        f"Verified {rescued} transports to nonresidual orders and {len(source) - rescued} to the 267 representatives."
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--residual",
        type=Path,
        help="compare the archived short orders with replay.cpp's emitted text file",
    )
    args = p.parse_args()
    raw = (DATA / "inputs/H2OJW.txt").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "5032d95a7264f73a2ddb24c22f7a422a0fe76e08172c277c00a612d8e9a535f5"
    )
    words = sorted(set(raw.decode("ascii").splitlines()) - {"I" * N})
    assert len(words) == 1857
    chars = np.array([list(s) for s in words])
    x = (np.isin(chars, ["X", "Y"]) * BITS).sum(axis=1, dtype=np.uint16)
    z = (np.isin(chars, ["Z", "Y"]) * BITS).sum(axis=1, dtype=np.uint16)
    rows = json.loads(gzip.decompress((GLOBAL / "terminal.json.gz").read_bytes()))
    orders = [tuple(r[0]) for r in rows]
    assert len(rows) == len(set(orders)) == 267
    terminal(rows, x, z)
    transport(x, z, orders, args.residual)
    upper = json.loads((GLOBAL.parent / "settings.json").read_text())
    order = upper["spatial_order"] + [v + 7 for v in upper["spatial_order"]]
    ps = position_support(order, x, fock(order, x, z))
    covered = np.zeros(len(x), bool)
    assert len(set(upper["bases"])) == len(upper["bases"]) == 322
    for word in upper["bases"]:
        assert len(word) == N and set(word) <= set("XYZ")
        bx = sum(1 << i for i, a in enumerate(word) if a in "XY")
        bz = sum(1 << i for i, a in enumerate(word) if a in "ZY")
        covered |= (((ps >> N) & bz) ^ ((ps & ((1 << N) - 1)) & bx)) == 0
    assert covered.all()
    print("Verified the 322-setting upper cover.")


if __name__ == "__main__":
    main()
