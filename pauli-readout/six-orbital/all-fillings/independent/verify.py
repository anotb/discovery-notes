"""Independent Slater–Condon and full outcome-probability audit of 36 six-orbital readouts."""

import argparse
import gzip
import json
import math
import os
import zipfile
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement
from pathlib import Path

os.environ.update(OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
import numpy as np

HERE = Path(__file__).resolve().parent
FAMILY = HERE.parent.parent
PACKET = FAMILY / "all-fillings"
PAIR = list(combinations_with_replacement(range(6), 2))
KEYS = [("h", *x) for x in PAIR] + [
    ("v", *p, *q) for p, q in combinations_with_replacement(PAIR, 2)
]
ID = {key: i for i, key in enumerate(KEYS)}
SIGMA = np.array([v.bit_count() % 2 for v in range(4096)], dtype=int)


def eri(p, q, r, s):
    a, b = sorted((tuple(sorted((p, q))), tuple(sorted((r, s)))))
    return ID[("v", *a, *b)]


def determinant_matrices(states):
    """Embed the one-particle matrix and the antisymmetrized pair matrix in exterior powers."""
    d = len(states)
    lookup = {s: i for i, s in enumerate(states)}
    rows = [Counter() for _ in KEYS]
    for col, s in enumerate(states):
        occupied = [i for i in range(12) if s >> i & 1]
        for pos, b in enumerate(occupied):
            common = s ^ (1 << b)
            for a in range(6 * (b // 6), 6 * (b // 6) + 6):
                if common >> a & 1:
                    continue
                t = common | (1 << a)
                row = lookup[t]
                new_pos = (t & ((1 << a) - 1)).bit_count()
                k = ID[("h", *sorted((a % 6, b % 6)))]
                rows[k][row * d + col] += (-1) ** (pos + new_pos)
        for (pos_b, b), (pos_d, dd) in combinations(enumerate(occupied), 2):
            common = s ^ (1 << b) ^ (1 << dd)
            available = [u for u in range(12) if not common >> u & 1]
            for a, c in combinations(available, 2):
                direct = a // 6 == b // 6 and c // 6 == dd // 6
                exchange = a // 6 == dd // 6 and c // 6 == b // 6
                if not (direct or exchange):
                    continue
                t = common | (1 << a) | (1 << c)
                target = lookup[t] * d + col
                sign = (-1) ** (
                    pos_b
                    + pos_d
                    + (t & ((1 << a) - 1)).bit_count()
                    + (t & ((1 << c) - 1)).bit_count()
                )
                if direct:
                    rows[eri(a % 6, b % 6, c % 6, dd % 6)][target] += sign
                if exchange:
                    rows[eri(a % 6, dd % 6, c % 6, b % 6)][target] -= sign
    return [{k: v for k, v in m.items() if v} for m in rows]


def profiles():
    # An extended Hubbard density interaction on six sites transformed to
    # six real orthonormal orbitals produces positive Coulomb Gram data with
    # all eight permutational symmetries. This is a model, not a molecular fit.
    rng = np.random.default_rng(230146)
    spatial = np.arange(6)
    orth, r = np.linalg.qr(rng.normal(size=(6, 6)))
    orth *= np.where(r.diagonal() < 0, -1, 1)
    onsite = rng.normal(size=(6, 6))
    h = orth.T @ ((onsite + onsite.T) / 2) @ orth
    coupling = 1 / (1 + abs(spatial[:, None] - spatial[None, :]))
    assert np.linalg.eigvalsh(coupling).min() > 0
    density = np.stack([orth[:, p] * orth[:, q] for p, q in PAIR], axis=1)
    g = density.T @ coupling @ density
    trial = [h[p, q] for p, q in PAIR] + [
        g[i, j] for i, j in combinations_with_replacement(range(21), 2)
    ]
    original = json.loads(
        gzip.decompress((FAMILY / "lih-integrals.json.gz").read_bytes())
    )
    return np.array([trial, [float.fromhex(w) for w in original["values_hex"]]])


def hadamard(a, bit, normalize=False):
    b = a.reshape(-1, 2, 1 << bit)
    lo = b[:, 0].copy()
    hi = b[:, 1].copy()
    b[:, 0] = lo + hi
    b[:, 1] = lo - hi
    if normalize:
        a /= math.sqrt(2)


def outcome_moments(state, bases):
    """Born probabilities followed by Walsh sums over measured X/Y outcomes."""
    out = []
    for b in bases:
        rotating = state.copy()
        for i, a in enumerate(b):
            if a == "Z":
                continue
            if a == "Y":
                rotating.reshape(-1, 2, 1 << i)[:, 1] *= -1j
            hadamard(rotating, i, True)
        probs = abs(rotating) ** 2
        assert abs(probs.sum() - 1) < 2e-13
        for i, a in enumerate(b):
            if a != "Z":
                hadamard(probs, i)
        out.append(probs)
    return out


def check_sector(data, expected_bases, profile, mol_words):
    n, m = data["sector"]
    ss = [
        s
        for s in range(4096)
        if (s & 63).bit_count() == n and (s >> 6).bit_count() == m
    ]
    d = len(ss)
    lookup = {s: i for i, s in enumerate(ss)}
    bases = data["settings"]
    assert bases == expected_bases
    zsite = [sum(1 << j for j, a in enumerate(b) if a == "Z") for b in bases]
    ysite = [sum(1 << j for j, a in enumerate(b) if a == "Y") for b in bases]
    target = determinant_matrices(ss)

    @cache
    def atom(k, x, t):
        assert (
            0 <= k < len(bases)
            and 0 <= x < 4096
            and 0 <= t < 4096
            and not x & zsite[k]
            and not t & ~zsite[k]
        )
        im = (x & ysite[k]).bit_count() % 4
        assert im % 2 == 0
        return [
            (
                lookup[s ^ x] * d + i,
                1 if (im // 2 + (s & x & ysite[k]).bit_count()) % 2 == 0 else -1,
            )
            for i, s in enumerate(ss)
            if s & zsite[k] == t and s ^ x in lookup
        ]

    rng = np.random.default_rng(36000 + 7 * n + m)
    psi = rng.normal(size=d) + 1j * rng.normal(size=d)
    psi /= np.linalg.norm(psi)
    full = np.zeros(4096, dtype=complex)
    full[ss] = psi
    moment = outcome_moments(full, bases)
    read = []
    fock = []
    assert len(data["recipes"]) == len(KEYS)
    for key, r, matrix in zip(KEYS, data["recipes"], target, strict=True):
        assert tuple(r["integral"]) == key
        den = r["den"]
        assert type(den) == int and den > 0
        residual = {a: den * v for a, v in matrix.items()}
        assert all(matrix.get((a % d) * d + a // d, 0) == v for a, v in matrix.items())
        for k, x, t, v in r["terms"]:
            assert type(v) == int and v
            for a, g in atom(k, x, t):
                residual[a] = residual.get(a, 0) - g * v
        assert not any(residual.values()), (n, m, key)
        read.append(
            math.fsum((v / den) * moment[k][t | x] for k, x, t, v in r["terms"])
        )
        fock.append(
            sum(psi[a // d].conj() * psi[a % d] * v for a, v in matrix.items()).real
        )
    read = np.asarray(read)
    fock = np.asarray(fock)
    trial_error, lih_error = abs(profile @ (read - fock))
    # Check the archive's Pauli coefficients against the integral tensor on
    # every matrix entry. A scalar energy offset is independently observable
    # by comparing diagonal matrices; it cannot be hidden in this test.
    ref = np.zeros((d, d), dtype=float)
    for j, mat in enumerate(target):
        for a, v in mat.items():
            ref[a // d, a % d] += profile[1, j] * v
    actual = np.zeros((d, d), dtype=float)
    svec = np.array(ss)
    idx = np.full(4096, -1)
    idx[ss] = np.arange(d)
    for x, z, sign, weight in mol_words:
        target_id = idx[svec ^ x]
        ok = target_id >= 0
        actual[target_id[ok], np.flatnonzero(ok)] += (
            weight * sign * (1 - 2 * SIGMA[svec[ok] & z])
        )
    drift = np.max(abs(ref - actual))
    return {
        "sector": [n, m],
        "dimension": d,
        "max_born_generator_error": max(abs(read - fock)),
        "trial_error": trial_error,
        "lih_born_error": lih_error,
        "lih_fullmatrix_discrepancy": drift,
        "lih_diagonal_mean_difference": np.trace(actual - ref) / d,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        help="save the sector-by-sector numerical controls as JSON",
    )
    args = parser.parse_args()
    # Two electrons on the same spatial orbital have one on-site Coulomb
    # energy, even though both spin orderings appear in the ordered sum.
    used = [s for s in range(4096) if (s & 63).bit_count() == (s >> 6).bit_count() == 1]
    doubly = determinant_matrices(used)
    pos = used.index(1 | 1 << 6) * (len(used) + 1)
    assert doubly[ID[("h", 0, 0)]][pos] == 2 and doubly[eri(0, 0, 0, 0)][pos] == 1
    used = [s for s in range(64) if s.bit_count() == 2]
    same = determinant_matrices(used)
    pos = used.index(3) * (len(used) + 1)
    assert same[eri(0, 0, 1, 1)][pos] == 1 and same[eri(0, 1, 0, 1)][pos] == -1
    basis = json.loads((PACKET / "settings.json").read_bytes())
    assert len(basis) == len(set(basis)) == 36 and all(
        len(x) == 12 and set(x) <= set("XYZ") for x in basis
    )
    prof = profiles()
    row = []
    root = FAMILY.parent
    words = (root / "inputs/LiHJW.txt").read_text().splitlines()
    coeff = json.loads(
        gzip.decompress(
            (root / "spin-sector/energy/universal/coefficients.json.gz").read_bytes()
        )
    )
    mol_words = []
    for w, v in zip(words, coeff, strict=True):
        x = sum(1 << i for i, q in enumerate(w) if q in "XY")
        z = sum(1 << i for i, q in enumerate(w) if q in "YZ")
        assert w.count("Y") % 2 == 0
        mol_words.append((x, z, (-1) ** (w.count("Y") // 2), float(v)))
    with zipfile.ZipFile(PACKET / "recipes.zip") as z:
        for n in range(7):
            for m in range(7):
                data = json.loads(gzip.decompress(z.read(f"recipes-{n}-{m}.json.gz")))
                assert data["sector"] == [n, m]
                row.append(check_sector(data, basis, prof, mol_words))
            print("completed up occupation", n, flush=True)
    out = {
        "real_integrals": 252,
        "sector_count": len(row),
        "exact_matrix_entries": sum(252 * r["dimension"] ** 2 for r in row),
        "worst_generator_Born_error": max(r["max_born_generator_error"] for r in row),
        "worst_random_model_energy_error": max(r["trial_error"] for r in row),
        "worst_LiH_energy_error": max(r["lih_born_error"] for r in row),
        "worst_LiH_vs_Pauli_matrix_discrepancy": max(
            r["lih_fullmatrix_discrepancy"] for r in row
        ),
        "sectors": row,
    }
    print({k: v for k, v in out.items() if k != "sectors"})
    assert out["exact_matrix_entries"] == 215151552
    assert (
        max(
            out[k]
            for k in [
                "worst_generator_Born_error",
                "worst_random_model_energy_error",
                "worst_LiH_energy_error",
                "worst_LiH_vs_Pauli_matrix_discrepancy",
            ]
        )
        < 1e-10
    )
    if args.output:
        args.output.write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
