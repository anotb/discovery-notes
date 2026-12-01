"""Verify the signed term assignments and explicit leakage witnesses for the 14/36 schedules."""

import argparse
import gzip
import importlib.util
import json
import math
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parent.parent
CASES = {
    "LiH": (
        2,
        14,
        (2055, 2086),
        (330, 960),
        "15694399677286758617/25000000000000000000",
        "16416936354121937/250000000000000000",
    ),
    "H2O": (
        5,
        36,
        (13535, 13565),
        (4085, 2815),
        "2064416732300650553/2500000000000000000",
        "47652170230346999/250000000000000000",
    ),
}


def masks(w):
    return tuple(
        sum(1 << i for i, c in enumerate(w) if c in letters) for letters in ("XY", "YZ")
    )


def phase(x, z, s):
    """Exponent of i in the matrix element from s to s xor x."""
    return ((x & z).bit_count() + 2 * (s & z).bit_count()) % 4


def sector(s, n):
    return (s & ((1 << n) - 1)).bit_count(), (s >> n).bit_count()


def variance_check(table, words, rows, states, bases):
    """Ideal exact-ground-state variance, including action outside the sector."""
    import numpy as np

    qubits = len(words[0])
    states = np.array(states, dtype=int)
    lookup = np.full(1 << qubits, -1, dtype=int)
    lookup[states] = np.arange(len(states))
    parity = np.array([1 - 2 * (b.bit_count() % 2) for b in range(1 << qubits)])
    hamiltonian = np.zeros((len(states), len(states)), complex)
    groups = [defaultdict(float) for _ in bases]
    constant = 0.0
    for word, (j, rep, sign) in zip(words, rows):
        c = float(table[word])
        x, z = masks(word)
        good = lookup[states ^ x] >= 0
        s = states[good]
        amplitude = 1j ** ((x & z).bit_count() % 4) * parity[s & z]
        hamiltonian[lookup[s ^ x], lookup[s]] += c * amplitude
        if j == -1:
            constant += c
        else:
            groups[j][rep] += sign * c
    assert np.allclose(hamiltonian, hamiltonian.conj().T)
    eigenvalues, eigenvectors = np.linalg.eigh(hamiltonian)
    gs = eigenvectors[:, 0]
    total = constant
    variances, masses = [], []
    for group in groups:
        acted = np.zeros(1 << qubits, complex)
        for word, c in group.items():
            x, z = masks(word)
            acted[states ^ x] += (
                c * (1j ** ((x & z).bit_count() % 4)) * parity[states & z] * gs
            )
        mu = np.vdot(gs, acted[states])
        total += mu.real
        variance = np.vdot(acted, acted).real - abs(mu) ** 2
        assert variance >= -1e-12 and abs(mu.imag) < 1e-12
        variances.append(max(0.0, variance))
        masses.append(sum(map(abs, group.values())))
    assert abs(total - eigenvalues[0]) < 1e-10 and min(masses) > 0
    equal = len(groups) * sum(variances)
    mass = sum(masses) * sum(v / w for v, w in zip(variances, masses))
    print(
        f"  Fixed one-setting-per-word estimator, variance times total shots: equal {equal:.4f}, coefficient-only {mass:.4f} Ha²."
    )


def verify(mol, rows, archive, score):
    e, number, wrong, across, wrong_value, across_value = CASES[mol]
    manifest = json.loads((PACKAGE / "inputs/manifest.json").read_text())[mol + "JW"]
    raw = (PACKAGE / "inputs" / (mol + "JW.txt")).read_bytes()
    assert sha256(raw).hexdigest() == manifest["words_sha256"]
    words = raw.decode("ascii").splitlines()
    n = len(words[0]) // 2
    bases = json.loads((HERE.parent / "shots" / (mol + "-sector.json")).read_text())[
        "settings"
    ]
    assert len(bases) == number and len(rows) == len(words)
    states = [s for s in range(1 << (2 * n)) if sector(s, n) == (e, e)]
    negative = tested = 0
    for w, (j, v, sign) in zip(words, rows):
        assert sign in (-1, 1) and len(v) == 2 * n and set(v) <= set("IXYZ")
        if j == -1:
            assert set(w + v) == {"I"}
        else:
            assert 0 <= j < len(bases) and all(
                a == "I" or a == b for a, b in zip(v, bases[j])
            )
        x, z = masks(w)
        y, t = masks(v)
        assert x == y
        for s in states:
            if sector(s ^ x, n) == (e, e):
                assert (phase(x, z, s) - phase(y, t, s)) % 4 == (2 if sign < 0 else 0)
                tested += 1
        negative += sign < 0
    print(
        f"{mol}: {number} settings, {tested} nonzero sector entries, {negative} negative source assignments."
    )
    if archive is None:
        return
    # The shared loader accepts either the authors' RAR or an extracted directory
    # and verifies the original coefficient-file hash before reading it.
    spec = importlib.util.spec_from_file_location(
        "bravyi_source", PACKAGE / "encodings/verify.py"
    )
    data = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(data)
    table = data.table(archive, mol, mol + "JW.txt", manifest["original_sha256"])
    d = defaultdict(Fraction)
    for w, (_, v, sign) in zip(words, rows):
        c = Fraction(table[w])
        d[w] += c
        d[v] -= sign * c

    def matrix(s, t):
        re = Fraction()
        im = Fraction()
        for w, c in d.items():
            x, z = masks(w)
            if x != s ^ t:
                continue
            k = phase(x, z, s)
            if k % 2:
                im += c * (1 if k == 1 else -1)
            else:
                re += c * (1 if k == 0 else -1)
        assert im == 0
        return re

    u, v = wrong
    a, b = across
    assert sector(u, n) == sector(v, n) != sector(a, n) == (e, e)
    assert sector(b, n) != (e, e)
    assert all(sum(sector(s, n)) == 2 * e for s in (a, b, u, v))
    assert all(matrix(s, s) == 0 for s in (a, b, u, v))
    incorrect = abs(matrix(u, v))
    interference = abs(matrix(a, b))
    assert incorrect == Fraction(wrong_value) and interference == Fraction(across_value)
    print(
        f"{mol}: 1% wrong-sector mixture gives {10 * float(incorrect):.4f} mHa bias; "
        f"1% coherent population gives {2000 * math.sqrt(0.99 * 0.01) * float(interference):.4f} mHa."
    )
    if score:
        variance_check(table, words, rows, states, bases)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--source",
        type=Path,
        help="original Bravyi archive or extracted coefficient directory",
    )
    ap.add_argument(
        "--variance",
        action="store_true",
        help="use NumPy to score the single-assignment estimator on the sector ground state",
    )
    args = ap.parse_args()
    if args.variance and args.source is None:
        ap.error("--variance requires --source")
    # On the complex one-particle state (|10>+i|01>)/sqrt(2), XY and YX
    # have opposite means. Computing one off-diagonal phase checks this sign.
    assert phase(*masks("XY"), 1) == 1 and phase(*masks("YX"), 1) == 3
    recipes = json.loads(
        gzip.decompress((HERE / "single-representative.json.gz").read_bytes())
    )
    for name in CASES:
        verify(name, recipes[name], args.source, args.variance)


if __name__ == "__main__":
    main()
