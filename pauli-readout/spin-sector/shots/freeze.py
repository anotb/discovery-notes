"""Choose measurement substitutions and integer allocations without a statevector."""

import os

for key in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ[key] = "2"
from collections import defaultdict
from fractions import Fraction
from functools import cache
from pathlib import Path
import hashlib, json, importlib.util
import numpy as np

HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parent.parent
loader = importlib.util.spec_from_file_location(
    "source_archive_reader", PACKAGE / "encodings/verify.py"
)
archive = importlib.util.module_from_spec(loader)
loader.loader.exec_module(archive)
BUDGET = 1_000_000


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def masks(w):
    return tuple(
        sum(1 << i for i, v in enumerate(w) if v in axes) for axes in ("XY", "ZY")
    )


def read(mol, source):
    manifest = json.loads((PACKAGE / "inputs/manifest.json").read_bytes())
    table = archive.table(
        source, mol, mol + "JW.txt", manifest[mol + "JW"]["original_sha256"]
    )
    return {masks(w): Fraction(c) for w, c in table.items()}, len(next(iter(table)))


@cache
def sector_inputs(n, e):
    low = (1 << (n // 2)) - 1
    return [
        b
        for b in range(1 << n)
        if (b & low).bit_count() == (b >> (n // 2)).bit_count() == e
    ]


@cache
def symmetries(x, n, e):
    """Derive the Z-mask nullspace directly from all fixed-sector transitions."""
    inputs = sector_inputs(n, e)
    members = set(inputs)
    allowed = [b for b in inputs if (b ^ x) in members]
    if not allowed:
        return (), 0
    ref = allowed[0]
    pivots = {}
    for b in allowed[1:]:
        row = b ^ ref
        while row:
            pivot = row.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
    differences = [0]
    for bit in range(n):
        if bit in pivots:
            continue
        vec = 1 << bit
        for pivot, row in sorted(pivots.items()):
            if (vec & row).bit_count() % 2:
                vec |= 1 << pivot
        differences += [old ^ vec for old in differences]
    return differences, ref


def relative_sign(x, z, target, ref):
    phase = (
        (x & z).bit_count()
        - (x & target).bit_count()
        + 2 * ((z ^ target) & ref).bit_count()
    ) % 4
    assert phase in (0, 2)
    return 1 if phase == 0 else -1


def fixed_alloc(l1):
    l1 = np.asarray(l1)
    v = l1 * l1
    n = np.maximum(1, np.floor(BUDGET * l1 / sum(l1))).astype("int64")

    def loss():
        arr = np.full(len(n), np.inf)
        ok = n > 1
        arr[ok] = v[ok] / (n[ok] * (n[ok] - 1.0))
        return arr

    while n.sum() < BUDGET:
        n[np.argmax(v / (n * (n + 1.0)))] += 1
    while n.sum() > BUDGET:
        n[np.argmin(loss())] -= 1
    while True:
        gains = v / (n * (n + 1.0))
        costs = loss()
        i, j = np.argmax(gains), np.argmin(costs)
        if gains[i] <= costs[j] + 1e-25:
            break
        n[i] += 1
        n[j] -= 1
    assert n.sum() == BUDGET
    return n


def build(mol, table, n, bases, kind):
    e = {"LiH": 2, "H2O": 5}[mol]
    s = n // 2
    spin = (1 << s) - 1
    ids = np.arange(1 << n)
    pop = np.array([i.bit_count() for i in range(1 << n)])
    sect = ids[(pop[ids & spin] == e) & (pop[ids >> s] == e)]

    @cache
    def transitions(x):
        post = sect ^ x
        return sect[(pop[post & spin] == e) & (pop[post >> s] == e)]

    @cache
    def orbit(x, z):
        if kind == "literal":
            return [(z, 1)]
        shifts, ref = symmetries(x, n, e)
        return [
            (zz, relative_sign(x, z, zz, ref))
            for zz in sorted(set(z ^ d for d in shifts))
        ]

    def check(x, z, zz, sgn):
        allowed = transitions(x)
        assert len(allowed)
        # Independent integer verification of the phase on every in-sector transition.
        delta = (x & z).bit_count() - (x & zz).bit_count() + 2 * pop[allowed & (z ^ zz)]
        assert np.all((delta - (2 if sgn == -1 else 0)) % 4 == 0)

    terms = defaultdict(Fraction)
    sources = defaultdict(list)
    dropped_zero_projection = 0
    for (x, z), c in table.items():
        alternatives = orbit(x, z)
        if not alternatives:
            assert len(transitions(x)) == 0
            dropped_zero_projection += 1
            continue
        zz, sgn = alternatives[0]
        if kind != "literal":
            check(x, z, zz, sgn)
        terms[x, zz] += c * sgn
        sources[x, zz].append(c * sgn)
    constant = terms.pop((0, 0), Fraction(0))
    source_l1 = float(sum(abs(v) for k, v in table.items() if k != (0, 0)))
    class_l1 = float(sum(abs(c) for c in terms.values()))
    cancellations = sum(
        abs(c) < sum(abs(v) for v in sources[k]) for k, c in terms.items()
    )
    basis_masks = [masks(b) for b in bases]
    bundles = [defaultdict(Fraction) for _ in bases]
    equivalents_used = 0
    negative = 0
    for (x, z), coef in sorted(terms.items()):
        if not coef:
            continue
        alternatives = orbit(x, z)
        found = []
        for b, (bx, bz) in enumerate(basis_masks):
            if x & ~bx:
                continue
            hits = [
                (zz, sgn)
                for zz, sgn in alternatives
                if not (zz & ~bz) and not (x & (zz ^ bz)) and not (zz & bx & ~x)
            ]
            if hits:
                if kind == "shortest":
                    hits = [min(hits, key=lambda p: ((x | p[0]).bit_count(), p[0]))]
                found.append((b, hits))
        assert found, (x, z)
        for b, hits in found:
            f = coef / (len(found) * len(hits))
            for zz, sgn in hits:
                if kind != "literal":
                    check(x, z, zz, sgn)
                bundles[b][x, zz] += f * sgn
                negative += int(sgn == -1)
                equivalents_used += 1
    x, z, c, indptr = [], [], [], [0]
    for basis, terms_g in zip(bases, bundles, strict=True):
        for (a, b), val in sorted(terms_g.items()):
            if val:
                literal = "".join(
                    "IXZY"[((a >> k) & 1) + 2 * ((b >> k) & 1)] for k in range(n)
                )
                assert all(t == "I" or t == y for t, y in zip(literal, basis))
                x.append(a)
                z.append(b)
                c.append(float(val))
        indptr.append(len(x))
    l1 = [sum(abs(v) for v in c[a:b]) for a, b in zip(indptr[:-1], indptr[1:])]
    uniform = np.full(len(bases), BUDGET // len(bases))
    uniform[: BUDGET % len(bases)] += 1
    return dict(
        x=np.array(x, dtype=np.int32),
        z=np.array(z, dtype=np.int32),
        c=np.array(c),
        indptr=np.array(indptr),
        constant=np.array(float(constant)),
        bases=np.array(bases),
        uniform=uniform,
        coefficient_only=fixed_alloc(l1),
    ), dict(
        nonzero_classes=sum(bool(c) for c in terms.values()),
        dropped_zero_projection=dropped_zero_projection,
        constant=str(constant),
        source_nonconstant_l1=source_l1,
        class_nonconstant_l1=class_l1,
        classes_with_opposite_sign_cancellation=cancellations,
        zeroed_classes=sum(not c for c in terms.values()),
        negative_selected_signs=negative,
        representative_uses=equivalents_used,
    )


def rebuild_and_check(mol, terms, n, label, frozen):
    _, schedule, method = label.split("-")
    source = HERE / f"{mol}-{schedule}.json"
    assert digest(source) == frozen["schedule_sha256"]
    data = json.loads(source.read_bytes())
    bases = data.get("bases", data.get("settings"))
    rebuilt, info = build(mol, terms, n, bases, method)
    assert all(frozen[k] == v for k, v in info.items())
    p = HERE / (label + ".npz")
    assert digest(p) == frozen["estimator_sha256"]
    with np.load(p, allow_pickle=False) as z:
        assert set(z.files) == set(rebuilt)
        assert all(np.array_equal(z[key], arr) for key, arr in rebuilt.items())
    return rebuilt
