"""Verify complete complex 2-RDM readout using determinant deletion maps and full Born outcomes."""

import argparse
import gzip
import json
import math
import os
from collections import defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement
from pathlib import Path

os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
import numpy as np

MODES = 12
STATES = [s for s in range(4096) if (s & 63).bit_count() == (s >> 6).bit_count() == 2]
SINDEX = {s: i for i, s in enumerate(STATES)}
PAIRS = list(combinations(range(MODES), 2))
PIDS = {p: i for i, p in enumerate(PAIRS)}


def spin(label):
    return sum(j >= 6 for j in label)


def gram_maps(labels):
    """Columns of the annihilated state, represented by signed determinant deletions."""
    maps = {q: {} for q in labels}
    for s in STATES:
        occupied = [j for j in range(MODES) if s >> j & 1]
        for q in labels:
            if not set(q) <= set(occupied):
                continue
            position = [occupied.index(j) for j in q]
            # Successive prior deletions shift each later occupied position by one.
            sign = (-1) ** sum(p - k for k, p in enumerate(position))
            rest = s ^ sum(1 << j for j in q)
            maps[q][rest] = (SINDEX[s], sign)
    return maps


def gram(state, labels, maps):
    rest = sorted({r for q in labels for r in maps[q]})
    by_id = {r: i for i, r in enumerate(rest)}
    v = np.zeros((len(rest), len(labels)), complex)
    for k, q in enumerate(labels):
        for r, (s, sign) in maps[q].items():
            v[by_id[r], k] = sign * state[s]
    return v.conj().T @ v


def signed_pair(i, j):
    if i == j:
        return None, 0
    return (PIDS[min(i, j), max(i, j)], 1 if i < j else -1)


def contraction(two, contracting_modes, divisor):
    """Antisymmetric extension of an unordered-pair matrix followed by contraction."""
    one = np.zeros((MODES, MODES), complex)
    for p, r in np.ndindex(MODES, MODES):
        for q in contracting_modes:
            a, sa = signed_pair(p, q)
            b, sb = signed_pair(r, q)
            if sa and sb:
                one[p, r] += sa * sb * two[a, b] / divisor
    return one


def full_means(settings, wave):
    """Rotate all 4,096 amplitudes; sum the observed bitstring probabilities with parity signs."""
    ans = []
    norm = 1 / np.sqrt(2)
    transform = {
        "X": np.array([[1, 1], [1, -1]], complex) * norm,
        "Y": np.array([[1, -1j], [1, 1j]], complex) * norm,
    }
    for b in settings:
        amps = np.zeros(4096, complex)
        amps[STATES] = wave
        for i, q in enumerate(b):
            if q == "Z":
                continue
            t = amps.reshape(-1, 2, 1 << i)
            amps = np.einsum("ab,sbt->sat", transform[q], t).reshape(-1)
        probs = abs(amps) ** 2
        assert abs(probs.sum() - 1) < 1e-12
        moment = probs.copy()
        for i, q in enumerate(b):
            if q == "Z":
                continue
            a = moment.reshape(-1, 2, 1 << i)
            lo = a[:, 0].copy()
            hi = a[:, 1].copy()
            a[:, 0] = lo + hi
            a[:, 1] = lo - hi
        ans.append(moment)
    return ans


def run(packet):
    data = json.loads(gzip.decompress(packet.read_bytes()))
    bases = data["settings"]
    assert len(bases) == len(set(bases)) and all(
        len(b) == 12 and set(b) <= set("XYZ") for b in bases
    )
    assert data["sector"] == [2, 2]
    singles = [(i,) for i in range(MODES)]
    maps = gram_maps(PAIRS + singles)
    d = len(STATES)
    labels = {**PIDS, **{q: i for i, q in enumerate(singles)}}
    expected = {
        (a, b, t)
        for space in (PAIRS, singles)
        for a, b in combinations_with_replacement(space, 2)
        if spin(a) == spin(b)
        for t in ((0,) if a == b else (0, 1))
    }
    assert len(expected) == 1818
    rng = np.random.default_rng(621746)
    state = rng.normal(size=d) + 1j * rng.normal(size=d)
    state /= np.linalg.norm(state)
    truth = {1: gram(state, singles, maps), 2: gram(state, PAIRS, maps)}
    assert np.allclose(
        contraction(truth[2], range(MODES), 3), truth[1], rtol=0, atol=1e-13
    )
    read = {1: np.zeros((12, 12), complex), 2: np.zeros((66, 66), complex)}
    moments = full_means(bases, state)

    @cache
    def atom(k, x, t):
        basis = bases[k]
        z = sum(1 << j for j, a in enumerate(basis) if a == "Z")
        y = sum(1 << j for j, a in enumerate(basis) if a == "Y") & x
        assert 0 <= x < 4096 and 0 <= t < 4096 and x & z == 0 and t & ~z == 0
        return [
            (SINDEX[s ^ x] * d + i, (y.bit_count() + 2 * (y & s).bit_count()) % 4)
            for i, s in enumerate(STATES)
            if s & z == t and s ^ x in SINDEX
        ]

    covered = set()
    for raw_a, raw_b, t, den, terms in data["recipes"]:
        a, b = tuple(raw_a), tuple(raw_b)
        key = (a, b, t)
        assert key in expected and key not in covered and type(den) == int and den > 0
        covered.add(key)
        residual = defaultdict(int)
        for rem in maps[a].keys() & maps[b].keys():
            i, g = maps[a][rem]
            j, h = maps[b][rem]
            residual[d * i + j] += den * g * h * (-1 if t else 1)
            residual[d * j + i] += den * g * h
        mean = []
        for k, x, pattern, n in terms:
            assert type(n) == int and n and 0 <= k < len(bases)
            for pos, phase in atom(k, x, pattern):
                assert phase % 2 == t
                residual[pos] -= 2 * n * (1 if phase < 2 else -1)
            mean.append((n / den) * moments[k][pattern | x])
        assert not any(residual.values()), key
        v = math.fsum(mean)
        i, j = labels[a], labels[b]
        r = read[len(a)]
        r[i, j] += v * (1j if t else 1)
        if i != j:
            r[j, i] += v * (-1j if t else 1)
    assert covered == expected
    two, one = read[2], read[1]
    err2 = float(np.max(abs(two - truth[2])))
    err1 = float(np.max(abs(one - truth[1])))
    errc = float(np.max(abs(contraction(two, range(MODES), 3) - one)))
    assert max(err1, err2, errc) < 1e-10
    spins = np.array(list(map(spin, PAIRS)))
    ids = [np.flatnonzero(spins == i) for i in range(3)]
    traces = [float(np.trace(two[np.ix_(group, group)]).real) for group in ids]
    assert [len(g) for g in ids] == [15, 36, 15]
    assert np.allclose(traces, [1.0, 4.0, 1.0]) and abs(one.trace() - 4) < 1e-12
    assert not np.any(truth[2][spins[:, None] != spins[None, :]])
    assert np.linalg.eigvalsh(two).min() > -1e-11
    for spin_index, contracting in enumerate((range(6), range(6, 12))):
        partial = contraction(two, contracting, 1)
        for direction in (0, 1):
            sl = slice(6 * direction, 6 * direction + 6)
            assert np.allclose(
                partial[sl, sl],
                (2 - (direction == spin_index)) * one[sl, sl],
                atol=1e-12,
            )
    assert np.max(abs(truth[2].imag)) > 0.01
    # A known +i phase: the same two spectators on modes 6 and 7 leave the
    # two same-spin pairs (0,1) and (0,2) with identical deletion signs.
    s = (1 << 6) | (1 << 7)
    phase_state = np.zeros(d, complex)
    phase_state[SINDEX[s | 3]] = 1 / np.sqrt(2)
    phase_state[SINDEX[s | 5]] = 1j / np.sqrt(2)
    plus_i = gram(phase_state, PAIRS, maps)[PIDS[0, 1], PIDS[0, 2]]
    assert abs(plus_i - 0.5j) < 1e-14
    phase_moments = full_means(bases, phase_state)
    record = next(e for e in data["recipes"] if e[:3] == [[0, 1], [0, 2], 1])
    measured_i = math.fsum(
        n / record[3] * phase_moments[k][x | t] for k, x, t, n in record[4]
    )
    assert abs(measured_i - 0.5) < 1e-12
    return {
        "settings": len(bases),
        "determinants": d,
        "complete_two_body_coordinates": 1746,
        "complete_one_body_coordinates": 72,
        "full_square_operator_entries_checked": len(covered) * d * d,
        "block_traces": traces,
        "largest_two_body_imaginary_coherence": float(np.max(abs(truth[2].imag))),
        "two_body_Born_error": err2,
        "one_body_Born_error": err1,
        "contraction_max_error": errc,
        "positive_imaginary_control": [float(plus_i.real), float(plus_i.imag)],
        "positive_imaginary_control_Born_readout": measured_i,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "packet",
        type=Path,
        nargs="?",
        default=Path(__file__).resolve().parents[1] / "rdm.json.gz",
    )
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = run(args.packet)
    print(json.dumps(report, indent=2))
    if args.output:
        args.output.write_text(json.dumps(report, indent=2) + "\n")
