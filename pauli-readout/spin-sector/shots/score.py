"""Score previously frozen estimators using full-space covariances, including leakage amplitudes."""

import os

for key in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ[key] = "2"
import numpy as np
import scipy.linalg as la
from freeze import BUDGET


def hcolumns(terms, sector, ids, par):
    cols = np.arange(len(sector))
    matrix = np.zeros((len(ids), len(sector)))
    for (x, z), c in terms.items():
        assert (x & z).bit_count() % 2 == 0
        matrix[sector ^ x, cols] += (
            float(c) * (-1) ** ((x & z).bit_count() // 2) * par[sector & z]
        )
    return matrix


def ground(terms, n, e):
    ids = np.arange(1 << n, dtype=np.int32)
    pop = np.array([int(i).bit_count() for i in ids])
    par = (1 - 2 * (pop % 2)).astype(np.int8)
    s = n // 2
    up, down = pop[ids & ((1 << s) - 1)], pop[ids >> s]
    energy = {}
    for k in range(max(0, 2 * e - s), min(s, 2 * e) + 1):
        sec = ids[(up == k) & (down == 2 * e - k)]
        cols = hcolumns(terms, sec, ids, par)
        matrix = cols[sec].copy()
        cols[sec] = 0
        assert np.max(abs(cols)) < 1e-12
        eg, v = la.eigh(matrix, subset_by_index=(0, 0))
        energy[k] = float(eg[0])
        if k == e:
            sector = sec.copy()
            src = matrix.copy()
            psi = np.zeros(len(ids))
            psi[sector] = v[:, 0]
            residual = float(la.norm(matrix @ v[:, 0] - eg[0] * v[:, 0]))
    assert energy[e] < min(v for k, v in energy.items() if k != e)
    assert residual < 1e-10
    raised = np.zeros(len(ids))
    for k in range(s):
        a, b = 1 << k, 1 << (k + s)
        ii = ids[((ids & a) == 0) & ((ids & b) != 0)]
        raised[ii ^ a ^ b] += psi[ii] * par[ii & (a - 1)] * par[ii & (b - 1)]
    spin2 = float(raised @ raised)
    assert spin2 < 1e-18
    return (
        ids,
        par,
        sector,
        src,
        psi,
        dict(energy_by_spin_up=energy, spin_squared=spin2, residual=residual),
    )


def walsh(coeff):
    out = coeff.copy()
    half = 1
    while half < len(out):
        grid = out.reshape(-1, 2, half)
        a = grid[:, 0, :].copy()
        b = grid[:, 1, :].copy()
        grid[:, 0, :] = a + b
        grid[:, 1, :] = a - b
        half *= 2
    return out


def score(terms, arr, ids, par, sector, src, psi):
    putative = {}
    means = []
    variances = []
    maxborn = 0.0
    psi0 = psi[sector]
    for i, basis in enumerate(arr["bases"]):
        first, last = arr["indptr"][i : i + 2]
        x, z, c = (arr[key][first:last] for key in ("x", "z", "c"))
        action = np.zeros(len(ids))
        spectrum = np.zeros(len(ids))
        for a, b, cf in zip(x, z, c, strict=True):
            a, b = int(a), int(b)
            assert (a & b).bit_count() % 2 == 0
            signs = (-1) ** ((a & b).bit_count() // 2) * par[sector & b]
            action[sector ^ a] += cf * signs * psi0
            spectrum[a | b] += cf
            putative[a, b] = putative.get((a, b), 0.0) + cf
        mean = float(psi0 @ action[sector])
        action -= mean * psi
        # Full-space norm; projecting this vector before the norm would erase measurement noise.
        var = float(action @ action)
        state = psi.astype(complex)
        for k, axis in enumerate(basis):
            if axis == "Z":
                continue
            a = state.reshape(-1, 2, 1 << k)
            u = a[:, 0, :].copy()
            v = a[:, 1, :].copy()
            if axis == "Y":
                v *= -1j
            a[:, 0, :] = (u + v) / np.sqrt(2)
            a[:, 1, :] = (u - v) / np.sqrt(2)
        prob = abs(state) ** 2
        scores = walsh(spectrum)
        m = prob @ scores
        v = prob @ ((scores - m) ** 2)
        maxborn = max(maxborn, abs(mean - m), abs(var - v))
        means.append(mean)
        variances.append(var)
    putative[0, 0] = putative.get((0, 0), 0.0) + arr["constant"].item()
    recorded = hcolumns(putative, sector, ids, par)
    matrix_err = float(np.max(abs(recorded[sector] - src)))
    assert matrix_err < 1e-11 and maxborn < 1e-10
    out = dict(
        full_sector_operator_error=matrix_err,
        maximum_born_mean_or_variance_error=float(maxborn),
        estimator_mean=float(sum(means) + arr["constant"]),
        sector_state_energy=float(psi0 @ src @ psi0),
        policies={},
    )
    assert abs(out["estimator_mean"] - out["sector_state_energy"]) < 1e-11
    for name in ("uniform", "coefficient_only"):
        n = arr[name]
        assert n.sum() == BUDGET and n.min() >= 1
        V = float(np.sum(variances / n))
        out["policies"][name] = dict(
            variance_hartree_squared=V, rmse_mhartree=1000 * np.sqrt(V)
        )
    # A signed-equivalence estimator need only be unbiased for states supported on the selected sector.
    recorded[sector] = 0
    out["largest_off_sector_matrix_element_from_in_sector_input"] = float(
        np.max(abs(recorded))
    )
    out["off_sector_norm_on_ground_state"] = float(la.norm(recorded @ psi0))
    diagonal = np.zeros(len(ids))
    for key in set(putative).union(terms):
        x, z = key
        if x == 0:
            diagonal += (putative.get(key, 0.0) - float(terms.get(key, 0))) * par[
                ids & z
            ]
    total_e = int(sector[0]).bit_count()
    same_neutral_count = np.array([int(i).bit_count() == total_e for i in ids])
    same_neutral_count[sector] = False
    out["max_diagonal_bias_wrong_spin_but_same_electron_count"] = float(
        np.max(abs(diagonal[same_neutral_count]))
    )
    return out
