"""Statevector controls for the 12-mode LiH measurement schedules."""

import os

for name in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ[name] = "2"

import json
import argparse
from itertools import combinations
from pathlib import Path
import sys
import clarabel
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "encodings"))
from verify import table

IDS = np.arange(4096, dtype=np.int32)
PARITY = np.array([(-1) ** i.bit_count() for i in range(4096)])
BUDGET = 1_000_000


def read_ham(path):
    ll = path.read_text().splitlines()
    return ll[::2], np.array([float(c) for c in ll[1::2]])


def actions(words):
    for word in words:
        x = sum(1 << i for i, c in enumerate(word) if c in "XY")
        z = sum(1 << i for i, c in enumerate(word) if c in "YZ")
        k = word.count("Y")
        assert k % 2 == 0
        yield x, PARITY[z & IDS] * (-1) ** (k // 2)


def hamiltonian(words, coeff):
    # Aggregate overlapping 4096-square transitions by their unique XOR offsets.
    d = {}
    for (x, sgn), c in zip(actions(words), coeff, strict=True):
        if x not in d:
            d[x] = np.zeros(len(IDS))
        d[x] += c * sgn
    rows, cols, vals = [], [], []
    for x, v in d.items():
        nz = np.flatnonzero(v)
        rows.extend(nz ^ x)
        cols.extend(nz)
        vals.extend(v[nz])
    return sp.csr_matrix((vals, (rows, cols)), shape=(4096, 4096))


def occupation_map(order):
    target = np.zeros(4096, dtype=np.int32)
    phase = np.ones(4096, dtype=np.int32)
    for new, old in enumerate(order):
        bit = (IDS >> old) & 1
        target |= bit << new
        for earlier in order[:new]:
            if earlier > old:
                phase *= 1 - 2 * (bit & ((IDS >> earlier) & 1))
    assert len(np.unique(target)) == 4096
    return target, phase


def permuted_paulis(words, coeff, order, target, sign):
    """Reconstruct each Pauli via its signed action on vacuum and singly occupied words."""
    out_words = []
    out_coeff = []
    for w, c, (x, phases) in zip(words, coeff, actions(words), strict=True):
        new_x = int(target[x])
        zero_phase = phases[0] * sign[x]
        z = 0
        for new_bit, old_bit in enumerate(order):
            inp = 1 << old_bit
            amp = phases[inp] * sign[inp] * sign[inp ^ x]
            if amp != zero_phase:
                z |= 1 << new_bit
        out = "".join(
            "IXZY"[((new_x >> k) & 1) + 2 * ((z >> k) & 1)] for k in range(12)
        )
        canonical = (1j) ** out.count("Y")
        scale = zero_phase / canonical
        assert scale in (-1, 1)
        out_words.append(out)
        out_coeff.append(float(scale.real) * c)
    return out_words, np.array(out_coeff)


def rhf(h):
    # Real closed-shell Slater determinant, two optimized spatial orbitals per spin.
    pairs = np.array(list(combinations(range(6), 2)))
    masks = (1 << pairs[:, 0]) | (1 << pairs[:, 1])
    ix = (masks[:, None] | (masks[None, :] << 6)).ravel()
    hs = h[ix][:, ix].toarray()
    ranks = np.argsort(h.diagonal()[masks | (masks << 6)])
    best = None
    for rank in ranks[:3]:
        seeds = pairs[rank]
        rest = np.setdiff1d(np.arange(6), seeds)

        def eval_state(x):
            orbit = np.zeros((6, 2))
            orbit[seeds] = np.eye(2)
            orbit[rest] = x.reshape(4, 2)
            a, b = pairs.T
            minors = orbit[a, 0] * orbit[b, 1] - orbit[a, 1] * orbit[b, 0]
            norm = la.norm(minors)
            u = minors / norm
            v = np.outer(u, u).ravel()
            hv = hs @ v
            energy = float(v @ hv)
            du = 2 * (hv.reshape(15, 15) + hv.reshape(15, 15).T) @ u
            dm = (du - u * (u @ du)) / norm
            grad = np.zeros_like(orbit)
            np.add.at(grad[:, 0], a, dm * orbit[b, 1])
            np.add.at(grad[:, 1], a, -dm * orbit[b, 0])
            np.add.at(grad[:, 0], b, -dm * orbit[a, 1])
            np.add.at(grad[:, 1], b, dm * orbit[a, 0])
            return energy, grad[rest].ravel(), v

        opt = minimize(
            lambda x: eval_state(x)[:2],
            np.zeros(8),
            jac=True,
            method="BFGS",
            options={"gtol": 1e-9, "maxiter": 350},
        )
        e, grad, v = eval_state(opt.x)
        if best is None or e < best[0]:
            best = (e, grad, v)
    energy, grad, v = best
    assert la.norm(grad) < 1e-6
    state = np.zeros(4096)
    state[ix] = v
    return state, energy


def control_states(h):
    pop = np.array([i.bit_count() for i in range(64)])
    nup, ndn = pop[IDS & 63], pop[IDS >> 6]
    r, c = h.nonzero()
    leak = (nup[r] != nup[c]) | (ndn[r] != ndn[c])
    if np.any(leak):
        assert np.max(abs(h[r[leak], c[leak]].A1)) < 1e-13
    # Compare every spin sector of the neutral, four-electron model.
    states = {}
    minima = {}
    for u in range(5):
        ix = np.flatnonzero((nup == u) & (ndn == 4 - u))
        e, v = la.eigh(h[ix][:, ix].toarray(), subset_by_index=[0, 0])
        minima[str(u)] = float(e[0])
        if u == 2:
            state = np.zeros(4096)
            state[ix] = v[:, 0]
            states["ground"] = state
            det = int(ix[np.argmin(h.diagonal()[ix])])
            states["determinant"] = (IDS == det).astype(float)
    assert minima["2"] <= min(minima.values()) + 1e-10
    assert np.linalg.norm(h @ states["ground"] - minima["2"] * states["ground"]) < 1e-10
    return states, minima, det


def spin_squared(state):
    # For S_z=0, <S²> = ||S+ psi||² with S+ = sum_p a†_{p,up} a_{p,down}.
    raised = np.zeros(4096)
    for q in range(6):
        up, down = 1 << q, 1 << (q + 6)
        src = IDS[((IDS & down) != 0) & ((IDS & up) == 0)]
        s = PARITY[(down - 1) & src] * PARITY[(up - 1) & src]
        raised[src ^ up ^ down] += s * state[src]
    return float(raised @ raised)


def coverage(words, bases):
    return [
        np.array(
            [
                i
                for i, w in enumerate(words)
                if all(x == "I" or x == y for x, y in zip(w, b))
            ]
        )
        for b in bases
    ]


def centered_terms(words, state):
    cols = []
    for x, s in actions(words):
        v = np.empty_like(state)
        v[IDS ^ x] = s * state
        cols.append(v)
    raw = np.column_stack(cols)
    mu = state @ raw
    return mu, raw - np.outer(state, mu)


def factors(centered, groups):
    result = []
    for inds in groups:
        v = centered[:, inds]
        v = v[np.any(v != 0, axis=1)]
        if len(v):
            _, s, vh = la.svd(v, full_matrices=False)
            mask = s > 1e-12
            f = s[mask, None] * vh[mask, :]
        else:
            f = np.zeros((0, len(inds)))
        result.append(f)
    return result


def split_opt(c, groups, centered):
    fs = factors(centered, groups)
    offsets = np.r_[0, np.cumsum([len(g) for g in groups])]
    n = int(offsets[-1])
    m = len(groups)
    incidence = sp.csc_matrix(
        (np.ones(n), (np.concatenate(groups), np.arange(n))), shape=(len(c), n)
    )
    eq = sp.hstack((incidence, sp.csc_matrix((len(c), m))))
    d = np.repeat(np.arange(m), [1 + len(f) for f in fs])
    h = np.flatnonzero(np.r_[True, d[1:] != d[:-1]])
    left = sp.block_diag(
        [
            sp.vstack((sp.csc_matrix((1, len(g))), -sp.csc_matrix(f)))
            for g, f in zip(groups, fs)
        ]
    )
    right = sp.csc_matrix((-np.ones(m), (h, np.arange(m))), shape=(len(d), m))
    A = sp.vstack((eq, sp.hstack((left, right))), format="csc")
    cones = [clarabel.ZeroConeT(len(c))] + [
        clarabel.SecondOrderConeT(1 + len(f))
        if len(f)
        else clarabel.NonnegativeConeT(1)
        for f in fs
    ]
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 2
    settings.tol_gap_abs = 1e-9
    settings.tol_gap_rel = 1e-9
    settings.time_limit = 100
    solver = clarabel.DefaultSolver(
        sp.csc_matrix((n + m, n + m)),
        np.r_[np.zeros(n), np.ones(m)],
        A,
        np.r_[c, np.zeros(len(d))],
        cones,
        settings,
    )
    sol = solver.solve()
    if str(sol.status) not in ["Solved", "AlmostSolved"]:
        print(
            "initial solver:",
            sol.status,
            sol.obj_val,
            sol.obj_val_dual,
            sol.r_prim,
            sol.r_dual,
            flush=True,
        )
        settings.direct_solve_method = "qdldl"
        settings.equilibrate_enable = False
        settings.static_regularization_constant = 1e-7
        settings.tol_gap_abs = 1e-8
        settings.tol_gap_rel = 1e-8
        settings.max_step_fraction = 0.96
        sol = clarabel.DefaultSolver(
            sp.csc_matrix((n + m, n + m)),
            np.r_[np.zeros(n), np.ones(m)],
            A,
            np.r_[c, np.zeros(len(d))],
            cones,
            settings,
        ).solve()
    assert str(sol.status) in ["Solved", "AlmostSolved"], (
        str(sol.status),
        sol.obj_val,
        sol.obj_val_dual,
        sol.r_prim,
        sol.r_dual,
    )
    x = np.asarray(sol.x[:n]).copy()
    residual = c - incidence @ x
    # Restore sum of coefficients of every term to roundoff for a feasible estimator.
    x += (residual / np.asarray(incidence.sum(axis=1)).ravel())[np.concatenate(groups)]
    assert np.max(abs(incidence @ x - c)) < 1e-11
    shares = [x[i:j] for i, j in zip(offsets[:-1], offsets[1:])]
    cost = sum(np.linalg.norm(centered[:, g] @ q) for g, q in zip(groups, shares))
    assert abs(cost - sol.obj_val) < 1e-6
    return shares, dict(
        status=str(sol.status),
        solver_primal_sd=sol.obj_val,
        solver_dual_sd=sol.obj_val_dual,
        evaluated_sd=cost,
        iterations=sol.iterations,
        max_input_coefficient_correction=float(max(abs(residual))),
    )


def alloc(sd, shots):
    var = sd * sd
    n = np.maximum(1, np.floor(shots * sd / max(sd.sum(), 1e-30))).astype(int)
    while n.sum() < shots:
        n[np.argmax(var / (n * (n + 1.0)))] += 1
    while n.sum() > shots:
        loss = np.full(len(n), np.inf)
        yes = n > 1
        loss[yes] = var[yes] / (n[yes] * (n[yes] - 1.0))
        n[np.argmin(loss)] -= 1
    while True:
        gain = var / (n * (n + 1.0))
        loss = np.full(len(n), np.inf)
        yes = n > 1
        loss[yes] = var[yes] / (n[yes] * (n[yes] - 1.0))
        i, j = int(np.argmax(gain)), int(np.argmin(loss))
        if gain[i] <= loss[j] + 1e-25:
            break
        n[i] += 1
        n[j] -= 1
    return n


def stats(mu, centered, groups, shares, c0, n=None):
    gs = [centered[:, g] @ a for g, a in zip(groups, shares)]
    sd = np.array([np.linalg.norm(v) for v in gs])
    means = np.array([mu[g] @ a for g, a in zip(groups, shares)])
    if n is None:
        n = alloc(sd, BUDGET)
    assert n.sum() == BUDGET and min(n) >= 1
    var = float(np.sum(sd**2 / n))
    return dict(
        energy=float(c0 + means.sum()),
        asymptotic_variance_coefficient=float(sd.sum() ** 2),
        variance_at_one_million=var,
        rmse_at_one_million_ha=float(np.sqrt(var)),
        uniform_allocation_asymptotic_coefficient=float(len(groups) * sum(sd**2)),
        shots=n.tolist(),
        group_variances=(sd**2).tolist(),
        group_means=means.tolist(),
    )


def direct_check(words, bases, groups, shares, state, expected):
    # Independent measurement in the literal product basis, including every outcome.
    sign = PARITY
    diffs = []
    for bi, (b, g, a) in enumerate(zip(bases, groups, shares)):
        vec = state.astype(complex)
        for bit, axis in enumerate(b):
            if axis == "Z":
                continue
            aa = vec.reshape(-1, 2, 1 << bit)
            x = aa[:, 0, :].copy()
            y = aa[:, 1, :].copy()
            if axis == "Y":
                y *= -1j
            aa[:, 0, :] = (x + y) / np.sqrt(2)
            aa[:, 1, :] = (x - y) / np.sqrt(2)
        p = abs(vec) ** 2
        obs = np.zeros(4096)
        for j, wgt in zip(g, a):
            mask = sum(1 << k for k, ax in enumerate(words[j]) if ax != "I")
            obs += wgt * sign[IDS & mask]
        avg = p @ obs
        var = p @ ((obs - avg) ** 2)
        diffs.append(
            max(
                abs(avg - expected["group_means"][bi]),
                abs(var - expected["group_variances"][bi]),
            )
        )
    assert max(diffs) < 1e-9, max(diffs)
    return float(max(diffs))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "source", type=Path, help="Bravyi et al. RAR or extracted source directory"
    )
    ap.add_argument(
        "--check-signed-file",
        type=Path,
        help="Optional independently supplied signed Pauli expansion",
    )
    ap.add_argument("--output", type=Path, default=HERE / "results.json")
    ap.add_argument(
        "--save-weights",
        type=Path,
        help="Store the coefficient shares as interoperable NumPy arrays",
    )
    ap.add_argument(
        "--fixed-weights",
        type=Path,
        help="Score recorded coefficient shares without reoptimizing",
    )
    args = ap.parse_args()
    wp = [HERE.parent / "certificates" / "LiHJW.json", HERE / "swap.json"]
    order = json.loads(wp[1].read_text())["new_position_to_old_index"]
    target, sign = occupation_map(order)
    manifest = json.loads((HERE.parent / "inputs" / "manifest.json").read_text())[
        "LiHJW"
    ]
    raw = table(args.source, "LiH", "LiHJW.txt", manifest["original_sha256"])
    original = list(raw), np.array([float(v) for v in raw.values()])
    hams = [original, permuted_paulis(*original, order, target, sign)]
    if args.check_signed_file:
        ow, oc = read_ham(args.check_signed_file)
        assert ow == hams[1][0] and np.array_equal(oc, hams[1][1])
    h1, h2 = [hamiltonian(*data) for data in hams]
    diff = h2[target][:, target].multiply(sign[:, None]).multiply(sign[None, :]) - h1
    maxerr = float(abs(diff).max())
    assert maxerr < 1e-12
    states, minima, det = control_states(h1)
    states["rhf"], rhf_energy = rhf(h1)
    spin2 = spin_squared(states["ground"])
    assert spin2 < 1e-15
    unsigned_error = float(abs(h2[target][:, target] - h1).max())
    assert unsigned_error > 0.01
    saved = {}
    fixed = (
        dict(np.load(args.fixed_weights, allow_pickle=False))
        if args.fixed_weights
        else None
    )
    results = dict(
        neutral_spin_sector_minima=minima,
        determinant_occupied=[i for i in range(12) if det >> i & 1],
        min_energy_determinant_hartree=float(h1[det, det]),
        full_hamiltonian_conjugation_error=maxerr,
        unsigned_conjugation_negative_control=unsigned_error,
        ground_spin_squared=spin2,
        rhf_energy_hartree=rhf_energy,
        source_sha256=manifest["original_sha256"],
        orders={},
    )
    for index, label in enumerate(["original", "reordered"]):
        words, coeff = hams[index]
        assert words[0] == "I" * 12
        bases = json.loads(wp[index].read_text())["bases"]
        g = coverage(words[1:], bases)
        ncover = np.bincount(np.concatenate(g), minlength=len(words) - 1)
        assert ncover.min() > 0
        uniform = [coeff[1:][ix] / ncover[ix] for ix in g]
        report = {}
        results["orders"][label] = report
        for sname in ["determinant", "rhf", "ground"]:
            state = states[sname].copy()
            if index:
                state[target] = sign * states[sname]
            mu, centered = centered_terms(words[1:], state)
            key = f"{label}_{sname}"
            if fixed is None:
                opt, info = split_opt(coeff[1:], g, centered)
            else:
                opt = np.split(fixed[key], np.cumsum([len(i) for i in g])[:-1])
                added = np.bincount(
                    np.concatenate(g),
                    weights=np.concatenate(opt),
                    minlength=len(coeff) - 1,
                )
                assert np.max(abs(added - coeff[1:])) < 1e-11
                info = {"source": "fixed weights"}
            saved[key] = np.concatenate(opt)
            exact_energy = float(state @ ((h1 if not index else h2) @ state))
            report[sname] = {}
            case = report[sname]
            case["equal_coefficient_split"] = stats(mu, centered, g, uniform, coeff[0])
            uniform_shots = np.full(len(g), BUDGET // len(g), dtype=int)
            uniform_shots[: BUDGET % len(g)] += 1
            case["equal_split_equal_shots"] = stats(
                mu, centered, g, uniform, coeff[0], uniform_shots
            )
            case["optimized_split"] = stats(mu, centered, g, opt, coeff[0])
            coeff_shots = alloc(np.array([sum(abs(a)) for a in uniform]), BUDGET)
            case["equal_split_coefficient_only_allocation"] = stats(
                mu, centered, g, uniform, coeff[0], coeff_shots
            )
            case["solver"] = info
            case["product_basis_verification_maxerr"] = direct_check(
                words[1:], bases, g, opt, state, case["optimized_split"]
            )
            if sname == "rhf":
                proxy_opt = opt
                proxy_shots = np.array(case["optimized_split"]["shots"])
                proxy_equal_shots = np.array(case["equal_coefficient_split"]["shots"])
            if sname == "ground":
                case["rhf_split_and_allocation"] = stats(
                    mu, centered, g, proxy_opt, coeff[0], proxy_shots
                )
                case["equal_split_rhf_allocation"] = stats(
                    mu, centered, g, uniform, coeff[0], proxy_equal_shots
                )
                direct_check(
                    words[1:],
                    bases,
                    g,
                    proxy_opt,
                    state,
                    case["rhf_split_and_allocation"],
                )
            for k, v in case.items():
                if isinstance(v, dict) and "energy" in v:
                    assert abs(v["energy"] - exact_energy) < 1e-11
            print(
                label,
                sname,
                "E",
                exact_energy,
                "unit-costs",
                case["equal_coefficient_split"]["asymptotic_variance_coefficient"],
                case["optimized_split"]["asymptotic_variance_coefficient"],
                "V_1M",
                case["optimized_split"]["variance_at_one_million"],
                flush=True,
            )
    for ordering in results["orders"].values():
        for case in ordering.values():
            for metrics in case.values():
                if isinstance(metrics, dict) and "shots" in metrics:
                    for field in ("shots", "group_variances", "group_means"):
                        metrics.pop(field)
                    metrics["minimum_asymptotic_coefficient_for_this_split"] = (
                        metrics.pop("asymptotic_variance_coefficient")
                    )
    args.output.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    if args.save_weights:
        np.savez_compressed(args.save_weights, **saved)


if __name__ == "__main__":
    main()
