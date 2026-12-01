"""Choose exact-sector average outcome norm without using the molecular ground state."""

import os

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "2"
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.linalg import lstsq, null_space, svd
import sys

HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parents[2]
SHARED = PACKAGE / "spin-sector/energy/variance"
sys.path.insert(0, str(SHARED))
from common import freeze_scores, read, fixed_alloc


def construct(source_file, bases):
    hf = True
    count = len(bases)
    ham, n = read("LiH", source_file)
    ids = np.arange(4096)
    par = np.array([(-1) ** int(b).bit_count() for b in ids])
    sector = ids[
        np.array(
            [
                (int(b) & 63).bit_count() == 2 and (int(b) >> 6).bit_count() == 2
                for b in ids
            ]
        )
    ]
    is_allowed = np.zeros(4096, dtype=bool)
    is_allowed[sector] = True
    source = defaultdict(list)
    for (x, z), v in ham.items():
        source[x].append((z, (-1) ** ((x & z).bit_count() // 2) * float(v)))
    constant = sum(c * par[sector & z].mean() for z, c in source[0])
    tables = np.zeros((count, 4096))
    worst = 0
    rr = []
    dd = []
    cc = []
    nulls = []
    base = []
    savedblocks = []
    for x, block in sorted(source.items()):
        s = sector[(sector <= (sector ^ x)) & is_allowed[sector ^ x]]
        target = sum(c * par[s & z] for z, c in block)
        if x == 0:
            target -= constant
        if np.max(abs(target), initial=0) < 1e-15:
            continue
        columns = []
        labels = []
        metric = []
        for k, basis in enumerate(bases):
            zmask = sum(1 << i for i, axis in enumerate(basis) if axis == "Z")
            ys = x & sum(1 << i for i, axis in enumerate(basis) if axis == "Y")
            if x & zmask or ys.bit_count() % 2:
                continue
            # Each column has one output score on a spectator-Z pattern, times transverse parity.
            signs = par[s & ys] * (-1) ** (ys.bit_count() // 2)
            for pat in np.unique(s & zmask):
                columns.append(signs * ((s & zmask) == pat))
                labels.append((k, pat, zmask))
                # Probability of that Z pattern in the timeless, maximally mixed fixed-number sector.
                metric.append(np.mean((sector & zmask) == pat))
        A = np.column_stack(columns).astype(float)
        D = np.sqrt(metric)
        y = lstsq(A / D, target, cond=1e-12, lapack_driver="gelsd")[0] / D
        worst = max(worst, np.max(abs(A @ y - target)))
        if hf:
            if count > 14:
                _, sing, vh = svd(A / D, full_matrices=False)
                nulls.append(vh[sing > 1e-12 * sing[0], :])
            else:
                nulls.append(null_space(A / D, rcond=1e-12))
            savedblocks.append((A, D, len(y)))
        for v, (k, pat, zmask) in zip(y, labels):
            tables[k] += v * par[ids & x] * ((ids & zmask) == pat)
        if hf:
            for d, v, (k, pat, zmask) in zip(D, y, labels):
                idx = ids[(ids & zmask) == pat]
                rr.append(np.asarray(k * 4096 + idx, dtype=np.int32))
                cc.append(np.full(len(idx), len(base), dtype=np.int32))
                dd.append(par[idx & x] / d)
                base.append(v * d)
    assert worst < 1e-11
    if hf:
        import importlib.util
        from scipy import sparse
        from scipy.sparse.linalg import cg, LinearOperator

        spec = importlib.util.spec_from_file_location(
            "lih_hf", PACKAGE / "variance/compare.py"
        )
        lib = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(lib)
        words = [
            "".join("IXZY"[((x >> q) & 1) + 2 * ((z >> q) & 1)] for q in range(12))
            for x, z in ham
        ]
        state, energy = lib.rhf(
            lib.hamiltonian(words, np.array(list(map(float, ham.values()))))
        )
        prob = []
        for basis in bases:
            vec = state.astype(complex)
            zmask = 0
            for k, axis in enumerate(basis):
                if axis == "Z":
                    zmask |= 1 << k
                    continue
                aa = vec.reshape(-1, 2, 1 << k)
                u = aa[:, 0, :].copy()
                v = aa[:, 1, :].copy()
                if axis == "Y":
                    v *= -1j
                aa[:, 0, :] = (u + v) / np.sqrt(2)
                aa[:, 1, :] = (u - v) / np.sqrt(2)
            mixed = np.bincount(sector & zmask, minlength=4096)[ids & zmask] / (
                225 * 2 ** (12 - zmask.bit_count())
            )
            prob.append(0.9 * abs(vec) ** 2 + 0.1 * mixed)
        q = np.asarray(prob).ravel()
        Z = sparse.block_diag([sparse.csr_matrix(a) for a in nulls], format="csr")
        M = sparse.csc_matrix(
            (np.concatenate(dd), (np.concatenate(rr), np.concatenate(cc))),
            shape=(count * 4096, len(base)),
        )
        Z.eliminate_zeros()
        if count > 14:
            project = lambda v: v - Z.T @ (Z @ v)
            size = M.shape[1]

            def mf(y):
                return M @ project(y)

            def mt(f):
                return project(M.T @ f)

            regularize = lambda v: Z.T @ (Z @ v)
        else:
            size = Z.shape[1]

            def mf(y):
                return M @ (Z @ y)

            def mt(f):
                return Z.T @ (M.T @ f)

            regularize = lambda v: 0.0
        base = np.array(base)
        rhs = -mt(q * (M @ base))
        L = LinearOperator(
            (size, size), matvec=lambda v: mt(q * mf(v)) + regularize(v), dtype=float
        )
        adj, info = cg(L, rhs, rtol=1e-11, atol=1e-12, maxiter=700)
        assert info == 0, info
        direction = project(adj) if count > 14 else Z @ adj
        weights = base + direction
        offset = 0
        for A, D, length in savedblocks:
            worst = max(
                worst, float(np.max(abs(A @ (direction[offset : offset + length] / D))))
            )
            offset += length
        assert worst < 1e-11
        tables = (M @ weights).reshape(count, 4096)

    archive = freeze_scores(tables, bases, constant)
    if hf:
        means = np.sum(np.array(prob) * tables, axis=1)
        sigmas = np.sqrt(
            np.sum(np.array(prob) * (tables - means[:, None]) ** 2, axis=1)
        )
        archive["trained"] = fixed_alloc(sigmas)

    archive["training_means"] = means
    archive["training_group_variances"] = sigmas**2
    archive["training_uniform_variance"] = np.array(
        np.sum(sigmas**2 / archive["uniform"])
    )
    archive["full_sector_residual"] = np.array(worst)
    return archive
