"""Cell-by-cell quadrature census for two Gmsh geometry fixtures, constant unit diffusion."""

from pathlib import Path
import argparse, json
import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss

HERE = Path(__file__).resolve().parent


def exact_valid(xyz, connect):
    # All binary64 inputs are dyadic. Clear one common denominator before
    # testing the four scalar triple products for every original pyramid.
    ratios = [[float(x).as_integer_ratio() for x in p] for p in xyz]
    denom = max(d for p in ratios for _, d in p)
    integers = [tuple(n * (denom // d) for n, d in p) for p in ratios]

    def sub(a, b):
        return tuple(x - y for x, y in zip(a, b))

    def det(a, b, c):
        return (
            a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
        )

    ok = []
    for ids in connect:
        a, b, c, d, e = (integers[i] for i in ids)
        lo, hi = sub(b, a), sub(c, d)
        left, right = sub(d, a), sub(c, b)
        corner = [
            det(lo, left, sub(a, e)),
            det(lo, right, sub(b, e)),
            det(hi, right, sub(c, e)),
            det(hi, left, sub(d, e)),
        ]
        ok.append(max(corner) < 0)
        if max(corner) >= 0:
            assert min(corner) < 0 < max(corner)
    return np.asarray(ok)


def points(order, lower):
    if lower:
        nodes, weights = leggauss(order)
    else:
        poly = Legendre.basis(order - 1)
        raw = poly.deriv().roots()
        assert np.all(np.abs(raw.imag) < 1e-13)
        nodes = np.r_[-1.0, np.sort(raw.real), 1.0]
        weights = 2 / (order * (order - 1) * poly(nodes) ** 2)
    return (1 + nodes) / 2, weights / 2


def moments(verts, order, lower=True):
    a, b, c, d, e = verts.transpose(1, 0, 2)
    base = a - e
    x = b - a
    y = d - a
    twist = a - b + c - d
    g0 = np.cross(y, base)
    g1 = np.cross(base, x)
    g2 = -np.cross(x, y)

    def det(u, v):
        return np.einsum(
            "ij,ij->i",
            np.cross(x + v * twist, y + u * twist),
            base + u * x + v * y + (u * v) * twist,
        )

    corners = np.array([det(0, 0), det(1, 0), det(1, 1), det(0, 1)]).T
    sign = np.sign(corners[:, 0])
    corners = corners * sign[:, None]
    if np.any(corners <= 0):
        raise ValueError("Nonpositive Jacobian (or incorrectly ordered cell)")
    # Numerator of grad(t*u*v): all terms involving twist cancel identically.
    vol = corners.mean(axis=1) / 3
    integ = (0.5 * g0 + 0.5 * g1 + 0.25 * g2) * (sign / 3)[:, None]
    mean = integ / vol[:, None]
    energy = np.zeros(len(verts))
    xg, w = points(order, lower)
    for u, wu in zip(xg, w):
        for v, wv in zip(xg, w):
            W = v * g0 + u * g1 + u * v * g2
            D = np.sum(
                corners
                * np.array([(1 - u) * (1 - v), u * (1 - v), u * v, (1 - u) * v]),
                axis=1,
            )
            # Robust hourglass variance, evaluated directly after mean subtraction.
            W = W * sign[:, None] - D[:, None] * mean
            energy += (wu * wv / 3) * np.sum(W**2, axis=1) / D
    return energy, mean, vol, corners


def assess(path):
    d = np.load(path)
    pts = d["xyz"][d["nodes"]]
    ids = d["ids"]
    a, b, c, z, e = pts.transpose(1, 0, 2)
    x, y = b - a, z - a
    n = np.cross(x, y)
    tw = c - b - z + a
    nonaff = np.linalg.norm(tw, axis=1) / np.linalg.norm(x, axis=1)
    warp = abs(np.sum(n * tw, axis=1)) / (
        np.linalg.norm(n, axis=1) * np.linalg.norm(x, axis=1)
    )
    signed = np.array(
        [
            np.sum(
                np.cross(x + v * tw, y + u * tw) * (a - e + u * x + v * y + u * v * tw),
                axis=1,
            )
            for u, v in ((0, 0), (1, 0), (1, 1), (0, 1))
        ]
    ).T
    valid = np.all(signed < 0, axis=1)
    assert np.array_equal(valid, exact_valid(d["xyz"], d["nodes"]))
    assert np.array_equal(d["gmsh_bad_ids"], ids[~valid])
    total = len(pts)
    bad = ids[~valid].tolist()
    all_nonplanar = int(sum(warp > 1e-9))
    all_nonaff = int(sum(nonaff > 1e-9))
    bad_cells = {str(int(ids[w])): pts[w].tolist() for w in np.flatnonzero(~valid)}
    pts = pts[valid]
    e = e[valid]
    ids = ids[valid]
    warp = warp[valid]
    g2, mean, vol, dc = moments(pts, 2)
    coarse_reference = moments(pts, 20)[0]
    reference = moments(pts, 48)[0]
    gupper = moments(pts, 48, False)[0]
    # h spans the one-dimensional Euclidean complement of linear nodal data.
    mat = np.concatenate([np.ones((len(pts), 5, 1)), pts - e[:, None, :]], axis=2)
    sub = mat[:, [0, 1, 3, 4], :]
    bary = np.linalg.solve(sub.transpose(0, 2, 1), mat[:, 2, :, None])[:, :, 0]
    h = np.column_stack(
        [-bary[:, 0], -bary[:, 1], np.ones(len(pts)), -bary[:, 2], -bary[:, 3]]
    )
    aa = np.sum(h * h, axis=1)  # the uv coefficient after exact affine reproduction
    hg = np.linalg.solve(sub, h[:, [0, 1, 3, 4], None])[:, 1:, 0] + aa[:, None] * mean
    s = vol * np.sum(hg * hg, axis=1)
    nodal_ref = s + aa**2 * reference
    err = (reference - g2) / reference
    err_h = aa**2 * (reference - g2) / nodal_ref
    err_q = (reference - g2) / (reference + vol * np.sum(mean**2, axis=1))
    delta = abs(coarse_reference / reference - 1)
    wc = np.argmax(err)
    table = {
        "pyramids": total,
        "valid": len(pts),
        "invalid": bad,
        "nonparallelogram": all_nonaff,
        "nonplanar": all_nonplanar,
        "min_jac_ratio": float(np.min(dc.min(1) / dc.max(1))),
        "max_relative_gauss20_gauss48_difference": float(delta.max()),
        "max_relative_gauss48_lobatto48_gap": float(
            np.max(abs(gupper / reference - 1))
        ),
        "max_relative_gauss2_error_nodal_orthogonal_to_affine": float(err_h.max()),
        "max_relative_gauss2_error_single_base_basis": float(err_q.max()),
        "mean_relative_gauss2_error_all_fields": float(np.mean(err)),
        "p50_p90_p99_max_worst_energy_errors": np.quantile(
            err, [0.5, 0.9, 0.99, 1]
        ).tolist(),
        "pyramid_tags_at_max_fields_nodal_orthogonal_basis": [
            int(ids[w]) for w in (wc, np.argmax(err_h), np.argmax(err_q))
        ],
        "n_cells_with_worst_energy_error_gt_1pct": int(np.sum(err > 0.01)),
        "n_cells_with_worst_energy_error_gt_01pct": int(np.sum(err > 0.001)),
    }
    return table, bad_cells | {
        str(int(ids[w])): pts[w].tolist()
        for w in {wc, np.argmax(err_h), np.argmax(err_q), int(np.argmax(warp))}
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument(
        "meshes", type=Path, nargs="*", default=[HERE / "coil.npz", HERE / "t19.npz"]
    )
    p.add_argument(
        "--write",
        type=Path,
        help="Optional directory for fresh receipts and extremal cell coordinates",
    )
    a = p.parse_args()
    for path in a.meshes:
        table, cells = assess(path)
        print(path, json.dumps(table), flush=True)
        expected = json.loads(path.with_suffix(".census.json").read_text())
        for key in expected:
            if key in (
                "invalid",
                "pyramid_tags_at_max_fields_nodal_orthogonal_basis",
            ) or isinstance(expected[key], int):
                assert table[key] == expected[key]
            else:
                assert np.allclose(table[key], expected[key], rtol=1e-8, atol=1e-12), (
                    key
                )
        if a.write:
            a.write.mkdir(exist_ok=True, parents=True)
            (a.write / (path.stem + ".census.json")).write_text(
                json.dumps(table, indent=2) + "\n"
            )
            (a.write / (path.stem + ".worst.json")).write_text(
                json.dumps(cells, indent=2) + "\n"
            )
