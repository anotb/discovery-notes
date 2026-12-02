"""A unit-conductivity Dirichlet test on the entire meshed Gmsh t19 pipe."""

from pathlib import Path
import argparse
import json
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from census import moments, points


def pyramid_matrices(verts, n, lower):
    gamma, mean, vol, _ = moments(verts, n, lower)
    rel = verts - verts[:, 4:5, :]
    poly = np.concatenate([np.ones((len(verts), 5, 1)), rel], axis=2)
    sub = poly[:, [0, 1, 3, 4]]
    nodal = np.eye(5)[[0, 1, 3, 4]]
    affine = np.linalg.inv(sub) @ nodal
    h = np.eye(5)[2] - np.einsum("ni,nij->nj", poly[:, 2, :], affine)
    grad = affine[:, 1:, :] + mean[:, :, None] * h[:, None, :]
    return (
        vol[:, None, None] * (grad.transpose(0, 2, 1) @ grad)
        + gamma[:, None, None] * h[:, :, None] * h[:, None, :]
    )


def direct_matrices(cells, order):
    # Independent control uses pointwise inverses of 3x3 isoparametric Jacobians.
    pv = cells[:, :4] - cells[:, 4, None, :]
    q, w = points(order, True)
    out = np.zeros((len(cells), 5, 5))
    for x, wx in zip(q, w):
        for y, wy in zip(q, w):
            pol = np.array([(1 - x) * (1 - y), x * (1 - y), x * y, (1 - x) * y])
            u = np.array([y - 1, 1 - y, y, -y])
            v = np.array([x - 1, -x, x, 1 - x])
            der = np.array([[*u, 0], [*v, 0], [*pol, -1]])
            J = der[:, :4] @ pv
            grad = np.linalg.inv(J) @ der
            out += (
                wx
                * wy
                / 3
                * np.abs(np.linalg.det(J))[:, None, None]
                * (grad.transpose(0, 2, 1) @ grad)
            )
    return out


def tet_matrices(verts):
    J = verts[:, 1:] - verts[:, :1]
    deriv = np.column_stack([-np.ones(3), np.eye(3)])
    grad = np.linalg.inv(J) @ deriv
    return (np.abs(np.linalg.det(J)) / 6)[:, None, None] * (
        grad.transpose(0, 2, 1) @ grad
    )


def assembled(cells, mat, n):
    i = np.broadcast_to(cells[:, :, None], mat.shape)
    j = np.broadcast_to(cells[:, None, :], mat.shape)
    return coo_matrix((mat.ravel(), (i.ravel(), j.ravel())), shape=(n, n)).tocsr()


def solve(K, cold, hot):
    temp = np.zeros(K.shape[0])
    temp[hot] = 1
    free = np.ones(K.shape[0], bool)
    free[np.r_[cold, hot]] = False
    fixed = ~free
    temp[free] = spsolve(K[free, :][:, free], -(K[free, :][:, fixed] @ temp[fixed]))
    rate = K @ temp
    return dict(
        heat_rate=float(temp @ rate),
        hot_terminal=float(sum(rate[hot])),
        cold_terminal=float(-sum(rate[cold])),
        free_residual_inf=float(max(abs(rate[free]))),
    ), temp


def run(path):
    with np.load(path) as mesh:
        tetra = mesh["pipe_tets"]
        pyr = mesh["nodes"][np.isin(mesh["ids"], mesh["pipe_pyr_ids"])]
        used = np.unique(np.r_[tetra.ravel(), pyr.ravel()])
        xyz = mesh["xyz"][used]
        tet = np.searchsorted(used, tetra)
        pyr = np.searchsorted(used, pyr)
        cold = np.searchsorted(used, mesh["cold"])
        hot = np.searchsorted(used, mesh["hot"])
        assert (
            np.array_equal(used[cold], mesh["cold"])
            and np.array_equal(used[hot], mesh["hot"])
            and not np.intersect1d(cold, hot).size
        )
    tetmat = tet_matrices(xyz[tet])
    bulk = assembled(tet, tetmat, len(xyz))
    results = {}
    largest_control = 0
    for n in (2, 3, 4, 6, 8, 12):
        for low in (True, False):
            pm = pyramid_matrices(xyz[pyr], n, low)
            if low and n in (2, 8):
                direct = direct_matrices(xyz[pyr], n)
                largest_control = max(
                    largest_control,
                    float(
                        np.max(
                            np.linalg.norm(pm - direct, axis=(1, 2))
                            / np.linalg.norm(direct, axis=(1, 2))
                        )
                    ),
                )
            K = bulk + assembled(pyr, pm, len(xyz))
            row, t = solve(K, cold, hot)
            # Assemble element energies independently of the global matrix summation.
            elem = np.einsum("ci,cij,cj->", t[tet], tetmat, t[tet]) + np.einsum(
                "ci,cij,cj->", t[pyr], pm, t[pyr]
            )
            assert (
                abs(elem - row["heat_rate"]) < 1e-11
                and abs(row["hot_terminal"] - row["cold_terminal"]) < 1e-11
            )
            results.setdefault(str(n), {})["Gauss" if low else "Lobatto"] = row
    assert largest_control < 1e-11
    return dict(
        nodes=len(xyz),
        tetrahedra=len(tet),
        pyramids=len(pyr),
        cold_nodes=len(cold),
        hot_nodes=len(hot),
        sampled_stiffness_relative_frobenius_max=largest_control,
        heat_rates=results,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mesh", type=Path, default=Path(__file__).with_name("t19.npz")
    )
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = run(args.mesh)
    baseline = json.loads(Path(__file__).with_name("pipe-result.json").read_text())
    for name in ("nodes", "tetrahedra", "pyramids", "cold_nodes", "hot_nodes"):
        assert result[name] == baseline[name]
    for order, directions in result["heat_rates"].items():
        for direction, row in directions.items():
            assert (
                abs(
                    row["heat_rate"]
                    - baseline["heat_rates"][order][direction]["heat_rate"]
                )
                < 4e-12
            )
            assert row["free_residual_inf"] < 1e-12
    report = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(report, encoding="utf-8")
    print(report)
