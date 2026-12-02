"""Trace the two locally relaxed branches and draw their relative twist."""

from pathlib import Path
import json
import sys
import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from certify import geometry


def group(points):
    vertices = points[:12]
    axes = np.array(
        [
            p
            for i, p in enumerate(vertices)
            if np.min(vertices[:i] @ p, initial=1.0) > -0.999
        ]
    )
    generators = []
    for a in axes[:2]:
        c = np.cos(2 * np.pi / 5)
        s = np.sin(2 * np.pi / 5)
        cross = np.array([[0.0, -a[2], a[1]], [a[2], 0.0, -a[0]], [-a[1], a[0], 0.0]])
        R = c * np.eye(3) + s * cross + (1 - c) * np.outer(a, a)
        generators.append(R)
    result = {}
    queue = [np.eye(3)]
    while queue:
        R = queue.pop()
        key = tuple(np.argmax(abs((axes @ R.T) @ axes.T), axis=1))
        if key in result:
            continue
        result[key] = R
        queue.extend([R @ g for g in generators])
    assert len(result) == 60
    return result


def frames(p):
    t = np.cross(p, np.eye(3)[np.abs(p).argmin(axis=1)])
    t /= np.linalg.norm(t, axis=1)[:, None]
    return np.stack([t, np.cross(p, t)], axis=2)


def d3_columns(p, f):
    actions = []
    axis = None
    for perm, R in group(p).items():
        if set(perm[:3]) != {0, 1, 2}:
            continue
        dest = np.argmax((p @ R.T) @ p.T, axis=1)
        T = np.zeros((64, 64))
        for i, j in enumerate(dest):
            T[2 * j : 2 * j + 2, 2 * i : 2 * i + 2] = f[j].T @ R @ f[i]
        actions.append(T)
        if abs(R.trace()) < 1e-8:
            v = np.linalg.eigh((R + R.T) / 2)[1][:, -1]
            if v[np.abs(v).argmax()] < 0:
                v = -v
            axis = v
    assert len(actions) == 6 and axis is not None
    projection = sum(actions) / 6
    d, V = np.linalg.eigh(projection)
    return V[:, d > 0.99], axis


def field(p, k):
    # Scaled Yukawa energy of points on the unit sphere and its Cartesian gradient.
    n = len(p)
    i, j = np.triu_indices(n, 1)
    d = p[i] - p[j]
    r = np.linalg.norm(d, axis=1)
    e = np.exp(-k * (r - 0.64)) / r
    g = np.zeros_like(p)
    gij = (-e * (k / r + 1 / r**2))[:, None] * d
    np.add.at(g, i, gij)
    np.add.at(g, j, -gij)
    return e.sum(), g


def hessian(p, k):
    i, j = np.triu_indices(len(p), 1)
    u = p[i] - p[j]
    r = np.linalg.norm(u, axis=1)
    e = np.exp(-k * (r - 0.64)) / r
    a = e * (k**2 / r**2 + 3 * k / r**3 + 3 / r**4)
    b = e * (k / r + 1 / r**2)
    pair = a[:, None, None] * u[:, :, None] * u[:, None, :] - b[:, None, None] * np.eye(
        3
    )
    H = np.zeros((32, 32, 3, 3))
    np.add.at(H, (i, i), pair)
    np.add.at(H, (j, j), pair)
    H[i, j] = -pair
    H[j, i] = -pair
    E, g = field(p, k)
    H[np.arange(32), np.arange(32)] -= (p * g).sum(axis=1)[:, None, None] * np.eye(3)
    f = frames(p)
    return np.einsum("aij,abik,bkl->ajbl", f, H, f, optimize=True).reshape(64, 64)


def trace():
    p = np.array(geometry(), dtype=float)
    f = frames(p)
    U, axis = d3_columns(p, f)
    # An order-two proper rotation of the D3 shell gives, after inversion,
    # a mirror through the threefold axis of the unbuckled configuration.
    mirror_rotation = next(
        R
        for perm, R in group(p).items()
        if set(perm[:3]) == {0, 1, 2} and abs(R.trace() + 1) < 1e-6
    )
    horizontal = np.linalg.eigh((mirror_rotation + mirror_rotation.T) / 2)[1][:, -1]
    vertical = np.cross(axis, horizontal)
    top_triplet = np.where(abs(p @ axis - 0.7946544723) < 1e-6)[0]
    assert len(top_triplet) == 3
    soft = np.linalg.eigh(U.T @ hessian(p, 37.7112715369) @ U)[1][:, 0]

    def make(w):
        displacement = np.einsum("nij,nj->ni", f, (U @ w).reshape(32, 2))
        x = p + displacement
        size = np.linalg.norm(x, axis=1)[:, None]
        return x / size, size

    levels = []
    for k in (37.75, 38.0, 39.0, 40.0, 42.0, 45.0, 50.0):

        def fun(w):
            x, size = make(w)
            e, g = field(x, k)
            g = (g - x * np.sum(x * g, axis=1)[:, None]) / size
            grad = U.T @ np.einsum("nki,nk->ni", f, g).ravel()
            return e, grad

        res = minimize(
            fun,
            0.04 * np.sqrt(k - 37.7112715369) * soft,
            jac=True,
            method="BFGS",
            options=dict(gtol=1e-10, maxiter=400),
        )
        w = res.x
        x, _ = make(w)
        if np.dot(w, soft) < 0:
            opp = np.argmax(-p @ p.T, axis=1)
            x = -x[opp]
        e, g = field(x, k)
        base = field(p, k)[0]
        tangent = g - x * np.sum(g * x, axis=1)[:, None]
        val = np.linalg.eigvalsh(hessian(x, k))
        record = dict(
            kappa=k,
            relative_energy=(e - base) / base,
            max_force=float(np.linalg.norm(tangent, axis=1).max()),
            smallest_nonrotation_curvature=val[3],
            max_angle=np.degrees(
                np.arccos(np.clip(np.sum(x * p, axis=1), -1, 1))
            ).max(),
        )
        assert (
            record["relative_energy"] < 0
            and record["max_force"] < 2e-4
            and record["smallest_nonrotation_curvature"] > 0
        )

        def azimuth(xyz):
            return np.arctan2(xyz @ vertical, xyz @ horizontal)

        shifts = np.degrees(np.angle(np.exp(1j * (azimuth(x) - azimuth(p)))))[
            top_triplet
        ]
        assert np.ptp(shifts) < 1e-7
        record["top_triplet_azimuth_degrees"] = float(abs(shifts.mean()))
        levels.append(record)
        print(record, flush=True)
        if k == 42:
            chosen = x.copy()
    return p, chosen, axis, horizontal, levels


def draw(p, x, axis, horizontal, rows, destination):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle
    from matplotlib.collections import LineCollection

    plt.rcParams.update(
        {
            "font.size": 11,
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    vertical = np.cross(axis, horizontal)
    camera = np.column_stack([horizontal, vertical, axis])
    view = p @ camera
    # Relabel the reflected second branch in the reference geometry.
    mirrored = np.eye(3) - 2 * np.outer(horizontal, horizontal)
    perm = np.argmax(p @ mirrored @ p.T, axis=1)
    assert (
        np.linalg.norm(mirrored @ axis - axis) < 1e-8
        and np.max(abs(p[perm] - p @ mirrored)) < 1e-8
    )
    y = x[perm] @ mirrored
    top = np.where(abs(p @ axis - 0.7946544723) < 1e-6)[0]
    a0 = np.arctan2(view[:, 1], view[:, 0])

    def turns(positions):
        v = positions @ camera
        return np.degrees(np.angle(np.exp(1j * (np.arctan2(v[:, 1], v[:, 0]) - a0))))[
            top
        ].mean()

    if turns(x) < 0:
        x, y = y, x
    rot = turns(x)
    assert abs(rot + turns(y)) < 1e-8
    i, j = np.triu_indices(32, 1)
    r = np.linalg.norm(p[i] - p[j], axis=1)
    edges = np.stack([i, j], axis=1)[
        (r < r.min() + 1e-8) & (view[i, 2] > 0) & (view[j, 2] > 0)
    ]
    ids = np.where(view[:, 2] > 0)[0]
    fig, axes = plt.subplots(
        1, 3, figsize=(11.6, 4.05), gridspec_kw={"width_ratios": [1, 1, 1.33]}
    )
    fig.subplots_adjust(left=0.035, right=0.976, top=0.82, bottom=0.22, wspace=0.32)
    dark = "#1f3338"
    teal = "#007665"
    purple = "#813d7a"
    gray = "#8b999b"
    for ax, points, ink, title, turn in zip(
        axes[:2],
        [x, y],
        [teal, purple],
        ["One local minimum", "Its mirror image"],
        [rot, -rot],
    ):
        # Follow the sphere's geodesic in the observed direction for legibility.
        d = np.sum(points * p, axis=1)
        angle = np.arccos(np.clip(d, -1, 1))
        v = points - d[:, None] * p
        v = np.divide(
            v,
            np.linalg.norm(v, axis=1)[:, None],
            out=np.zeros_like(v),
            where=np.linalg.norm(v, axis=1)[:, None] > 1e-12,
        )
        display = (
            np.cos(4 * angle)[:, None] * p + np.sin(4 * angle)[:, None] * v
        ) @ camera
        ax.add_patch(Circle((0, 0), 1, facecolor="#f7f9f7", edgecolor="#a4b1af", lw=1))
        ax.add_collection(
            LineCollection(view[edges, :2], colors="#cdd5d2", linewidths=0.75)
        )
        ax.add_collection(
            LineCollection(display[edges, :2], colors=ink, alpha=0.48, linewidths=0.95)
        )
        for idx in ids:
            ax.plot(
                [view[idx, 0], display[idx, 0]],
                [view[idx, 1], display[idx, 1]],
                color=ink,
                lw=1.65,
            )
        ax.scatter(
            view[ids, 0],
            view[ids, 1],
            s=24,
            edgecolors=gray,
            facecolors="white",
            lw=0.85,
            zorder=3,
        )
        ax.scatter(display[ids, 0], display[ids, 1], s=17, c=ink, zorder=4)
        ax.scatter(
            display[top, 0],
            display[top, 1],
            s=43,
            c=ink,
            edgecolors="white",
            lw=0.65,
            zorder=5,
        )
        ax.set_aspect("equal")
        ax.set_xlim(-1.065, 1.065)
        ax.set_ylim(-1.065, 1.065)
        ax.set_axis_off()
        ax.set_title(title, weight="bold", color=dark, fontsize=13, pad=6)
        ax.text(
            0.5,
            -0.045,
            f"upper triplet twist {turn:+.2f}Â°",
            ha="center",
            va="top",
            transform=ax.transAxes,
            color=ink,
        )
    ax = axes[2]
    critical = 37.7112715369
    K = np.array([q["kappa"] for q in rows])
    V = np.array([q["top_triplet_azimuth_degrees"] for q in rows])
    ax.plot([36, critical], [0, 0], color=gray, lw=1.8)
    ax.axvline(critical, color=gray, lw=0.9, ls="--")
    ax.axhline(0, color="#cbd3d1", lw=0.65)
    for sign, ink in [(1, teal), (-1, purple)]:
        ax.plot([critical, *K], [0, *(sign * V)], c=ink, lw=1.3)
        ax.scatter(
            K, sign * V, c=ink, s=21, edgecolors="white", linewidths=0.55, zorder=3
        )
        ax.scatter(
            [42],
            [sign * rot],
            c=ink,
            s=64,
            edgecolors="white",
            linewidths=0.8,
            zorder=4,
        )
    ax.set_xlim(36, 50.3)
    ax.set_ylim(-5.25, 5.25)
    ax.set_xticks([38, 42, 46, 50])
    ax.set_yticks([-4, -2, 0, 2, 4])
    ax.tick_params(labelsize=9, colors=dark)
    ax.spines[["left", "bottom"]].set_color("#a7b2b1")
    ax.set_xlabel("Screening parameter Îº")
    ax.set_ylabel("Triplet azimuth change (Â°)")
    ax.set_title("Splitting at Îº = 37.711â€¦", color=dark, weight="bold", fontsize=13)
    fig.text(
        0.035,
        0.065,
        "Shells at Îº = 42, viewed down the threefold axis. Front sites only. Displacements drawn at 4Ã—; plotted angles are unscaled.",
        ha="left",
        va="bottom",
        fontsize=9,
        color=dark,
    )
    fig.savefig(destination, dpi=155, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--refit",
        action="store_true",
        help="Numerically refit the seven visits and save a separate coordinate file and figure.",
    )
    args = parser.parse_args()
    if args.refit:
        p, x, axis, horizontal, rows = trace()
        payload = dict(
            axis=axis.tolist(),
            horizontal=horizontal.tolist(),
            kappa=42,
            relaxed=x.tolist(),
            levels=rows,
        )
        (HERE / "refit-branches.json").write_text(
            json.dumps(payload, indent=2) + "\n", encoding="utf-8"
        )
        destination = HERE / "refit-mirror-branches.png"
    else:
        data = json.loads((HERE / "branches.json").read_text(encoding="utf-8"))
        p = np.array(geometry(), dtype=float)
        x, axis, horizontal = (
            np.array(data[key]) for key in ("relaxed", "axis", "horizontal")
        )
        rows = data["levels"]
        destination = HERE / "mirror-branches.png"
    draw(p, x, axis, horizontal, rows, destination)
