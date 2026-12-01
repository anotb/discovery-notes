"""Animate one local deformation at kappa=50 and plot its unamplified pair energy."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.ticker import FuncFormatter, MaxNLocator
import numpy as np
from PIL import Image

from certify import geometry

HERE = Path(__file__).resolve().parent
KAPPA = 50
DISPLAY_GAIN = 6


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def deformation(points, i, j):
    """Spherical second variation in an orthonormal tangent basis, modulo rotations."""
    n = len(points)
    tangent = unit(np.cross(points, np.eye(3)[np.abs(points).argmin(axis=1)]))
    frames = np.stack((tangent, np.cross(points, tangent)), axis=1)
    rotations = np.stack([(frames * np.cross(axis, points)[:, None, :]).sum(axis=2).ravel()
                          for axis in np.eye(3)], axis=1)
    complement = np.linalg.qr(rotations, mode="complete")[0][:, 3:]
    matrix = np.zeros((2*n, 2*n))
    radii = np.linalg.norm(points[i] - points[j], axis=1)
    for a, b, r in zip(i, j, radii):
        d = points[a] - points[b]
        # A common positive factor keeps the entries comfortably above roundoff.
        weight = np.exp(-KAPPA * (r - radii.min()))
        stretch = weight * (KAPPA**2/r**3 + 3*KAPPA/r**4 + 3/r**5)
        stress = weight * (KAPPA/r**2 + 1/r**3)
        local = np.vstack((frames[a], -frames[b]))
        projections = local @ d
        block = stretch*np.outer(projections, projections) - stress*(local @ local.T)
        block += np.eye(4) * (stress*r**2/2)
        ids = [2*a, 2*a+1, 2*b, 2*b+1]
        matrix[np.ix_(ids, ids)] += block
    values, vectors = np.linalg.eigh(complement.T @ matrix @ complement)
    assert np.count_nonzero(values < 0) == 5 and np.ptp(values[:5]) < 1e-8
    # Project a fixed seed into the five-dimensional band to choose a reproducible member.
    band = complement @ vectors[:, :5]
    mode = band @ band[0]
    velocity = np.einsum("ni,nij->nj", mode.reshape(n, 2), frames)
    return velocity / np.linalg.norm(velocity, axis=1).max()


def displaced(points, velocity, degrees):
    angle = np.deg2rad(degrees)
    theta = angle * np.linalg.norm(velocity, axis=1)
    return points*np.cos(theta[:, None]) + velocity*(angle*np.sinc(theta/np.pi))[:, None]


def main():
    points = np.array(geometry(), dtype=float)
    i, j = np.triu_indices(len(points), 1)
    velocity = deformation(points, i, j)
    separations = np.linalg.norm(points[i] - points[j], axis=1)
    bonds = np.column_stack([i, j])[separations < separations.min() + 1e-6]
    assert len(bonds) == 60

    def energy(degrees):
        moved = displaced(points, velocity, degrees)
        r = np.linalg.norm(moved[i] - moved[j], axis=1)
        return np.sum(np.exp(-KAPPA*r) / r)

    reference = energy(0)
    def relative(degrees):
        return 100 * (energy(degrees) / reference - 1)

    degrees = np.linspace(-2.65, 2.65, 151)
    profile = np.array([relative(a) for a in degrees])
    assert relative(-1) < 0 and relative(1) < 0
    normal = unit(points[0] + np.array([.47, .08, .04]))
    right = unit(np.cross([0, 1, 0], normal))
    camera = np.column_stack([right, np.cross(normal, right), normal])
    ink, green, faint, bg = "#173139", "#00747b", "#d7deda", "#faf9f5"
    fig, (shell, graph) = plt.subplots(1, 2, figsize=(8.2, 3.3), dpi=100,
                                      gridspec_kw={"width_ratios": [1, 1.28]}, facecolor=bg)
    fig.subplots_adjust(left=.03, right=.97, top=.84, bottom=.22, wspace=.31)
    shell.set(xlim=(-1.15, 1.15), ylim=(-1.15, 1.15), aspect="equal")
    shell.set_axis_off()
    shell.set_title("32 charges on a sphere", color=ink, weight="bold", fontsize=14, pad=10)
    shell.add_patch(plt.Circle((0, 0), 1, facecolor="#f0f2ec", edgecolor=faint, linewidth=1))
    lines = LineCollection([], linewidths=1.25, zorder=2)
    shell.add_collection(lines)
    dots = shell.scatter([], [], s=28, edgecolors=bg, linewidths=.6, zorder=3)
    shell.text(.5, -.10, "Displacement shown at 6× scale", transform=shell.transAxes,
               ha="center", fontsize=9, color=ink)

    graph.set_facecolor(bg)
    graph.set_title("Energy along the deformation", color=ink, weight="bold", fontsize=14, pad=14)
    graph.axhline(0, color="#aebcb9", lw=1)
    graph.plot(degrees, profile, color=green, lw=2.4)
    graph.scatter([0], [0], c=bg, edgecolors=ink, s=35, zorder=4)
    marker, = graph.plot([], [], "o", color="#be4e23", ms=8, zorder=5)
    graph.spines[["top", "right"]].set_visible(False)
    for spine in ("left", "bottom"):
        graph.spines[spine].set_color("#93a6a4")
    graph.yaxis.set_major_locator(MaxNLocator(4))
    graph.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:g}%"))
    graph.tick_params(colors=ink, labelsize=9)
    graph.set_xlabel("Displacement angle (degrees)", color=ink, fontsize=10)
    graph.set_ylabel("Energy change", color=ink, fontsize=10)
    graph.set_xlim(degrees[0] - .12, degrees[-1] + .12)
    graph.set_xticks([-2, -1, 0, 1, 2])
    # A signed angle labels the two directions along this chosen mode.
    frames = []
    for phase in np.linspace(0, 2*np.pi, 60, endpoint=False):
        amplitude = 2.65*np.sin(phase)
        xyz = displaced(points, velocity, DISPLAY_GAIN*amplitude) @ camera
        segments = xyz[bonds]
        front = segments[:, :, 2].mean(axis=1) >= 0
        lines.set_segments(segments[:, :, :2])
        lines.set_colors(np.where(front, "#508e91", "#cbd5d1"))
        order = np.argsort(xyz[:, 2])
        dots.set_offsets(xyz[order, :2])
        dots.set_sizes(np.where(xyz[order, 2] >= 0, 36, 14))
        dots.set_facecolors(np.where(xyz[order, 2] >= 0, green, "#b8c4c0"))
        marker.set_data([amplitude], [relative(amplitude)])
        fig.canvas.draw()
        frame = Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy())
        frames.append(frame.convert("P", palette=Image.Palette.ADAPTIVE, colors=128))
    frames[0].save(HERE / "shell-mode.gif", save_all=True, append_images=frames[1:],
                   duration=85, loop=0, disposal=1, optimize=True)
    plt.close(fig)


if __name__ == "__main__":
    main()
