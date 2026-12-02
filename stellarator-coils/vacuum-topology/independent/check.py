"""Independent stellarator field-line and variational solver from the frozen Fourier coils."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from numba import njit
from scipy.integrate import solve_ivp


def current_segments(data, panels):
    current = np.asarray(data["currents"], dtype=float)
    nfp = data["n_field_periods"]
    assert data["is_stellarator_symmetric"] and nfp == 3 and len(current) == 5
    phase = (np.arange(panels) + 0.25) * (2 * np.pi / panels)
    coords = []
    for key in ("coil_x_n", "coil_y_n", "coil_z_n"):
        coeff = np.array(data[key])
        order = (coeff.shape[1] - 1) // 2
        harmonics = np.arange(1, order + 1)
        coords.append(
            coeff[:, order : order + 1]
            + coeff[:, :order][:, ::-1] @ np.sin(harmonics[:, None] * phase)
            + coeff[:, order + 1 :] @ np.cos(harmonics[:, None] * phase)
        )
    x, y, z = coords
    segments = []
    for k in range(nfp):
        c, s = np.cos(2 * np.pi * k / nfp), np.sin(2 * np.pi * k / nfp)
        for parity in (1, -1):
            q = np.stack(
                [c * x - s * parity * y, s * x + c * parity * y, parity * z], axis=2
            )
            d = np.roll(q, -1, axis=1) - q
            weighted_current = np.broadcast_to(
                (parity * current * 1e-7)[:, None], x.shape
            )
            segments.append(
                np.concatenate([q, d, weighted_current[..., None]], axis=2).reshape(
                    -1, 7
                )
            )
    return np.ascontiguousarray(np.vstack(segments))


@njit(cache=True, nogil=True, fastmath=True)
def field_jet(segments, phi, radius, z):
    """Closed-form straight-segment Biot-Savart field and its R and Z derivatives."""
    c, s = np.cos(phi), np.sin(phi)
    px, py = radius * c, radius * s
    bx = by = bz = bxr = byr = bzr = bxz = byz = bzz = 0.0
    for k in range(len(segments)):
        ux = px - segments[k, 0]
        uy = py - segments[k, 1]
        uz = z - segments[k, 2]
        dx, dy, dz = segments[k, 3], segments[k, 4], segments[k, 5]
        vx, vy, vz = ux - dx, uy - dy, uz - dz
        a = np.sqrt(ux * ux + uy * uy + uz * uz)
        b = np.sqrt(vx * vx + vy * vy + vz * vz)
        dprod = a * b + ux * vx + uy * vy + uz * vz
        f = segments[k, 6] * (a + b) / (a * b * dprod)
        gx = (dy * uz - dz * uy) * f
        gy = (dz * ux - dx * uz) * f
        gz = (dx * uy - dy * ux) * f
        bx += gx
        by += gy
        bz += gz
        # Log derivatives of the scalar multiplying d cross (x-start).
        h1 = 1 / (a + b) - 1 / a - b / dprod
        h2 = 1 / (a + b) - 1 / b - a / dprod
        ur = ux * c + uy * s
        vr = vx * c + vy * s
        fr = h1 * ur / a + h2 * vr / b - (ur + vr) / dprod
        fz = h1 * uz / a + h2 * vz / b - (uz + vz) / dprod
        bxr += fr * gx - f * dz * s
        byr += fr * gy + f * dz * c
        bzr += fr * gz + f * (dx * s - dy * c)
        bxz += fz * gx + f * dy
        byz += fz * gy - f * dx
        bzz += fz * gz
    br = bx * c + by * s
    bt = by * c - bx * s
    btr = byr * c - bxr * s
    btz = byz * c - bxz * s
    br_r = bxr * c + byr * s
    br_z = bxz * c + byz * s
    vr = br / bt
    vz = bz / bt
    g = radius / bt
    return (
        radius * vr,
        radius * vz,
        vr + g * (br_r - vr * btr),
        g * (br_z - vr * btz),
        vz + g * (bzr - vz * btr),
        g * (bzz - vz * btz),
    )


@njit(cache=True, nogil=True)
def rhs(phi, y, segments):
    f, g, a, b, c, d = field_jet(segments, phi, y[0], y[1])
    return np.array(
        [
            f,
            g,
            a * y[2] + b * y[4],
            a * y[3] + b * y[5],
            c * y[2] + d * y[4],
            c * y[3] + d * y[5],
        ]
    )


def integrate(start, periods, segments, tol, samples=None, phi0=0.0):
    end = phi0 + periods * 2 * np.pi / 3
    z0 = np.r_[start, 1.0, 0.0, 0.0, 1.0]
    sol = solve_ivp(
        rhs,
        (phi0, end),
        z0,
        args=(segments,),
        method="DOP853",
        rtol=tol,
        atol=tol * 0.005,
        t_eval=samples,
    )
    assert sol.success
    return sol.y.T


def periodic_orbit(seed, periods, segments, tol, phi0=0.0):
    x = np.array(seed)
    if abs(x[1]) < 1e-5 and abs(np.sin(3 * phi0)) < 1e-9:
        x[1] = 0.0
        for _ in range(12):
            half = integrate(x, periods / 2, segments, tol, phi0=phi0)[-1]
            dx = half[1] / half[4]
            x[0] -= dx
            if abs(dx) < 2e-12:
                break
        end = integrate(x, periods, segments, tol, phi0=phi0)[-1]
        closure = float(np.linalg.norm(end[:2] - x))
        assert closure < 2e-8, closure
        return x, end[2:].reshape(2, 2), closure
    for _ in range(12):
        y = integrate(x, periods, segments, tol, phi0=phi0)[-1]
        jac = y[2:].reshape(2, 2)
        change = np.linalg.solve(jac - np.eye(2), y[:2] - x)
        if np.linalg.norm(change) < 2e-10:
            return x, jac, float(np.linalg.norm(y[:2] - x))
        x -= change
    raise RuntimeError(f"periodic-orbit root failed: {x}")


def audit(data, panels, tol, seed, phi0=0.0, check_axis=True):
    segments = current_segments(data, panels)
    x, monodromy, closure = periodic_orbit(seed, 4, segments, tol, phi0)
    phases = phi0 + np.linspace(0, 8 * np.pi / 3, 161)
    path = integrate(x, 4, segments, tol, phases, phi0)
    section = path[::40, :2]
    out = dict(
        panels=panels,
        rtol=tol,
        phi0=phi0,
        start=x.tolist(),
        closure=closure,
        section=section.tolist(),
        residue=float((2 - np.trace(monodromy)) / 4),
        determinant=float(np.linalg.det(monodromy)),
        monodromy=monodromy.tolist(),
    )
    assert closure < 1e-8 and np.all(np.linalg.norm(section[1:4] - x, axis=1) > 0.005)
    assert abs(out["determinant"] - 1) < 1e-7
    if check_axis:
        axis_start, _, _ = periodic_orbit([0.9432, 0.0], 1, segments, tol)
        axis = integrate(axis_start, 4, segments, tol, phases - phi0)
        if phi0 == 0.0:
            delta = path[:, :2] - axis[:, :2]
            angles = np.unwrap(np.arctan2(delta[:, 1], delta[:, 0]))
            winding = (angles[-1] - angles[0]) / (2 * np.pi)
            out["section_winding_four_field_periods"] = float(winding)
            out["iota_geometric_RZ"] = float(winding / (4 / 3))
            out["axis"] = axis_start.tolist()
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--panels", type=int, default=144)
    parser.add_argument("--tolerance", type=float, default=5e-10)
    parser.add_argument("--name", default="reference")
    parser.add_argument("--trim", type=Path)
    parser.add_argument("--seed", type=float, nargs=2, default=[0.91575, 0.0])
    parser.add_argument("--phi0", type=float, default=0.0)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    data = (
        json.loads((args.directory / "case.json").read_text())["reference"]
        if args.name == "reference"
        else json.loads((args.directory / (args.name + ".json")).read_text())
    )
    if args.trim:
        changes = np.array(json.loads(args.trim.read_text())["relative_changes"])
        original = np.array(data["currents"])
        modified = original * (1 + changes)
        assert (
            np.max(abs(changes)) < 0.01
            and abs(np.linalg.norm(modified) / np.linalg.norm(original) - 1) < 1e-12
        )
        data["currents"] = modified.tolist()
    out = audit(
        data,
        args.panels,
        args.tolerance,
        args.seed,
        args.phi0,
        check_axis=args.phi0 == 0.0,
    )
    print(json.dumps(out))
    if args.output:
        args.output.write_text(json.dumps(out, indent=2) + "\n")
