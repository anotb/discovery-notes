"""Filament Biot-Savart and Fourier geometry for a stellarator-symmetric case."""
import numpy as np
from numba import njit, prange


def surface_at(boundary, theta, phi):
    rc, zs = (np.array(boundary[k]) for k in ('r_cos', 'z_sin'))
    m, n = np.indices(rc.shape)
    m = m.ravel()
    n = (n.ravel() - rc.shape[1] // 2) * boundary['n_field_periods']
    phase = theta[..., None] * m - phi[..., None] * n
    sn, cs = np.sin(phase), np.cos(phase)
    r, z = cs @ rc.ravel(), sn @ zs.ravel()
    rt, zt = sn @ (-m * rc.ravel()), cs @ (m * zs.ravel())
    rp, zp = sn @ (n * rc.ravel()), cs @ (-n * zs.ravel())
    c, s = np.cos(phi), np.sin(phi)
    x = np.stack([r * c, r * s, z], axis=-1)
    xt = np.stack([rt * c, rt * s, zt], axis=-1)
    xp = np.stack([rp * c - r * s, rp * s + r * c, zp], axis=-1)
    normal = np.cross(xt, xp)
    area = np.linalg.norm(normal, axis=-1)
    return x, normal / area[..., None], area


def surface_grid(boundary, ntheta, nphi, half=True, shift=0.5):
    span = np.pi * (1 if half else 2) / boundary['n_field_periods']
    theta, phi = np.meshgrid((np.arange(ntheta) + shift) * 2 * np.pi / ntheta,
                             (np.arange(nphi) + shift) * span / nphi)
    return surface_at(boundary, theta.ravel(), phi.ravel())


def basis(order, t, derivative=0):
    modes = np.arange(-order, order + 1)
    f = np.abs(modes)
    arg = t[..., None] * f + derivative * np.pi / 2
    return np.where(modes < 0, np.sin(arg), np.cos(arg)) * f**derivative


def coefficients(coilset):
    keys = ('coil_x_n', 'coil_y_n', 'coil_z_n')
    return np.stack([np.asarray(coilset[k]) for k in keys], axis=2)


def with_coefficients(coilset, coeff):
    result = dict(coilset)
    for j, key in enumerate(('coil_x_n', 'coil_y_n', 'coil_z_n')):
        result[key] = coeff[:, :, j].tolist()
    return result


def transforms(nfp):
    matrices = []
    signs = []
    for phi in np.arange(nfp) * 2 * np.pi / nfp:
        c, s = np.cos(phi), np.sin(phi)
        rot = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        matrices.extend([rot, rot @ np.diag([1, -1, -1])])
        signs.extend([1, -1])
    return np.stack(matrices), np.array(signs)


def curvature(tangent, acceleration):
    speed = np.linalg.norm(tangent, axis=-1)
    cross = np.cross(tangent, acceleration)
    return np.linalg.norm(cross, axis=-1) / speed**3


@njit(cache=True, parallel=True)
def field(points, positions, tangents, currents_scaled):
    """Periodic trapezoid quadrature of the analytic Fourier filament."""
    b = np.zeros_like(points)
    for p in prange(len(points)):
        px, py, pz = points[p]
        bx, by, bz = 0., 0., 0.
        for c in range(len(currents_scaled)):
            for j in range(positions.shape[1]):
                x, y, z = positions[c, j]
                vx, vy, vz = tangents[c, j]
                rx, ry, rz = px-x, py-y, pz-z
                q = rx*rx + ry*ry + rz*rz
                w = currents_scaled[c] / (q * np.sqrt(q))
                bx += w * (vy*rz - vz*ry)
                by += w * (vz*rx - vx*rz)
                bz += w * (vx*ry - vy*rx)
        b[p, 0], b[p, 1], b[p, 2] = bx, by, bz
    return b


@njit(cache=True, parallel=True)
def field_adjoint(points, weights, positions, tangents, currents_scaled):
    """Transpose Jacobian times weights, in coil-position and tangent space."""
    dr = np.empty_like(positions)
    dv = np.empty_like(tangents)
    nz = positions.shape[1]
    for i in prange(len(currents_scaled) * nz):
        c, j = i // nz, i % nz
        x, y, z = positions[c, j]
        vx, vy, vz = tangents[c, j]
        dx, dy, dz, dtx, dty, dtz = 0., 0., 0., 0., 0., 0.
        for p in range(len(points)):
            wx, wy, wz = weights[p]
            rx, ry, rz = points[p, 0]-x, points[p, 1]-y, points[p, 2]-z
            q = rx*rx + ry*ry + rz*rz
            w = currents_scaled[c] / (q * np.sqrt(q))
            triple = (vy*rz-vz*ry)*wx + (vz*rx-vx*rz)*wy + (vx*ry-vy*rx)*wz
            wr = 3 * triple * w / q
            dx += (vy*wz-vz*wy)*w + rx*wr
            dy += (vz*wx-vx*wz)*w + ry*wr
            dz += (vx*wy-vy*wx)*w + rz*wr
            dtx += (ry*wz-rz*wy)*w
            dty += (rz*wx-rx*wz)*w
            dtz += (rx*wy-ry*wx)*w
        dr[c, j, 0], dr[c, j, 1], dr[c, j, 2] = dx, dy, dz
        dv[c, j, 0], dv[c, j, 1], dv[c, j, 2] = dtx, dty, dtz
    return dr, dv


@njit(cache=True, parallel=True)
def segment_field(points, vertices, amps):
    """Exact field of each straight segment of a closed current polygon."""
    b = np.zeros_like(points)
    for p in prange(len(points)):
        px, py, pz = points[p]
        bx, by, bz = 0., 0., 0.
        for c in range(len(amps)):
            ax, ay, az = vertices[c, -1]
            for x, y, z in vertices[c]:
                ux, uy, uz = px-ax, py-ay, pz-az
                vx, vy, vz = px-x, py-y, pz-z
                a = np.sqrt(ux*ux + uy*uy + uz*uz)
                d = np.sqrt(vx*vx + vy*vy + vz*vz)
                dot = ux*vx + uy*vy + uz*vz
                w = 1e-7 * amps[c] * (a+d) / (a*d*(a*d+dot))
                bx += w * (uy*vz - uz*vy)
                by += w * (uz*vx - ux*vz)
                bz += w * (ux*vy - uy*vx)
                ax, ay, az = x, y, z
        b[p, 0], b[p, 1], b[p, 2] = bx, by, bz
    return b


def expand(values, matrices):
    return np.einsum('kij,ctj->kcti', matrices, values).reshape(-1, values.shape[1], 3)


def reduce(values, matrices, ncoils):
    return np.einsum('kij,kcti->ctj', matrices,
                     values.reshape(len(matrices), ncoils, values.shape[1], 3))
