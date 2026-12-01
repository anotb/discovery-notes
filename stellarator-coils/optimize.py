"""Find shorter Fourier representations with fixed coil currents."""
import argparse
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree

from coilphysics import (basis, coefficients, expand, field, field_adjoint, reduce,
                         surface_grid, transforms, with_coefficients)


def arclength_refit(coeff, order):
    t = np.linspace(0, 2 * np.pi, 8193)
    samples = basis(coeff.shape[1] // 2, t) @ coeff
    equal_t = np.linspace(0, 2 * np.pi, 4096, endpoint=False)
    fits = []
    for curve in samples:
        arc = np.r_[0, np.cumsum(np.linalg.norm(np.diff(curve, axis=0), axis=1))]
        uniform_arc = equal_t * (arc[-1] / (2 * np.pi))
        uniform = np.stack([np.interp(uniform_arc, arc, coord) for coord in curve.T], axis=1)
        fits.append(np.linalg.lstsq(basis(order, equal_t), uniform, rcond=None)[0])
    return np.stack(fits)


def truncate(coeff, order):
    mid = coeff.shape[1] // 2
    return coeff[:, mid-order:mid+order+1, :].copy()


def penalty(residual, scale, weight, peak_weight=0):
    residual = np.maximum(residual, 0) / scale
    ix = np.argmax(residual)
    value = 0.5 * (weight * np.mean(residual**2) + peak_weight * residual.flat[ix]**2)
    grad = weight / (scale * residual.size) * residual
    grad.flat[ix] += peak_weight / scale * residual.flat[ix]
    return value, grad


class Problem:
    def __init__(self, case, seed, args):
        order, ntheta, nphi, nq, geo = args.order, args.theta, args.phi, args.nq, args.geo
        coilset = case['reference']
        self.count = len(seed)
        self.shape = seed.shape
        self.matrices, signs = transforms(coilset['n_field_periods'])
        self.scale_currents = np.kron(signs, coilset['currents']) * (2 * np.pi / nq * 1e-7)
        self.points, self.normals, area = surface_grid(case['boundary'], ntheta, nphi)
        self.area = area / np.mean(area)
        angle = np.arange(nq) * 2 * np.pi / nq
        self.q0, self.q1 = (basis(order, angle, d) for d in range(2))
        gt = np.arange(geo) * 2 * np.pi / geo
        self.g0, self.g1, self.g2 = (basis(order, gt, d) for d in range(3))
        surface_period, _, _ = surface_grid(case['boundary'], 136, 154, half=False)
        surface = expand(surface_period[None], self.matrices[::2]).reshape(-1, 3)
        self.surface_tree = cKDTree(surface)
        self.peak_target = args.peak_target
        self.peak_weight = args.peak_weight
        self.field_weight = args.weight
        self.cc_target = args.cc_target
        self.cp_target = args.cp_target
        self.k_target = args.curvature_target
        self.max_length = args.length_target
        self.scaling = (0.04 / (1. + np.abs(np.arange(-order, order+1)) / 3))[None, :, None]
        self.seed = seed
        self.pairs = []
        x = expand(self.g0 @ seed, self.matrices)
        for i in range(self.count):
            for j in range(i+1, len(x)):
                ds = cKDTree(x[j]).query(x[i])[0]
                if np.min(ds) < 0.16:
                    self.pairs.append((i, j))
        self.last = {}

    def objective(self, vector):
        coeff = self.seed + self.scaling * vector.reshape(self.shape)
        positions = expand(self.q0 @ coeff, self.matrices)
        tangents = expand(self.q1 @ coeff, self.matrices)
        b = field(self.points, positions, tangents, self.scale_currents)
        bmag = np.linalg.norm(b, axis=-1)
        residual = np.einsum('ij,ij->i', self.normals, b) / bmag
        p_value, p_grad = penalty(np.abs(residual) - self.peak_target, 0.01, self.peak_weight, 0)
        f_rescaled = residual / 0.01
        value = self.field_weight * (0.5 * np.average(f_rescaled**2, weights=self.area) + p_value)
        lam = self.field_weight * (self.area * residual / 0.01**2 / len(self.points)
                                   + p_grad * np.sign(residual))
        r_grad_b = (self.normals - residual[:, None] * b / bmag[:, None]) / bmag[:, None]
        x_adj, v_adj = field_adjoint(self.points, lam[:, None] * r_grad_b, positions,
                                     tangents, self.scale_currents)
        grad = self.q0.T @ reduce(x_adj, self.matrices, self.count)
        grad += self.q1.T @ reduce(v_adj, self.matrices, self.count)

        x = self.g0 @ coeff
        v = self.g1 @ coeff
        a = self.g2 @ coeff
        speed = np.linalg.norm(v, axis=-1)
        cross = np.cross(v, a)
        crossnorm = np.linalg.norm(cross, axis=-1)
        curv = crossnorm / speed**3
        denom = np.maximum(crossnorm, 1e-12) * speed**3
        k_value, k_grad = penalty(curv - self.k_target, 15., 8., 1.)
        value += k_value
        v_grad = k_grad[:, :, None] * (np.cross(a, cross) / denom[:, :, None]
                    - (3 * curv / speed**2)[:, :, None] * v)
        a_grad = k_grad[:, :, None] * np.cross(cross, v) / denom[:, :, None]
        grad += self.g1.T @ v_grad + self.g2.T @ a_grad

        length_quadrature = len(self.matrices) * 2 * np.pi / self.g0.shape[0]
        length = length_quadrature * np.sum(speed)
        excess = max(length - self.max_length, 0)
        value += 0.5 * (excess / 4.)**2
        grad += self.g1.T @ (excess / 16. * length_quadrature * v / speed[:, :, None])

        flat = x.reshape(-1, 3)
        cp_distance, j = self.surface_tree.query(flat)
        cp_val, cp_grad = penalty(self.cp_target-cp_distance, 0.012, 12., 3.)
        value += cp_val
        xgrad = -cp_grad[:, None] * (flat - self.surface_tree.data[j]) / cp_distance[:, None]
        grad += self.g0.T @ xgrad.reshape(x.shape)
        xf = expand(x, self.matrices)
        cc_grad = np.zeros_like(xf)
        trees = [cKDTree(c) for c in xf]
        min_cc = np.inf
        for i, j in self.pairs:
            d, indices = trees[j].query(xf[i])
            min_cc = min(min_cc, d.min())
            cc_val, lam = penalty(self.cc_target-d, 0.014, 1., 2.)
            value += cc_val
            gij = -lam[:, None] * (xf[i] - xf[j, indices]) / d[:, None]
            cc_grad[i] += gij
            np.add.at(cc_grad[j], indices, -gij)
        grad += self.g0.T @ reduce(cc_grad, self.matrices, self.count)

        self.last = dict(cost=value, rms=np.sqrt(np.average(residual**2, weights=self.area)),
                         peak=np.max(np.abs(residual)), cc=min_cc, cp=cp_distance.min(),
                         k=curv.max(), length=length)
        return value, (grad * self.scaling).ravel().copy()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('out', type=Path)
    parser.add_argument('--order', type=int, default=5)
    parser.add_argument('--theta', type=int, default=38)
    parser.add_argument('--phi', type=int, default=24)
    parser.add_argument('--nq', type=int, default=96)
    parser.add_argument('--geo', type=int, default=160)
    parser.add_argument('--weight', type=float, default=1)
    parser.add_argument('--peak-target', type=float, default=0.0068)
    parser.add_argument('--peak-weight', type=float, default=4)
    parser.add_argument('--cc-target', type=float, default=0.0448)
    parser.add_argument('--cp-target', type=float, default=0.131)
    parser.add_argument('--curvature-target', type=float, default=34.)
    parser.add_argument('--length-target', type=float, default=87.7)
    parser.add_argument('--maxiter', type=int, default=200)
    parser.add_argument('--start', type=Path)
    parser.add_argument('--arclength', action='store_true')
    parser.add_argument('--gradcheck', action='store_true')
    args = parser.parse_args()
    case = json.loads(Path(__file__).with_name('case.json').read_text())
    raw = coefficients(case['reference'] if args.start is None else json.loads(args.start.read_text()))
    if args.order > raw.shape[1]//2:
        pad = args.order - raw.shape[1]//2
        seed = np.pad(raw, ((0, 0), (pad, pad), (0, 0)))
    else:
        seed = arclength_refit(raw, args.order) if args.arclength else truncate(raw, args.order)
    problem = Problem(case, seed, args)
    iters = 0
    start = time.perf_counter()

    def save(x):
        coeff = seed + problem.scaling * x.reshape(seed.shape)
        args.out.write_text(json.dumps(with_coefficients(case['reference'], coeff), indent=2)+'\n')

    def callback(x):
        nonlocal iters
        iters += 1
        if iters % 50 == 0:
            print(iters, round(time.perf_counter()-start, 2), problem.last, flush=True)
        if iters % 50 == 0:
            save(x)

    x0 = np.zeros(seed.size)
    value, g = problem.objective(x0)
    print('initial', problem.last, flush=True)
    if args.gradcheck:
        rng = np.random.default_rng(4)
        direction = rng.normal(size=seed.size)
        step = 1e-6
        finite = (problem.objective(x0+step*direction)[0]-problem.objective(x0-step*direction)[0]) / (2*step)
        print('directional derivative', finite, g@direction, flush=True)
    result = minimize(problem.objective, x0, jac=True, method='L-BFGS-B', callback=callback,
                      options={'maxiter':args.maxiter,'maxcor':30, 'gtol':1e-10,'ftol':1e-13})
    print('final', result.message, result.nit, problem.last, flush=True)
    save(result.x)


if __name__ == '__main__':
    main()
