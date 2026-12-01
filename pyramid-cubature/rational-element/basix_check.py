"""Assemble the nodal mass, diffusion and elasticity matrices using FEniCS Basix."""

from itertools import product
import json
from pathlib import Path
import basix
import numpy as np
from rule import six_points


def tabulate(element, samples):
    rows = np.asarray(samples)
    t = 1 - rows[:, 2]
    # Basix uses base [0,1]^2 and apex (0,0,1). The map has determinant 1/4.
    points = np.column_stack(((rows[:, 0] + t) / 2, (rows[:, 1] + t) / 2, rows[:, 2]))
    values = element.tabulate(1, points)[:, :, :, 0]
    return values[0], np.moveaxis(values[1:4], 0, -1), rows[:, 3] / 4, points


def product_rule():
    # Gauss-Jacobi for the normalized height measure 3t²dt on [0,1].
    # The monic quadratic orthogonal to 1,t is t²-(4/3)t+2/5.
    roots = np.sort(np.roots([1, -4 / 3, 2 / 5]))
    r1, r2 = roots
    weights = [(r2 - 0.75) / (r2 - r1), (0.75 - r1) / (r2 - r1)]
    return [
        (t * a / np.sqrt(3), t * b / np.sqrt(3), 1 - t, float(w) / 3)
        for t, w in zip(roots, weights)
        for a, b in product((-1, 1), repeat=2)
    ]


def assemble(bundle, jac, diffusion, elasticity, varying=False):
    values, grad, w, points = bundle
    weights = abs(np.linalg.det(jac)) * w
    physical = grad @ np.linalg.inv(jac)
    mass = values.T @ (weights[:, None] * values)
    k = weights * (1 + 0.5 * points[:, 2]) if varying else weights
    stiff = np.einsum("qia,ab,qjb,q->ij", physical, diffusion, physical, k)
    strain = np.zeros((len(w), 15, 6))
    for i in range(5):
        x, y, z = physical[:, i].T
        strain[:, 3 * i, 0] = x
        strain[:, 3 * i, 3] = y
        strain[:, 3 * i, 5] = z
        strain[:, 3 * i + 1, 1] = y
        strain[:, 3 * i + 1, 3] = x
        strain[:, 3 * i + 1, 4] = z
        strain[:, 3 * i + 2, 2] = z
        strain[:, 3 * i + 2, 4] = y
        strain[:, 3 * i + 2, 5] = x
    elastic = np.einsum("qia,ab,qjb,q->ij", strain, elasticity, strain, weights)
    return mass, stiff, elastic


def main():
    cell = basix.CellType.pyramid
    element = basix.create_element(
        basix.ElementFamily.P, cell, 1, basix.LagrangeVariant.equispaced
    )
    assert element.dim == 5
    p, w = basix.make_quadrature(cell, 8)
    q = element.tabulate(1, p)[:, :, :, 0]
    reference = q[0], np.moveaxis(q[1:4], 0, -1), w, p
    six = tabulate(element, six_points())
    eight = tabulate(element, product_rule())
    assert abs(np.sum(six[2]) - 1 / 3) < 1e-14
    rng = np.random.default_rng(681933)
    errors = np.zeros((2, 3))
    neg = 0.0
    for n in range(32):
        jac = np.eye(3)
        if n:
            a, _ = np.linalg.qr(rng.normal(size=(3, 3)))
            b, _ = np.linalg.qr(rng.normal(size=(3, 3)))
            jac = a @ np.diag(np.exp(rng.uniform(-1.1, 1.1, 3))) @ b.T
        a = rng.normal(size=(3, 3))
        diff = a.T @ a + np.eye(3)
        b = rng.normal(size=(6, 6))
        elas = b.T @ b + np.eye(6)
        target = assemble(reference, jac, diff, elas)
        for i, rule in enumerate((six, eight)):
            trial = assemble(rule, jac, diff, elas)
            errors[i] = np.maximum(
                errors[i],
                [
                    np.linalg.norm(m - t) / np.linalg.norm(t)
                    for m, t in zip(trial, target)
                ],
            )
        k = assemble(reference, jac, diff, elas, True)[1]
        six_k = assemble(six, jac, diff, elas, True)[1]
        eight_k = assemble(eight, jac, diff, elas, True)[1]
        neg = max(neg, np.linalg.norm(six_k - k) / np.linalg.norm(k))
        assert np.linalg.norm(eight_k - k) / np.linalg.norm(k) < 2e-12
    assert errors.max() < 2e-12 and neg > 1e-4
    print(
        "FEniCS Basix",
        basix.__version__,
        "pyramid, 32 affine maps, reference points",
        len(w),
    )
    print(
        "Worst relative Frobenius errors for [mass, diffusion, elasticity]:",
        errors.tolist(),
    )
    print(
        "Linear-in-height conductivity negative control, max relative six-point error:",
        neg,
    )


if __name__ == "__main__":
    main()
