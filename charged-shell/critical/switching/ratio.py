"""Enclose the relative switching barrier from the certified critical quartic."""

from pathlib import Path
import sys
import numpy as np
from flint import ctx

# Install in charged-shell/critical/switching/; the verifier uses the same
# physical energy units and the same isometric soft-mode coordinates.
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import prove

CASES = {
    "yukawa": ("37.71127153690", "37.71127153692", "0.340601", "0.340603"),
    "riesz": ("24.81442972886", "24.81442972888", "0.318274", "0.318286"),
}


def check(kind):
    lo, hi, left, right = map(prove.B, CASES[kind])
    points, spans, even_basis = prove.local_basis()
    # The earlier full bracket contains one crossing. Establish that this
    # smaller interval contains that same crossing with strict endpoint signs.
    original = prove.BRACKETS[kind]
    assert prove.B(original[0]) < lo < hi < prove.B(original[1])
    for t, negative in ((lo, 0), (hi, 5)):
        odd, _, _ = prove.hessians(points, spans, even_basis, t, kind)
        ev, vec = np.linalg.eigh(prove.array(odd))
        prove.verify_inertia(odd, vec / np.sqrt(np.abs(ev)), negative)
    odd, even, terms = prove.hessians(points, spans, even_basis, lo.union(hi), kind)
    ev, vec = np.linalg.eigh(prove.array(odd))
    full = prove.dyadic_matrix(vec)
    prove.verify_inertia(full.transpose() * full, np.eye(32), 0)
    soft = prove.dyadic_matrix(vec[:, :5])
    rest = prove.dyadic_matrix(vec[:, 5:])
    block = rest.transpose() * odd * rest
    prove.verify_inertia(block, np.eye(27), 0)
    prove.verify_inertia(
        even, np.linalg.inv(np.linalg.cholesky(prove.array(even)).T), 0
    )
    X = soft - rest * block.solve(rest.transpose() * odd * soft)
    raw, gradient = prove.quartic(points, spans, even_basis, terms, X)
    reduced = prove.symmetric_gram(
        raw - gradient.transpose() * even.solve(gradient) / 2
    )
    alpha, beta = prove.symmetry_coefficients(points, spans, X, reduced)
    # The angular invariant is 1/6 in either well and 1/4 at the minimax.
    well = alpha + beta / 6
    saddle = alpha + beta / 4
    assert 0 < well and well < saddle
    ratio = beta / (12 * alpha + 3 * beta)
    assert left < ratio < right
    print(kind, f"quartic-normalized barrier in ({CASES[kind][2]}, {CASES[kind][3]})")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O.")
    ctx.prec = 192
    for kind in CASES:
        check(kind)
