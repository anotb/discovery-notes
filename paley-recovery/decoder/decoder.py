"""Independent exact Paley-neighborhood decoder using an F2 linear system."""

from functools import lru_cache
from math import isqrt
from numbers import Integral

import numpy as np


@lru_cache(maxsize=6)
def plan(p):
    if p % 4 != 3 or any(p % d == 0 for d in range(2, isqrt(p) + 1)):
        raise ValueError("A prime congruent to 3 modulo 4 is required.")
    roc = {(i * i) % p for i in range(1, p)}
    chi = np.array([0] + [1 if i in roc else -1 for i in range(1, p)], dtype=np.int64)
    return chi, -chi


def profile(word, p):
    """Return every labeled cyclic correlation of a p-bit word (one bit means −1)."""
    all_bits = (1 << p) - 1
    return [
        p - 2 * (word ^ (((word << i) & all_bits) | (word >> (p - i)))).bit_count()
        for i in range(p)
    ]


def mask(arr):
    return sum(1 << int(i) for i in np.flatnonzero(arr))


def convolve(x, y):
    n = len(x)
    conv = np.convolve(x, y)
    out = conv[:n].copy()
    out[:-1] += conv[n:]
    return out


def xor_solve(columns, rhs):
    """Solve a binary column system with bitsets, returning a point and kernel basis."""
    basis = {}
    kernel = []
    for i, col in enumerate(columns):
        coeff = 1 << i
        while col:
            p = col.bit_length() - 1
            if p not in basis:
                basis[p] = (col, coeff)
                break
            a, b = basis[p]
            col ^= a
            coeff ^= b
        if col == 0:
            kernel.append(coeff)
    particular = 0
    while rhs:
        p = rhs.bit_length() - 1
        if p not in basis:
            return None, kernel
        col, coeff = basis[p]
        rhs ^= col
        particular ^= coeff
    return particular, kernel


def recover(c, radius, with_diagnostics=False):
    """Return all centered near-Paley words compatible with a complete integer profile.

    Each result is an integer whose i-th bit is set exactly when f(i) = -1.
    Invalid integer profiles return an empty set. Unsupported parameter and input
    types or parameters raise TypeError or ValueError. With diagnostics the second returned item is the
    nullspace dimension, or None when rejection preceded the linear solve.
    """
    if isinstance(radius, (bool, np.bool_)) or not isinstance(radius, Integral):
        raise TypeError("The radius must be a nonnegative integer.")
    radius = int(radius)
    c = np.asarray(c)
    if c.ndim != 1 or c.size < 3:
        raise ValueError("Expected a full, one-dimensional cyclic correlation profile.")
    if c.dtype.kind not in "iu" and (
        c.dtype.kind != "O"
        or any(
            isinstance(x, (bool, np.bool_)) or not isinstance(x, Integral) for x in c
        )
    ):
        raise ValueError("Every correlation must be an integer.")
    p = len(c)
    if radius < 0 or 4 * radius**2 >= p:
        raise ValueError("Radius outside the rounding guarantee.")
    chi, reversed_chi = plan(p)

    def finish(result, kdim=None):
        return (result, kdim) if with_diagnostics else result

    if c[0] != p or np.any(c < -p) or np.any(c > p) or np.any(c[1:] != c[:0:-1]):
        return finish(set())
    c = c.astype(np.int64)
    if np.any((c - p) % 4):
        return finish(set())
    z = c + 1
    z[0] -= p + 1 + 4 * radius
    half = (convolve(reversed_chi, z) + p) // (2 * p)
    odd = chi - half
    if np.max(abs(odd)) > 1 or odd[0] or np.any(odd[1:] != -odd[:0:-1]):
        return finish(set())
    support = (odd == 0).astype(np.int64)
    required = c + convolve(odd, odd) - convolve(support, support)
    if np.any(required % 4):
        return finish(set())
    rhs = mask((required // 4) % 2)
    sup = mask(support)
    all_bits = (1 << p) - 1

    def rot(b, d):
        return ((b << d) & all_bits) | (b >> (p - d))

    pairs = [(0,)] + [(i, p - i) for i in range(1, (p + 1) // 2) if support[i]]
    cols = []
    for pair in pairs:
        ccol = 0
        for j in pair:
            # Column of the linear map 1_S*Q + Q(X²) in characteristic two.
            ccol ^= rot(sup, j) ^ (1 << ((2 * j) % p))
        cols.append(ccol)
    part, ker = xor_solve(cols, rhs)
    if part is None:
        return finish(set(), len(ker))
    ans = set()
    sign_base = mask(odd < 0)
    paley = mask(chi < 0)
    for choice in range(1 << len(ker)):
        candidate = part
        for j, k in enumerate(ker):
            if choice >> j & 1:
                candidate ^= k
        word = sign_base
        for i, pair in enumerate(pairs):
            if candidate >> i & 1:
                for j in pair:
                    word |= 1 << j
        if ((word ^ paley) & ~1).bit_count() <= radius and np.array_equal(
            profile(word, p), c
        ):
            ans.add(word)
    return finish(ans, len(ker))
