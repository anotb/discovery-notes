"""Interval certificate for the sharp product of the step responses of a cooling kernel and its resolvent."""

from fractions import Fraction as F
from itertools import product
from math import comb
import numpy as np
import sympy as sp
from flint import arb, arb_series, fmpq, ctx

ctx.prec = 185


def num(q):
    q = F(q)
    return arb(fmpq(q.numerator, q.denominator))


def interval(a, b):
    return a.union(b)


S = num(F(311, 125))


# The nonzero root in (1,2) is unique: the derivative of exp(t)-1-2*t
# changes sign once above 0, giving the same property for exp(t)-1-t-tÂ².
def root():
    lo, hi = F(1), F(2)
    for i in range(150):
        m = (lo + hi) / 2
        x = num(m)
        v = x.expm1() - x - x * x
        if v < 0:
            lo = m
        else:
            assert v > 0
            hi = m
    return interval(num(lo), num(hi))


L = root()
U = S / (S + L)
BEST = -(-L).expm1() * (1 + 1 / L)


def g(x):
    return (1 - (-S * (1 - x) / x).exp()) / (1 - x)


def cubic():
    # P(0)=1, P(1)=s; solve for the two interior Hermite conditions.
    # Use P=1+(s-1)x+x(1-x)[b+c(x-u)].
    gu = g(arb_series([U, 1], prec=2))
    b = (gu[0] - 1 - (S - 1) * U) / (U * (1 - U))
    c = (gu[1] - (S - 1) - (1 - 2 * U) * b) / (U * (1 - U))
    return [arb(1), S - 1 + b - c * U, c - (b - c * U), -c]


C = cubic()


def evaluate(x, coeffs=C):
    z = arb(0)
    for c in coeffs[::-1]:
        z = z * x + c
    return z


def chk_g():
    assert C[1] > 0 and C[1] + 2 * C[2] + 3 * C[3] > 0 and C[3] < 0
    # At x<=1/100, multiply the desired P>=1/(1-x) by 1-x,
    # factor out x; terms bounded on [0,1/100].
    tiny = interval(num(0), num(F(1, 100)))
    assert evaluate(tiny, [C[1] - 1, C[2] - C[1], C[3] - C[2], -C[3]]) > 0
    # At x>=.99, Taylor e^-v>=1-v+vÂ²/2-vÂ³/6. Put y=1-x and
    # multiply P(x)-upper_g(x) by xÂ³/y; P(1)=s removes the constant.
    z = sp.symbols("z")
    pp = [sp.Poly((1 - z) ** (i + 3) - 1, z) for i in range(4)]
    # three subtractions from the Taylor upper
    pp.append(sp.Poly(-((1 - z) ** 2 - 1), z))
    pp.append(sp.Poly(z * (1 - z) / 2, z))
    pp.append(sp.Poly(-z * z / 6, z))
    weights = C + [S, S**2, S**3]
    coeffs = [sum(w * num(p.nth(i)) for w, p in zip(weights, pp)) for i in range(1, 7)]
    assert evaluate(tiny, coeffs) > 0
    # Strict curvature around the interior double contact, certified by
    # interval Taylor jets on each of these rational cells.
    a, b = F(57, 100), F(60, 100)
    assert num(a) < U < num(b)
    for j in range(3000):
        left = a + (b - a) * j / 3000
        right = left + (b - a) / 3000
        t = interval(num(left), num(right))
        gg = g(arb_series([t, 1], prec=3))
        assert C[2] + 3 * C[3] * t > gg[2]
    # Between those three special neighbourhoods, P and g increase.
    # Monotonic g follows from exp(st)>=1+st+stÂ² at t=(1-x)/x, s>=2.
    todo = [(F(1, 100), a), (b, F(99, 100))]
    leaves = 0
    while todo:
        l, h = todo.pop()
        if evaluate(num(l)) > g(num(h)):
            leaves += 1
        else:
            assert h - l > F(1, 2**45)
            m = (l + h) / 2
            todo.extend([(l, m), (m, h)])
    print("G majorized", leaves, flush=True)


def bernstein_coefficients(poly, dims):
    shape = tuple(n + 1 for n in dims)
    out = np.zeros(shape, dtype=object)
    for exp, coef in poly.terms():
        for idx in product(*(range(a, n + 1) for a, n in zip(exp, dims))):
            v = F(coef)
            for k, a, n in zip(idx, exp, dims):
                v *= F(comb(k, a), comb(n, a))
            out[idx] += v
    return np.array([num(q) for q in out.flat], dtype=object).reshape(shape)


def table():
    x, q, r = sp.symbols("x q r")

    def M(x, q, r):
        y = 1 - x
        return [1, x, x * x + x * y * q, x * (x + y * q) ** 2 + x * y * q * (1 - q) * r]

    l = M(x, q, r)
    h = M(1 - x, 1 - q, 1 - r)
    dims = (6, 4, 2)
    T = np.full(tuple(i + 1 for i in dims), -BEST * S, dtype=object)
    for i in range(4):
        for j in range(4):
            v = bernstein_coefficients(sp.Poly(l[i] * h[j], x, q, r), dims)
            for ix in np.ndindex(v.shape):
                T[ix] += C[i] * C[j] * v[ix]
    return T


def split(a, axis):
    t = a.swapaxes(axis, 0)
    n = t.shape[0] - 1
    l = np.empty_like(t)
    r = np.empty_like(t)
    for i in range(n + 1):
        l[i] = t[0]
        r[n - i] = t[-1]
        t = (t[:-1] + t[1:]) / 2
    return l.swapaxes(0, axis), r.swapaxes(0, axis)


def chk_product():
    T = table()
    # Exchange kernel and resolvent to restrict the variance fraction q<=1/2.
    T = split(T, 1)[0]
    todo = [(T, ((F(0), F(1)), (F(0), F(1, 2)), (F(0), F(1))))]
    nsign = nlocal = 0
    while todo:
        a, box = todo.pop()
        if all(v < 0 for v in a.flat):
            nsign += 1
            continue
        # F(x,0,r) independent of r. Its second x derivative is
        # negative locally and its stationary point is the Hermite contact.
        (l, h), (b, q), _ = box
        xi = interval(num(l), num(h)).union(U)
        p_q = np.diff(a, axis=1)
        # F(x,0) = P(x)*(s+(1-s)x)-s*best.
        second = (2 * C[2] + 6 * C[3] * xi) * (S + (1 - S) * xi) + 2 * (1 - S) * (
            C[1] + 2 * C[2] * xi + 3 * C[3] * xi**2
        )
        if b == 0 and second < 0 and all(v < 0 for v in p_q.flat):
            nlocal += 1
            continue
        assert min(h - l, q - b) > F(1, 2**85), box
        # This choice affects only the subdivision count.
        axis = max(
            range(3),
            key=lambda j: max(
                float(abs(y).upper()) for y in np.diff(a, n=2, axis=j).flat
            ),
        )
        subs = split(a, axis)
        lo, hi = box[axis]
        mid = (lo + hi) / 2
        for sub, side in zip(subs, [(lo, mid), (mid, hi)]):
            child = list(box)
            child[axis] = side
            todo.append((sub, tuple(child)))
    print("product globally certified", nsign, nlocal, BEST)


if __name__ == "__main__":
    chk_g()
    chk_product()
