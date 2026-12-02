"""Certify the best controller with one freely placed switch and the constant baseline.

Floating point selects positive dual multipliers. Every inequality that closes
a branch uses Arb ball arithmetic at exact dyadic or rational arguments.
"""

from fractions import Fraction as F
from math import log

from flint import arb, ctx

ctx.prec = 120
ONE = arb(1)
C = ONE - arb(2).log()
TARGET = arb("1.12158")


def ball(q):
    q = F(q)
    return arb(q.numerator) / q.denominator


def decay(x):
    return (-x).exp()


def absorbed(x):
    return -(-x).expm1()


def max_linear_quadratic(q, w, limit):
    # sup(q*u - w*u*u) on [0, limit]. Both formulas enclose the value
    # at equality; using the unrestricted one is safe if balls overlap.
    if q > 2 * w * limit:
        return q * limit - w * limit**2
    if w > 0:
        return q*q / (4*w)
    return q*limit


def multiplier(y, z, w, v, a, b, k):
    def cost(m):
        u = min(a, y/(2*m*w)) if w else a
        h = min(b, z/(2*m*v)) if v else b
        return w*u*u + v*h*h
    low, high = 0., 1.
    while cost(high) > k:
        high *= 2
    for _ in range(32):
        mid = (low + high)/2
        if cost(mid) > k:
            low = mid
        else:
            high = mid
    return ball(F(max(1, round(high*10**9)), 10**9))


def exclude(left, right):
    # For t in [x,y], the true switch heat coefficients dominate
    # those below, while t*A + (1-t)*B <= y*A + (1-x)*B.
    x, y = ball(left), ball(right)
    z = 1-x
    mid = float((left+right)/2)
    # This approximate rate affects only which valid inequality we try.
    g = max(1, round(1000*(3.98 - 1.30*log(mid/.51))/mid))
    p = ball(F(g, 1000))
    assert p > arb(2).log()
    cap = TARGET.sqrt()  # follows from the arbitrarily fast cooling limit
    a = cap
    if left:
        first = (TARGET / ((1+C/p)**2 * absorbed(p*x))).sqrt()
        if first < a:
            a = first
    for qq in ('2.246', '2.566', '1.95'):
        q = arb(qq)
        w = decay(q*(1-x))*absorbed(q*x)
        v = absorbed(q*(1-y))
        k = TARGET / (1+C/q)**2
        mu = multiplier(*(float(t) for t in (y,z,w,v,a,cap,k)))
        total = mu*k + max_linear_quadratic(y,mu*w,a) + max_linear_quadratic(z,mu*v,cap)
        if total < 1:
            return True
    return False


def oracle(rate):
    if rate == 0:
        return ONE
    if rate < arb(2).log():
        return rate / rate.expm1()
    assert rate > arb(2).log()
    return rate/(rate+C)**2


def run_heat(rate,t,a,b):
    if rate == 0:
        first = a*a*t
        return first, first+b*b*(1-t)
    first = a*a*absorbed(rate*t)/rate
    return first, decay(rate*(1-t))*first+b*b*absorbed(rate*(1-t))/rate


def bounded_profile(t, a, ceiling):
    t, a = ball(t), ball(a)
    b = (1-t*a)/(1-t)
    ceiling = arb(ceiling)
    # For lambda >= 64, T <= max(a,b)^2/lambda.
    assert max(a,b)**2 * (1+C/64)**2 < ceiling
    def accepts(lo,hi):
        first,last=run_heat(ball(lo),t,a,b)
        # Both numerator and oracle decrease in the cooling rate.
        return max(first,last) < ceiling * oracle(ball(hi))
    return subdivide(F(0), F(64), accepts)


def subdivide(left, right, accepts):
    todo = [(left,right)]
    leaves = 0
    while todo:
        x,y = todo.pop()
        if accepts(x,y):
            leaves += 1
            continue
        assert y-x > F(1,2**34), (x,y)
        m = (x+y)/2
        todo.extend(((x,m),(m,y)))
    return leaves


if __name__ == '__main__':
    cells = subdivide(F(0),F(1),exclude)
    boxes = bounded_profile(F(51,100),F(102864,100000),'1.12161')
    a,b=run_heat(arb("2.56556"),ball(F(1,2)),ONE,ONE)
    assert b/oracle(arb("2.56556")) > arb("1.15714")
    base = bounded_profile(F(1,2),F(1),'1.15716')
    print(f'Any two levels, any switch: 1.12158 < optimum < 1.12161 ({cells} switch intervals, {boxes} rate intervals).')
    print(f'Constant current: 1.15714 < worst ratio < 1.15716 ({base} rate intervals).')
