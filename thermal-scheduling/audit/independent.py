"""Independent Arb replay of the one-switch lower bound and full-profile upper bound."""

from fractions import Fraction
import json
import math
from pathlib import Path
import sys

from flint import arb, ctx

ctx.prec = 112
LOG_TWO = arb(2).log()
C = 1 - LOG_TWO
SWITCH = arb("1.12158")
LIMIT = arb("1.10306275")


def number(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def absorbed(value):
    return -(-value).expm1()


def first_rate(t):
    # Floating-point guesses are rounded to explicit rational witnesses.
    # Any chosen rate > log 2 supplies a valid necessary condition.
    t = float(t)
    lo, hi = 1.0, 40.0/t
    c = 1-math.log(2)
    def strength(rate):
        return -math.expm1(-rate*t)*(1+c/rate)**2
    for _ in range(52):
        a, b = (2*lo+hi)/3, (lo+2*hi)/3
        if strength(a) < strength(b):
            lo = a
        else:
            hi = b
    return number(Fraction(round((lo+hi)*500_000),1_000_000))


def exclude_switch(left,right):
    # A nondecreasing two-level current is already ruled out by the
    # constant-current comparison below (Chebyshev, then Jensen).
    # Otherwise A>=1>=B and Q=1. Bounding the first endpoint gives A<=U.
    x,y = number(left),number(right)
    upper = SWITCH.sqrt()
    if left:
        rate = first_rate(left)
        assert rate > LOG_TWO
        cap = (SWITCH / ((1+C/rate)**2 * absorbed(rate*x))).sqrt()
        if cap < upper:
            upper = cap
    if upper < 1:
        return True
    if right == 1:
        return False
    for rate in (arb("2.246"), arb("2.566"), arb("1.95")):
        w = (-rate*(1-x)).exp()*absorbed(rate*x)
        v = absorbed(rate*(1-y))
        # At t=1 the exact heat times lambda dominates w*A² + v*B².
        # B=(1-t*A)/(1-t) >= max(0,(1-y*A)/(1-y)).
        # The resulting convex quadratic in A has its unconstrained
        # minimum at center <= 1/y, below the positive-part breakpoint.
        denom = w*(1-y)**2 + v*y**2
        center = v*y/denom
        if upper < center:
            energy = w*upper**2 + v*((1-y*upper)/(1-y))**2
        elif center < 1:
            energy = w+v
        else:
            energy = w*v/denom
        if energy*(1+C/rate)**2 > SWITCH:
            return True
    return False


def switch_bound():
    # A nondecreasing profile has nondecreasing I². Positive association
    # with the increasing terminal kernel gives T(1) >= T_const(1).
    # For constant I, lambda*T=1-exp(-lambda).
    p = arb("2.56556")
    assert absorbed(p)*(1+C/p)**2 > arb("1.15714")
    todo = [(Fraction(0),Fraction(1))]
    count = 0
    while todo:
        x,y=todo.pop()
        if exclude_switch(x,y):
            count+=1
        else:
            assert y-x > Fraction(1,2**30), (x,y)
            m=(x+y)/2
            todo.extend(((x,m),(m,y)))
    return count


def norm_heat(rate):
    # lambda times the clairvoyant minimum peak.
    if rate < LOG_TWO:
        return rate**2/rate.expm1()
    assert rate > LOG_TWO
    return (rate/(rate+C))**2


def upper_bound(path):
    weights=json.loads(path.read_text())['weights']
    assert weights and all(type(w) is int and w>0 for w in weights)
    assert all(a>=b for a,b in zip(weights,weights[1:]))
    n=len(weights)
    powers=[(arb(n*w)/sum(weights))**2 for w in weights]
    # T is a positive integral of exponentials in lambda, hence convex.
    # Its ordinary linear chord is an upper bound. To compare this with
    # H, control the secant error of H by sup H'' times (q-p)^2/8:
    # for lambda >= log(2), H''/H = 2*(lambda-2*c)/(lambda*(lambda+c)^2)
    # <= 2/lambda². For smaller rates, H=1/integral_0^1 exp(lambda*s) ds,
    # so H''/H = E[s]^2 - Var[s] <= 1. The two branches join in C^1.
    # On a cell starting at p>=1/2 this yields sup H'' <= 2*H(p)/p².
    # Since lambda*H increases and H decreases, H(p)/H(q) <= q/p.
    # Cells below 1/2 have H''<=1 and H>1/2, and get an absolute grid.
    bins=4096
    interp=1+(1+arb(1)/bins)/(4*bins**2)
    assert sum(powers)/n * interp < LIMIT
    # Arbitrarily fast cooling has lambda*T <= ||I||_infty².
    assert powers[0]/norm_heat(arb(2)**14) < LIMIT
    rates=[Fraction(j,2*bins) for j in range(1,bins)]
    for octave in range(-1,14):
        rates.extend(Fraction(2)**octave*(1+Fraction(j,bins))
                     for j in range(bins+int(octave==13)))
    for rational_rate in rates:
        rate=number(rational_rate)
        weight=absorbed(rate/n)
        threshold=LIMIT*norm_heat(rate)/interp
        u=arb(0)
        for p in powers:
            # Future powers decrease monotonically. Once the input
            # is below the threshold, a previous subthreshold state
            # and all remaining states are below it.
            if p < threshold:
                break
            u = u + weight*(p-u)
            assert u < threshold
    print(f"{n} levels: every time and cooling rate below 1.10306275")


if __name__=="__main__":
    print("One-switch ratio > 1.12158;",switch_bound(),"intervals")
    if len(sys.argv)>1:
        witness=Path(sys.argv[1])
    else:
        witness=Path(__file__).resolve().parents[1]/"upper"/"witness1024.json"
    upper_bound(witness)
