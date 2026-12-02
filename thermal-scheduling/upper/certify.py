"""All-time, all-cooling-rate upper bound using decimal exp and exact integer arithmetic."""
import argparse
import json
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR, getcontext
from fractions import Fraction as F
from pathlib import Path


getcontext().prec = 80
SCALE = 10**24
LOG2_LO = D(2).ln().next_minus()
LOG2_HI = D(2).ln().next_plus()


def ceil_div(x, y):
    return (x+y-1)//y


def ceil_int(x):
    return int(x.to_integral_value(rounding=ROUND_CEILING))


def floor_int(x):
    return int(x.to_integral_value(rounding=ROUND_FLOOR))


def rate_factor(rate):
    """Upper bound on 1/(lambda H*(lambda))."""
    if rate <= LOG2_LO:
        return ((rate.exp().next_plus()-1).next_plus() / (rate*rate)).next_plus()
    assert rate >= LOG2_HI
    a = (1 - LOG2_LO).next_plus()
    v = (1 + (a/rate).next_plus()).next_plus()
    return (v*v).next_plus()


def maximum_at_rate(rate, powers, descending):
    # rate is dyadic, and the number of stages is a power of two.
    # The decimal quotient and its sign flip below are exact.
    n = len(powers)
    decay = (-rate/n).exp()
    hi = ceil_int((decay.next_plus()*SCALE).next_plus())
    lo = floor_int((decay.next_minus()*SCALE).next_minus())
    state, peak = 0, 0
    for power in powers:
        if descending and power <= peak:
            # True future states are convex combinations of the current state
            # and subsequent powers, all bounded by this running peak.
            break
        state = ceil_div(hi*state+(SCALE-lo)*power, SCALE)
        peak = max(peak,state)
    factor = rate_factor(rate)
    return (D(peak)/SCALE*factor).next_plus()


def certify(weights, subdivisions=1024, stop_exponent=14, weight_total=None):
    n = len(weights)
    assert n > 0 and n & (n-1) == 0 and all(isinstance(w,int) and w>0 for w in weights)
    assert subdivisions > 0 and subdivisions & (subdivisions-1) == 0
    # Default currents are n*w/sum(w). A supplied denominator can certify a
    # pointwise staircase majorant for a continuous waveform of known mean.
    total = sum(weights) if weight_total is None else weight_total
    powers = [ceil_div(SCALE*(n*w)**2, total**2) for w in weights]
    descending = all(a>=b for a,b in zip(powers,powers[1:]))
    # lambda=0: H*=1 and peak T is the integral of I^2.
    zero = F(n*sum(w*w for w in weights),total*total)
    max_endpoint = (D(zero.numerator)/D(zero.denominator)).next_plus()
    # On [0,1/2], log(H*) is concave. On each remaining grid interval [x,y],
    # (log H*)'' <= 1/x^2 on both sides of log(2), with matching first
    # derivatives at log(2). The secant exceeds log(H*) by <= ((y-x)/x)^2/8.
    # For each evaluation time log(T) lies below its own secant (Holder).
    for k in range(-1,stop_exponent):
        left = D(2)**k
        step = left/subdivisions
        for j in range(subdivisions):
            max_endpoint = max(max_endpoint,maximum_at_rate(left+j*step,powers,descending))
    end = D(2)**stop_exponent
    max_endpoint = max(max_endpoint,maximum_at_rate(end,powers,descending))
    secant_factor = (D(1)/(8*subdivisions**2)).exp().next_plus()
    finite = (max_endpoint*secant_factor).next_plus()
    # Every state lambda*T is a weighted average of 0 and stage powers.
    # The rate factor decreases for lambda >= 2^stop_exponent.
    tail = (D(max(powers))/SCALE*rate_factor(end)).next_plus()
    return max(finite,tail),max_endpoint,tail


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("waveform",type=Path,nargs="?",default=Path(__file__).with_name("witness1024.json"))
    p.add_argument("--subdivisions",type=int,default=1024)
    args=p.parse_args()
    ws=json.loads(args.waveform.read_text(encoding="utf-8"))["weights"]
    result,grid,tail=certify(ws,args.subdivisions)
    print(f"{len(ws)} equal-duration stages; normalized current mean = 1 exactly")
    print("max grid upper",grid)
    print("tail upper",tail)
    print("all-time all-rate upper",result)
    if len(ws)==1024:
        assert result < D("1.103063")
