"""Enclose the positive stationary root and sharp constant using standard Python."""
from decimal import Decimal as D, localcontext, ROUND_FLOOR, ROUND_CEILING


def exponential_interval(x):
    # Decimal.exp is correctly rounded to nearest even. Neighboring
    # representable numbers therefore enclose the mathematical value.
    v=x.exp()
    return v.next_minus(),v.next_plus()


def stationary_sign(k):
    x=k/2
    a,b=exponential_interval(x)
    with localcontext() as c:
        c.rounding=ROUND_FLOOR
        left=(1+x)*a-(2*x*x+2*x+1)
    with localcontext() as c:
        c.rounding=ROUND_CEILING
        right=(1+x)*b-(2*x*x+2*x+1)
    if left>0:return 1
    if right<0:return -1
    raise ValueError("Unresolved sign")


def enclose():
    with localcontext() as c:
        c.prec=70
        lo,hi=D('1.226015'),D('1.226016')
        assert stationary_sign(lo)<0<stationary_sign(hi)
        # Decimal endpoints have at most 28 places. All polynomial terms
        # inside stationary_sign are then exact at 70-digit precision.
        for _ in range(20):
            mid=(lo+hi)/2
            if stationary_sign(mid)<0:
                lo=mid
            else:
                hi=mid
        # At stationarity exp(k/2)=k+2/(k+2), so the constant equals
        # 4 (1+k)^3/(k^2+2k+2)^2. For decimal endpoints these polynomials
        # need enough precision for all intermediate products.
        c.prec=170
        c.rounding=ROUND_FLOOR
        low=4*(1+lo)**3/(hi*hi+2*hi+2)**2
        c.rounding=ROUND_CEILING
        high=4*(1+hi)**3/(lo*lo+2*lo+2)**2
        assert D('1.24411304180') < low <= high < D('1.24411304181')
        return lo,hi,low,high


if __name__=="__main__":
    lo,hi,low,high=enclose()
    print("k in",lo,hi)
    print("ratio in",low,high)
