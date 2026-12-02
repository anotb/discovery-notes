"""Enclose the sharp competitive ratio; audit the trial density and a finite example."""

from flint import arb, ctx

ctx.prec = 144
L = arb(2).log()


def extremum():
    # f(x)/x^2=-1/2+sum_{n>=3} (n+1)x^(n-2)/n! is strictly
    # increasing. On the high-k branch the derivative has sign of
    # 2(2 ln 2-1)-(2-2 ln 2)*k, negative already at k=2 ln 2.
    def f(x):
        return (1+x)*x.exp() - (1+2*x+2*x**2)
    assert 2*(2*L-1)-(2-2*L)*2*L < 0
    lo, hi = arb(1)/2, arb(2)/3
    assert f(lo)<0 and f(hi)>0 and hi<L
    for _ in range(90):
        mid=(lo+hi)/2
        if f(mid)<0:
            lo=mid
        else:
            assert f(mid)>0
            hi=mid
    k=2*lo.union(hi)
    charge=-2*(-k/2).expm1()/k
    ratio=(1+k)*charge**2
    assert arb("1.24411304180419146896361") < ratio < arb("1.24411304180419146896362")
    return k,ratio


def comparator_identities(k):
    # These sample checks guard the sign and normalization on either
    # side of the switch; the identities themselves are symbolic.
    a=1-2*L/k if k>2*L else arb(0)
    c=1/(1+k*a).sqrt()
    Q=c*(a-2*(-k*(1-a)/2).expm1()/k)
    # For x=exp(k*(s-a)/2), m(s)=(A*x^2-x)/(c*Q) on s>=a.
    A=2*(-k*(1-a)/2).exp()
    end=(k*(1-a)/2).exp()
    def tail(x):
        return (A*(end**2-x**2)-2*(end-x))/(k*c*Q)
    assert tail(arb(1)).contains(1)
    for i in range(13):
        x=(k*(1-a)*i/24).exp()
        m=(A*x*x-x)/(c*Q)
        assert (m+k*tail(x)-x/(c*Q)).contains(0)
    if a>0:
        assert (k-1/(c*Q)).contains(0)


def finite_example(k):
    # Informed current I=exp(-kt/2)/Q. Pointwise,
    # F*T_F[I] <= F/(F-k)*I^2 and k*T_e[I] <= k*integral(I^2).
    F=arb(10)**13
    e=1/F
    Q=-2*(-k/2).expm1()/k
    constant=-(-F).expm1()-k*(-e).expm1()/e
    ratio=constant*Q**2*(1-k/F)
    assert ratio>arb("1.2441130418039")
    return ratio


if __name__=="__main__":
    k,r=extremum()
    comparator_identities(k)
    comparator_identities(arb(3))
    print("k =",k)
    print("Sharp limiting ratio =",r)
    print("Explicit finite-rate example, ratio at least",finite_example(k))
