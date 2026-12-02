"""Three controls simple enough to write down; all use time-averaged current one."""
from decimal import Decimal as D
from certify import certify, LOG2_HI


def constant_lower():
    # Evaluate (1-e^-x)*(1+(1-log(2))/x)^2 with downward rounding.
    x = D("2.56556")
    retained = (1-(-x).exp().next_plus()).next_minus()
    factor = (1+((1-LOG2_HI).next_minus()/x).next_minus()).next_minus()
    return (retained*(factor*factor).next_minus()).next_minus()


def main():
    lo = constant_lower()
    hi,_,_ = certify([1])
    four,_,_ = certify([1041,1021,991,947])
    # For I(t)=21/20-t/25-9t^2/100, integral_0^1 I = 1.
    # It decreases throughout, so left endpoints give a pointwise majorant.
    # I(k/n) = (105 n^2 - 4kn - 9k^2)/(100 n^2).
    n = 4096
    left = [105*n*n-4*k*n-9*k*k for k in range(n)]
    quad,_,_ = certify(left,weight_total=100*n**3)
    print("constant lower",lo)
    print("constant upper",hi)
    print("four-stage 1.041, 1.021, 0.991, 0.947 upper",four)
    print("quadratic 1.05 - 0.04t - 0.09t^2 upper",quad)
    assert D("1.1571491")<lo<hi<D("1.15715")
    assert four < D("1.110")
    assert quad < D("1.105")


if __name__ == "__main__":
    main()
