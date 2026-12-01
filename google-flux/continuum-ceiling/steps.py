"""First equal-step ReCirq-order formula to fall inside the all-time ceiling at t=2.7."""
from flint import arb
from certify import cert_angle, digital, decimal_bounds


if __name__=="__main__":
    r=cert_angle()
    # Independent outward decimals certified by the spectral checker at this exact angle.
    supremum_floor=arb(22352370406610835819)/10**24
    supremum_ceil=arb(22352370406610835820)/10**24
    for n in range(1,38):
        trajectory,norm=digital(r,n)
        assert norm.contains(1)
        if n<=36:
            assert trajectory[-1]>supremum_ceil
        else:
            assert trajectory[-1]<supremum_floor
        if n in (9,18,27,36,37):
            print(n,decimal_bounds(trajectory[-1]))
    print("At fixed t=2.7, the first equal-step count inside the all-time ceiling is 37.")
