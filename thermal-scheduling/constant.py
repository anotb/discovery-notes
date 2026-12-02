"""Certify the exact-worst-rate bracket for the constant unit input."""
from mpmath import iv

iv.dps = 40
c = 1 - iv.ln(2)


def sign_function(rate):
    return 2 * c * iv.expm1(rate) - rate * (rate + c)


def constant_ratio(rate):
    return (-iv.expm1(-rate)) * (1 + c / rate) ** 2


# On (0,ln 2), the ratio is 2(cosh(rate)-1)/rate^2 and increases.
# Above ln 2 the derivative has the opposite sign of sign_function.
# Its second derivative changes sign once, so it has at most three
# distinct nonnegative zeros by Rolle's theorem. Its signs near 0,
# at ln 2 and at infinity give exactly one zero above ln 2.
lo = iv.mpf("2.565560")
hi = iv.mpf("2.565565")
assert sign_function(lo) < 0 and sign_function(hi) > 0
assert sign_function(iv.ln(2)) < 0
for _ in range(28):
    mid = (lo + hi) / 2
    if sign_function(mid) < 0:
        lo = mid
    else:
        assert sign_function(mid) > 0
        hi = mid
root = iv.mpf([lo.a, hi.b])
ratio = constant_ratio(root)
assert ratio > iv.mpf("1.157149167551") and ratio < iv.mpf("1.157149167553")
print("worst cooling rate", root)
print("peak ratio of constant input", ratio)
