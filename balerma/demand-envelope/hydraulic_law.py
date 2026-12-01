"""Darcy–Weisbach in EPANET's customary units with a continuous Dunlop transition."""


def coefficients(diameter_mm, length_m, rough_mm, cast, pi, ln):
    ft = cast("0.3048")
    dia = cast(str(diameter_mm)) / (1000 * ft)
    length = cast(str(length_m)) / ft
    rough = cast(str(rough_mm)) / cast(str(diameter_mm))
    s = cast("0.000011") * dia
    resistance = length / (2 * cast("32.2") * dia * (pi * dia**2 / 4) ** 2)
    b = cast("5.74") / cast(4000) ** cast("0.9")
    a = rough / cast("3.7")
    alpha = -2 / ln(cast(10))
    y3 = alpha * ln(a + b)
    fa = 1 / y3**2
    fb = (2 + cast("1.8") * alpha * b / ((a + b) * y3)) * fa
    cub = (
        7 * fa - fb,
        cast("0.128") - 17 * fa + cast("2.5") * fb,
        -cast("0.128") + 13 * fa - 2 * fb,
        cast("0.032") - 3 * fa + fb / 2,
    )
    return s, resistance, a, alpha, cub


def loss(flow_lps, coeff, cast, pi, ln):
    s, resistance, a, alpha, cub = coeff
    ft = cast("0.3048")
    q = flow_lps / cast("28.317")
    if q < 0:
        return -loss(-flow_lps, coeff, cast, pi, ln)
    re = 4 * q / (pi * s)
    if re <= 2000:
        return ft * 16 * pi * s * resistance * q
    if re >= 4000:
        y = a + cast("5.74") / re ** cast("0.9")
        f = 1 / (alpha * ln(y)) ** 2
    elif re > 2000 and re < 4000:
        r = re / 2000
        f = cub[0] + r * (cub[1] + r * (cub[2] + r * cub[3]))
    else:
        raise ArithmeticError("Flow interval overlaps a friction transition.")
    return ft * resistance * f * q * q
