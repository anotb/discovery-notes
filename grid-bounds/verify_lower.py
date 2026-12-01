"""Verify the PGLib v23.07 small-angle lower certificates using exact rational arithmetic."""
from decimal import Decimal
from fractions import Fraction
import hashlib
import json
from math import isqrt
from pathlib import Path
import re

from flint import arb, ctx, fmpq as Q, fmpq_mat as Matrix
import argparse


ROOT = Path(__file__).resolve().parent
CASES = ("ieee57-sad", "epri39-sad")
ctx.prec = 256


def ensure(condition, message):
    if not condition:
        raise ValueError(message)


def decimal_rational(text):
    value = Fraction(Decimal(text))
    return Q(value.numerator, value.denominator)


def read_case(folder, record):
    source = (folder/(record["case"] + ".m")).read_bytes()
    ensure(hashlib.sha256(source).hexdigest() == record["input_sha256"], "Unexpected PGLib input")
    text = re.sub(r"%[^\n]*", "", source.decode())
    base = decimal_rational(re.search(r"mpc\.baseMVA\s*=\s*(.+?);", text)[1])

    def table(name):
        block = re.search(r"mpc\." + name + r"\s*=\s*\[(.*?)\];", text, re.S)[1]
        return [[decimal_rational(value) for value in row.split()]
                for row in block.split(";") if row.strip()]

    buses, gens, branches, costs = (table(key) for key in ("bus", "gen", "branch", "gencost"))
    ensure(all(row[12] > 0 for row in buses), "Strictly positive minimum voltage required")
    ensure(all(b[10] == 1 and b[9] == 0 and -90 < b[11] <= b[12] < 90 and b[5] > 0
               for b in branches), "Unexpected branch model")
    ensure(all(g[7] == 1 for g in gens), "Unexpected generator status")
    ensure(all(c[0] == 2 and c[3] == 3 and c[4] >= 0 for c in costs), "Unexpected cost model")
    return base, buses, gens, branches, costs


def build_lagrangian(base, buses, generators, branches, costs, witness):
    """Lagrangian after minimizing over independent boxed real and reactive dispatch."""
    n = len(buses)
    index = {int(bus[0]): i for i, bus in enumerate(buses)}
    denominator = witness["denominator"]
    scale = witness["objective_scale"]
    ensure(isinstance(denominator, int) and denominator > 0 and isinstance(scale, int) and scale > 0,
           "Invalid scaling")

    def multiplier(integer):
        ensure(type(integer) is int, "Expected an integer multiplier")
        return Q(integer, denominator)

    H = Matrix(2*n, 2*n)
    conductance = Matrix(n, n)
    susceptance = Matrix(n, n)
    constant = Q(0)
    lam = [[multiplier(x) for x in row] for row in witness["balance"]]

    def quadratic_term(i, j, coeff):
        if i == j:
            H[i, i] += coeff
        else:
            H[i, j] += coeff/2
            H[j, i] += coeff/2

    def voltage_product(i, j, real, imag):
        # W_ij = V_i conj(V_j), with voltage coordinates [Re(V), Im(V)].
        quadratic_term(i, j, real)
        quadratic_term(i+n, j+n, real)
        quadratic_term(i+n, j, imag)
        quadratic_term(i, j+n, -imag)

    for i, bus in enumerate(buses):
        pl, ql = lam[i]
        lower = multiplier(witness["voltage"][0][i])
        upper = multiplier(witness["voltage"][1][i])
        ensure(lower >= 0 and upper >= 0, "Negative voltage-bound multiplier")
        constant += lower*bus[12]**2 - upper*bus[11]**2 - (pl*bus[2] + ql*bus[3])/base
        voltage_product(i, i, upper-lower + (-pl*bus[4] + ql*bus[5])/base, Q(0))
        conductance[i, i] += bus[4]/base
        susceptance[i, i] += bus[5]/base

    for gen, cost in zip(generators, costs, strict=True):
        pl, ql = lam[index[int(gen[0])]]
        a = cost[4]/scale
        b = cost[5]/scale + pl/base
        points = [gen[9], gen[8]]
        if a > 0 and gen[9] <= -b/(2*a) <= gen[8]:
            points.append(-b/(2*a))
        constant += min(a*p*p + b*p for p in points) + cost[6]/scale
        constant += min(ql*gen[4]/base, ql*gen[3]/base)

    for line, branch in enumerate(branches):
        i, j = index[int(branch[0])], index[int(branch[1])]
        norm = branch[2]**2 + branch[3]**2
        g, s = branch[2]/norm, -branch[3]/norm
        tap = branch[8] or Q(1)
        yff = (g/tap**2, (s + branch[4]/2)/tap**2)
        yft = (-g/tap, -s/tap)
        ytt = (g, s + branch[4]/2)
        for a, z, (rg, ib) in ((i,i,yff), (i,j,yft), (j,i,yft), (j,j,ytt)):
            conductance[a, z] += rg
            susceptance[a, z] += ib

        for side, (a, z, diagonal) in enumerate(((i,j,yff), (j,i,ytt))):
            ax, ay = witness["thermal"][line][side]
            # ax*P + ay*Q <= ceil(hypot(ax,ay)) * S_max is valid for either end.
            squared = ax*ax + ay*ay
            rounded = isqrt(squared)
            radius = multiplier(rounded + int(rounded*rounded < squared))
            constant -= radius*branch[5]/base
            x = multiplier(ax) - lam[a][0]
            y = multiplier(ay) - lam[a][1]
            rg, ib = diagonal
            voltage_product(a, a, x*rg - y*ib, Q(0))
            rg, ib = yft
            voltage_product(a, z, x*rg - y*ib, x*ib + y*rg)

        lo, hi = (multiplier(x) for x in witness["angle"][line])
        ensure(lo >= 0 and hi >= 0, "Negative angle multiplier")
        # Rounding the lower tangent down and upper tangent up enlarges the
        # feasible wedge because Re(W_ij) is positive on these angle ranges.
        scale_angle = 10**12
        def tangent_bound(deg, upper):
            enclosure = (arb(deg) * arb.pi() / 180).tan() * scale_angle
            rounded = enclosure.ceil() if upper else enclosure.floor()
            integer = rounded.unique_fmpz()
            ensure(integer is not None, "Arb did not isolate the rounded tangent")
            return Q(int(integer), scale_angle)
        tl = tangent_bound(branch[11], False)
        th = tangent_bound(branch[12], True)
        voltage_product(i, j, tl*lo-th*hi, hi-lo)
    for key, integer in witness.get("current_secants", {}).items():
        i = int(key)
        bus = buses[i]
        mu = multiplier(integer)
        ensure(mu >= 0, "Invalid current secant multiplier")
        ensure(all(int(gen[0]) != int(bus[0]) or
                   not any(gen[j] != 0 for j in (3, 4, 8, 9)) for gen in generators),
               "Current secant applied to a bus with variable power injection")
        low, high = bus[12]**2, bus[11]**2
        slope = (bus[2]**2 + bus[3]**2)/(base**2 * low * high)
        constant -= mu*slope*(low + high)
        voltage_product(i, i, mu*slope, Q(0))
        # The two outer products are |(Y V)_i|^2 in rectangular coordinates.
        re_current = [conductance[i,j] for j in range(n)] + [-susceptance[i,j] for j in range(n)]
        im_current = [susceptance[i,j] for j in range(n)] + [conductance[i,j] for j in range(n)]
        support = [j for j in range(2*n) if re_current[j] or im_current[j]]
        for a in support:
            for b in support:
                H[a,b] += mu * (re_current[a]*re_current[b] + im_current[a]*im_current[b])
    return H, conductance, susceptance, constant


def eliminate_zero_current(H, G, B, buses, generators):
    n = len(buses)
    active = {int(g[0]) for g in generators if any(g[j] != 0 for j in (3,4,8,9))}
    zeros = [i for i, b in enumerate(buses) if int(b[0]) not in active and b[2] == b[3] == 0]
    keep = [i for i in range(n) if i not in zeros]
    z = zeros + [i+n for i in zeros]
    k = keep + [i+n for i in keep]

    def admittance(i, j):
        if i//n == j//n:
            return G[i%n, j%n]
        return (-1 if i < n else 1) * B[i%n, j%n]

    yz = Matrix([[admittance(i,j) for j in z] for i in z])
    yk = Matrix([[admittance(i,j) for j in k] for i in z])
    substitute = -yz.solve(yk)
    ensure(yz*substitute == -yk, "Zero-current substitution failed")
    T = Matrix(2*n, len(k))
    for j, row in enumerate(k):
        T[row,j] = 1
    for i, row in enumerate(z):
        for j in range(len(k)):
            T[row,j] = substitute[i,j]
    max_squared_norm = sum(buses[i][11]**2 for i in keep)
    return T.transpose()*H*T, max_squared_norm, len(zeros)


def verify(name):
    folder = ROOT/name
    expected = json.loads((folder/"endpoints.json").read_text())
    base, buses, generators, branches, costs = read_case(folder, expected)
    witness = json.loads((folder/"certificate.json").read_text())
    H, G, B, constant = build_lagrangian(base, buses, generators, branches, costs, witness)
    matrix, max_norm, zero_count = eliminate_zero_current(H, G, B, buses, generators)
    ensure(matrix == matrix.transpose(), "Expected a real symmetric quadratic form")
    n = matrix.nrows()
    factor = Matrix(n, n)
    d = witness["denominator"]
    for i, row in enumerate(witness["cholesky_lower"]):
        ensure(len(row) == i+1, "Malformed triangular factor")
        for j, integer in enumerate(row):
            factor[i,j] = Q(integer, d)
    shift = Q(witness["psd_shift_numerator"], d)
    ensure(shift >= 0, "Invalid shift")
    error = matrix - factor*factor.transpose()
    for i in range(n):
        error[i,i] += shift
    row_norm = max(sum(abs(error[i,j]) for j in range(n)) for i in range(n))
    # H_reduced = F F^T + error - shift I. Its least eigenvalue is at least
    # -(row_norm + shift). The voltage box bounds the remaining squared norm.
    lower = (constant - (row_norm + shift)*max_norm) * witness["objective_scale"]
    ensure(lower == Q(expected["lower_rational"]), "Exact lower-bound mismatch")
    ensure(lower >= decimal_rational(expected["lower_outward"]), "Display bound rounded inward")
    print(f"{zero_count} zero-current buses, {n} real voltage coordinates after elimination.")
    print(f"Exact lower certificate accepted. OPT >= {expected['lower_outward']} USD/h.")
    return lower


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=CASES)
    verify(parser.parse_args().case)
