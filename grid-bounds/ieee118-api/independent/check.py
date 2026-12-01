# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Independent complex-voltage and interval-arithmetic replay of the 118-bus endpoints."""

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib, json, re
from flint import arb, acb, arb_mat, acb_mat, fmpq, ctx

HERE = Path(__file__).resolve().parent
INPUT = HERE / "inputs"
ctx.prec = 384


def exact(x):
    t = Fraction(str(x))
    return fmpq(t.numerator, t.denominator)


def model():
    raw = (HERE.parent / "pglib_opf_case118_ieee__api.m").read_bytes()
    assert (
        hashlib.sha256(raw).hexdigest()
        == "8a2c3bc2f086181a67d786b93397477189563d3c5615fc47c7df063f5a64a7ef"
    )
    src = re.sub(r"%[^\n]*", "", raw.decode())

    def mat(name):
        t = re.search(r"\bmpc\." + name + r"\s*=\s*\[([^\]]+)\]", src)[1]
        return [[exact(x) for x in row.split()] for row in t.split(";") if row.strip()]

    buses, gens, branches, cost = [mat(k) for k in ["bus", "gen", "branch", "gencost"]]
    base = exact(re.search(r"\bmpc\.baseMVA\s*=\s*([^;]+)", src)[1])
    assert (
        base == 100
        and len(buses) == 118
        and len(gens) == 54
        and len(branches) == 186
        and len(cost) == len(gens)
    )
    ids = {int(b[0]): i for i, b in enumerate(buses)}
    assert len(ids) == len(buses) and all(b[11] >= b[12] > 0 for b in buses)
    assert all(g[7] == 1 and g[8] >= g[9] and g[3] >= g[4] for g in gens)
    assert all(c[0] == 2 and c[3] == 3 and c[4] >= 0 for c in cost)
    Y = acb_mat(len(buses), len(buses))
    for i, b in enumerate(buses):
        Y[i, i] = acb(arb(b[4] / base), arb(b[5] / base))
    edges = []
    for line in branches:
        i, j = [ids[int(t)] for t in line[:2]]
        tap = line[8] or fmpq(1)
        assert (
            tap > 0
            and line[9] == 0
            and line[10] == 1
            and line[5] > 0
            and -90 < line[11] <= line[12] < 90
        )
        y = 1 / acb(arb(line[2]), arb(line[3]))
        charging = acb(0, arb(line[4] / 2))
        a, b, d = (y + charging) / tap**2, -y / tap, y + charging
        Y[i, i] += a
        Y[i, j] += b
        Y[j, i] += b
        Y[j, j] += d
        edges.append((i, j, a, b, d, line[5], line[11], line[12]))
    return base, buses, gens, cost, edges, Y, ids


def positive_pivot(B):
    pivots = []
    for i in range(B.nrows()):
        p = B[i, i].real
        assert p > 0, ("inconclusive Hermitian LDL pivot", i, p)
        pivots.append(float(p.lower()))
        for j in range(i + 1, B.nrows()):
            z = B[j, i].conjugate() / p
            for k in range(j, B.nrows()):
                B[k, j] -= B[k, i] * z
    return min(pivots)


def lower(net, claims):
    name = "cross"
    base, bus, gen, cost, edges, Y, ids = net
    n = len(bus)
    witness = json.loads((INPUT / (name + ".json")).read_bytes())
    den = witness["denominator"]
    scale = witness["objective_scale"]
    q = lambda x: fmpq(x, den)
    assert den > 0 and scale > 0
    assert len(witness["balance"]) == n and len(witness["thermal"]) == len(
        witness["angle"]
    ) == len(edges)
    assert all(len(row) == n for row in witness["voltage"])
    lam = [tuple(map(q, row)) for row in witness["balance"]]
    K = acb_mat(n, n)
    C = arb(0)
    at = [[g for g in gen if int(g[0]) == int(row[0])] for row in bus]
    bounds = []
    offsets = [[fmpq(0), fmpq(0)] for b in bus]
    fixed = []
    for i, row in enumerate(bus):
        bounds.append(
            [
                (sum((g[a] for g in at[i]), fmpq(0)) - row[b]) / base
                for a, b in [(9, 2), (8, 2), (4, 3), (3, 3)]
            ]
        )
        if all(all(g[k] == 0 for k in [3, 4, 8, 9]) for g in at[i]):
            fixed.append(i)
        p, r = lam[i]
        s, t = [q(v[i]) for v in witness["voltage"]]
        assert s >= 0 and t >= 0
        C += s * row[12] ** 2 - t * row[11] ** 2 - (p * row[2] + r * row[3]) / base
        K[i, i] += t - s
        for j in range(n):
            K[j, i] -= (acb(arb(p), arb(r)) * Y[i, j]).conjugate()

    def current(values, mu):
        if not mu:
            return
        for j, y in values:
            for k, z in values:
                K[j, k] += mu * y.conjugate() * z

    def nodecurrent(i, mu):
        current([(j, Y[i, j]) for j in range(n) if Y[i, j] != 0], mu)

    nvar = 0
    for i, planes, mult in witness["variable_current"]:
        a, b, c = map(q, planes)
        mu = q(mult)
        assert 0 <= i < n and mu >= 0
        if not mu:
            continue
        nvar += 1
        lo, hi, ql, qh = bounds[i]
        vl, vu = bus[i][12] ** 2, bus[i][11] ** 2
        # A convex function on a box is at most the largest vertex value.
        d = max(
            (p * p + r * r) / v - a * p - b * r - c * v
            for p, r, v in product((lo, hi), (ql, qh), (vl, vu))
        )
        offsets[i][0] -= mu * a
        offsets[i][1] -= mu * b
        C += mu * ((a * bus[i][2] + b * bus[i][3]) / base - d)
        K[i, i] -= mu * c
        nodecurrent(i, mu)
    for key, t in witness["current_secants"].items():
        i = int(key)
        mu = q(t)
        assert i in fixed and mu >= 0
        lo, hi, ql, qh = bounds[i]
        assert lo == hi and ql == qh
        l, u = bus[i][12] ** 2, bus[i][11] ** 2
        k = mu * (lo**2 + ql**2) / (l * u)
        C -= k * (l + u)
        K[i, i] += k
        nodecurrent(i, mu)
    for g, c in zip(gen, cost, strict=True):
        i = ids[int(g[0])]
        a = c[4] / scale
        b = c[5] / scale + (lam[i][0] + offsets[i][0]) / base
        qs = (lam[i][1] + offsets[i][1]) / base
        pg = [g[9], g[8]]
        if a > 0 and g[9] <= -b / (2 * a) <= g[8]:
            pg.append(-b / (2 * a))
        C += (
            min(a * p * p + b * p for p in pg)
            + min(qs * g[4], qs * g[3])
            + c[6] / scale
        )
    nline = 0
    for e, (i, j, ff, ft, tt, limit, low, high) in enumerate(edges):
        for side, (u, v, h) in enumerate([(i, j, ff), (j, i, tt)]):
            lamline = acb(*[arb(q(a)) for a in witness["thermal"][e][side]])
            C -= abs(lamline) * limit / base
            K[u, u] += (lamline * h).conjugate()
            K[v, u] += (lamline * ft).conjugate()
            if witness.get("line_current"):
                mu = q(witness["line_current"][side][e])
                assert mu >= 0
                if mu:
                    nline += 1
                vl, vu = bus[u][12] ** 2, bus[u][11] ** 2
                alpha = mu * (limit / base) ** 2 / (vl * vu)
                K[u, u] += alpha
                C -= alpha * (vl + vu)
                current([(u, h), (v, ft)], mu)
        l, r = map(q, witness["angle"][e])
        assert l >= 0 and r >= 0
        low_tan = (arb(low) * arb.pi() / 180).tan()
        hi_tan = (arb(high) * arb.pi() / 180).tan()
        K[j, i] += acb(l * low_tan - r * hi_tan, arb(l - r))
    ncross = 0
    connected = {(i, j) for i, j, *_ in edges}
    rt3 = arb(3).sqrt()
    half = fmpq(1, 2)
    for i, j, kind, tag, v in witness.get("cross_cuts", []):
        assert (
            i in fixed
            and ((i, j) in connected or (j, i) in connected)
            and kind in range(4)
            and tag in range(4)
        )
        assert v >= 0
        if not v:
            continue
        assert all(lo >= -30 and hi <= 30 for a, b, ff, ft, tt, ra, lo, hi in edges)
        ncross += 1
        s = acb(-arb(bus[i][2] / base), -arb(bus[i][3] / base))
        assert s != 0
        a, b = bus[i][12] ** 2, bus[i][11] ** 2
        l, u = bus[j][12] / bus[i][11], bus[j][11] / bus[i][12]
        # t=Re(z V_i conj(V_j)), v=|V_i|^2, d=Re(z I_i conj(V_j)/conj(S_i)), t=v*d.
        direction, low, high = [
            (acb(1), l * rt3 / 2, u),
            (acb(0, -1), -u * half, u * half),
            (acb(1, -1), l * (rt3 - 1) / 2, u * (rt3 + 1) / 2),
            (acb(1, 1), l * (rt3 - 1) / 2, u * (rt3 + 1) / 2),
        ][kind]
        corner_v, corner_d, sgn = [
            (a, low, 1),
            (b, high, 1),
            (b, low, -1),
            (a, high, -1),
        ][tag]
        lamcut = sgn * q(v)
        K[i, i] += lamcut * corner_d
        K[j, i] -= lamcut * direction
        for k in range(n):
            if Y[i, k] != 0:
                K[j, k] += lamcut * corner_v * direction * Y[i, k] / s.conjugate()
        C -= lamcut * corner_v * corner_d
    zero = [i for i in fixed if bus[i][2] == bus[i][3] == 0]
    keep = [i for i in range(n) if i not in zero]
    assert len(zero) == 10
    block = lambda rows, cols: acb_mat([[Y[i, j] for j in cols] for i in rows])
    A = -block(zero, zero).solve(block(zero, keep))
    T = acb_mat(n, len(keep))
    for k, i in enumerate(keep):
        T[i, k] = 1
    for t, i in enumerate(zero):
        for k in range(len(keep)):
            T[i, k] = A[t, k]
    adj = lambda M: M.conjugate().transpose()
    H = adj(T) * ((K + adj(K)) / 2) * T
    # Prove positive definiteness directly, optionally crediting a uniform positive
    # voltage penalty. None of the supplier's PSD factor or shift enters this test.
    rho = exact("3e-8")
    B = acb_mat(H)
    for k in range(len(keep)):
        B[k, k] -= rho
    piv = positive_pivot(B)
    L = scale * (C + rho * sum(bus[i][12] ** 2 for i in keep))
    cert = exact(claims[name + "_lower"])
    assert arb(cert) < L
    diagfile = INPUT / (name + "-diagonal.json")
    diagonal = None
    if diagfile.is_file():
        d = [exact(v) for v in json.loads(diagfile.read_text())]
        assert len(d) == len(keep)
        B = H * arb(scale)
        for k, t in enumerate(d):
            B[k, k] -= t
        pivot2 = positive_pivot(B)
        L2 = scale * C + sum(
            min(t * bus[i][12] ** 2, t * bus[i][11] ** 2) for i, t in zip(keep, d)
        )
        assert L2 > L
        diagonal = dict(
            min_pivot=pivot2,
            floor_micro=int((L2 * 10**6).floor().unique_fmpz()),
            bound=str(L2),
        )
        L = L2
    return dict(
        source=name,
        supplied=float(cert),
        bound=str(L),
        floor_micro=int((L * 10**6).floor().unique_fmpz()),
        diagonal=diagonal,
        eliminated_bus_ids=[int(bus[i][0]) for i in zero],
        positive_variable_facets=nvar,
        positive_branch_current_cuts=nline,
        positive_cross_cuts=ncross,
        strict_hermitian_shift=str(rho),
        min_interval_pivot=piv,
    )


def upper(net, claims):
    base, bus, gen, cost, edges, Y, ids = net
    n = len(bus)
    center = json.loads((INPUT / "center.json").read_text())
    raw = list(map(exact, center["c"].split()))
    r = exact(center["r"])
    assert r > 0 and len(raw) >= 2 * n
    init = [acb(arb(raw[1 + i]), arb(raw[n + i]) if i else 0) for i in range(n)]
    unknowns = [
        ("x", j - 1) if j <= n else ("y", j - n) for j in map(int, center["s"].split())
    ]
    assert len(set(unknowns)) == len(unknowns) and all(
        (k == "x" and 0 <= i < n) or (k == "y" and 1 <= i < n) for k, i in unknowns
    )
    gmap = {ids[int(g[0])]: i for i, g in enumerate(gen)}
    assert len(gmap) == len(gen)
    constraints = []
    for i, b in enumerate(bus):
        g = gen[gmap[i]] if i in gmap else [fmpq(0)] * 10
        for k, lo, hi, load in [("p", 9, 8, 2), ("q", 4, 3, 3)]:
            if g[lo] == g[hi]:
                constraints.append((i, k, (g[lo] - b[load]) / base))
    m = len(constraints)
    assert m == len(unknowns) == 163

    def vbox(rr):
        v = init.copy()
        for axis, k in unknowns:
            interval = arb(0, rr)
            v[k] += acb(interval, 0) if axis == "x" else acb(0, interval)
        return acb_mat([[v0] for v0 in v])

    def jac(V):
        I = Y * V
        J = arb_mat(m, m)
        for r0, (i, k, _) in enumerate(constraints):
            for a, (axis, j) in enumerate(unknowns):
                d0 = I[i, 0].conjugate() if i == j else acb(0)
                d1 = V[i, 0] * Y[i, j].conjugate()
                dv = d0 + d1 if axis == "x" else acb(0, 1) * (d0 - d1)
                J[r0, a] = dv.real if k == "p" else dv.imag
        return J

    v = vbox(0)
    I = Y * v
    F = arb_mat(m, 1)
    for j, (i, k, t) in enumerate(constraints):
        s = v[i, 0] * I[i, 0].conjugate()
        F[j, 0] = (s.real if k == "p" else s.imag) - t
    C = jac(v).inv()
    eye = arb_mat(m, m)
    for i in range(m):
        eye[i, i] = 1
    step = C * F
    R = eye - C * jac(vbox(r))
    kappa = max(sum(abs(R[i, j]) for j in range(m)) for i in range(m))
    radius = max(abs(step[i, 0]) for i in range(m))
    assert kappa < 1 and radius + kappa * r < r, (kappa, radius, r)
    small = (radius / (1 - kappa)).upper() * fmpq(1001, 1000)
    assert small < r
    v = vbox(small)
    I = Y * v
    obj = arb(0)
    slacks = {"voltage": [], "dispatch": [], "phase": [], "thermal": []}
    for i, b in enumerate(bus):
        mag = abs(v[i, 0])
        assert b[12] <= mag <= b[11], ("voltage", i)
        slacks["voltage"].extend([mag - b[12], b[11] - mag])
        if i in gmap:
            j = gmap[i]
            g = gen[j]
            cc = cost[j]
            generation = v[i, 0] * I[i, 0].conjugate() * base + acb(
                arb(b[2]), arb(b[3])
            )
            for x, l, h in [
                (generation.real, g[9], g[8]),
                (generation.imag, g[4], g[3]),
            ]:
                if l < h:
                    assert l <= x <= h, ("generation", j, x, l, h)
                    slacks["dispatch"].extend([x - l, h - x])
            p = generation.real if g[9] != g[8] else arb(g[9])
            obj += cc[4] * p**2 + cc[5] * p + cc[6]
    assert all(v[i, 0].real > 0 for i in range(n))
    theta = [(v[i, 0].imag / v[i, 0].real).atan() * 180 / arb.pi() for i in range(n)]
    for i, j, a, c, d, limit, lo, hi in edges:
        ang = theta[i] - theta[j]
        assert lo <= ang <= hi
        slacks["phase"].extend([ang - lo, hi - ang])
        for ii, jj, y in [(i, j, a), (j, i, d)]:
            s = base * v[ii, 0] * (y * v[ii, 0] + c * v[jj, 0]).conjugate()
            assert abs(s) <= limit
            slacks["thermal"].append(limit - abs(s))
    assert obj < exact(claims["catalogue_upper"])
    return dict(
        upper_cost=str(obj),
        ceiling_micro=int((obj.upper() * 10**6).ceil().unique_fmpz()),
        equations=m,
        root_radius_upper=float(small.upper()),
        contraction_upper=float(kappa.upper()),
        branch_count=len(edges),
        minimum_slacks={
            k: min(float(x.lower()) for x in xs) for k, xs in slacks.items()
        },
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled")
    net = model()
    claims = json.loads((INPUT / "claims.json").read_text())
    out = {
        "catalogue_lower": str(exact(claims["catalogue_lower"])),
        "catalogue_upper": str(exact(claims["catalogue_upper"])),
        "precision_bits": ctx.prec,
        "lower": {},
    }
    out["lower"]["cross"] = lower(net, claims)
    out["upper"] = upper(net, claims)
    assert out["lower"]["cross"]["floor_micro"] >= 245867270584
    assert out["upper"]["ceiling_micro"] <= 249615004913
    (HERE / "report.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))
