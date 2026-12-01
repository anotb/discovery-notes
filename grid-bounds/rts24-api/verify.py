"""Direct complex-voltage interval verification of both IEEE RTS-24 API endpoints."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import argparse
import re

from flint import arb, arb_mat, acb, acb_mat, fmpq, ctx


HERE = Path(__file__).resolve().parent
INPUT = HERE / "inputs/v23.07.m"
HASH = "4ff9ccae95cb7eb03c5cee3900c6eea651e168cfa1dc30cdee46e3fc1f254d57"
ctx.prec = 384


def rational(x):
    a = Fraction(str(x))
    return fmpq(a.numerator, a.denominator)


def load():
    raw = INPUT.read_bytes()
    assert sha256(raw).hexdigest() == HASH
    lines = re.sub(r"%[^\n]*", "", raw.decode())

    def matrix(key):
        body = re.search(r"\bmpc\." + key + r"\s*=\s*\[(.*?)\]", lines, re.S)[1]
        return [
            [rational(s) for s in row.split()] for row in body.split(";") if row.strip()
        ]

    buses, gens, lineset, cost = [
        matrix(k) for k in ("bus", "gen", "branch", "gencost")
    ]
    base = rational(re.search(r"mpc.baseMVA\s*=\s*([^;]+)", lines)[1].strip())
    assert (
        len(buses) == 24
        and len(gens) == len(cost) == 33
        and len(lineset) == 38
        and base == 100
    )
    assert len(set(b[0] for b in buses)) == len(buses)
    assert all(b[11] >= b[12] > 0 for b in buses)
    assert all(g[7] == 1 and g[8] >= g[9] and g[3] >= g[4] for g in gens)
    ids = {int(b[0]): i for i, b in enumerate(buses)}
    Y = acb_mat(len(buses), len(buses))
    for i, b in enumerate(buses):
        Y[i, i] = acb(arb(b[4] / base), arb(b[5] / base))
    edges = []
    for ln in lineset:
        i, j = ids[int(ln[0])], ids[int(ln[1])]
        tap = ln[8] or fmpq(1)
        assert ln[9] == 0 and tap > 0 and ln[10] == 1 and ln[5] > 0
        assert -90 < ln[11] <= ln[12] < 90
        y = 1 / acb(arb(ln[2]), arb(ln[3]))
        c = acb(0, arb(ln[4] / 2))
        # I_from = (y/tap)*(V_from/tap - V_to) + (j b/2)*V_from/tap².
        # I_to = y*(V_to - V_from/tap) + (j b/2)*V_to.
        ff, ft, tt = (y + c) / tap**2, -y / tap, y + c
        edges.append((i, j, ff, ft, tt, ln[5], ln[11], ln[12]))
        Y[i, i] += ff
        Y[i, j] += ft
        Y[j, i] += ft
        Y[j, j] += tt
    return base, buses, gens, cost, edges, Y, ids


def positive_pivot(B):
    piv = []
    for k in range(B.nrows()):
        v = B[k, k].real
        assert v > 0, ("nonpositive pivot", k, v)
        piv.append(float(v.lower()))
        for j in range(k + 1, B.nrows()):
            m = B[j, k].conjugate() / v
            for i in range(j, B.nrows()):
                B[i, j] -= B[i, k] * m
    return min(piv)


def lower(net, fit=None):
    base, buses, gens, cost, edges, Y, ids = net
    n = len(buses)
    raw = (HERE / "inputs/lower-dual.json").read_bytes()
    w = json.loads(raw)
    den = w["denominator"]
    scale = w["objective_scale"]
    assert isinstance(den, int) and den > 0 and isinstance(scale, int) and scale > 0
    q = lambda t: fmpq(t, den)
    lam = [acb(arb(q(p)), arb(q(v))) for p, v in w["balance"]]
    const = arb(0)
    K = acb_mat(n, n)

    def power(row, col, co, admittance):
        K[col, row] += (co * admittance).conjugate()

    for i, b in enumerate(buses):
        l, u = [q(r[i]) for r in w["voltage"]]
        assert l >= 0 and u >= 0
        const += (
            l * b[12] ** 2
            - u * b[11] ** 2
            - (lam[i].real * b[2] + lam[i].imag * b[3]) / base
        )
        K[i, i] += u - l
        for j in range(n):
            power(i, j, -lam[i], Y[i, j])
    for g, c in zip(gens, cost):
        assert c[0] == 2 and c[3] == 3 and c[4] >= 0
        p, qg = (q(z) / base for z in w["balance"][ids[int(g[0])]])
        a, t = c[4] / scale, c[5] / scale + p
        xs = [g[9], g[8]]
        if a and g[9] <= -t / (2 * a) <= g[8]:
            xs.append(-t / (2 * a))
        const += (
            min(a * x * x + t * x for x in xs)
            + min(qg * g[4], qg * g[3])
            + c[6] / scale
        )
    for k, (i, j, a, b, d, limit, minang, maxang) in enumerate(edges):
        for side, (u, v, h) in enumerate([(i, j, a), (j, i, d)]):
            p, r = w["thermal"][k][side]
            multiplier = acb(arb(q(p)), arb(q(r)))
            const -= abs(multiplier) * limit / base
            power(u, u, multiplier, h)
            power(u, v, multiplier, b)
        lm, hm = map(q, w["angle"][k])
        assert lm >= 0 and hm >= 0
        # Preserve the true trigonometric branch constraints in interval arithmetic.
        low = (arb(minang) * arb.pi() / 180).tan()
        high = (arb(maxang) * arb.pi() / 180).tan()
        K[j, i] += acb(lm * low - hm * high, lm - hm)
    live = {int(g[0]) for g in gens if any(g[j] != 0 for j in (3, 4, 8, 9))}
    fixed = [i for i, b in enumerate(buses) if int(b[0]) not in live]
    cuts = set()
    for key, val in w["current_secants"].items():
        i = int(key)
        assert i in fixed and val >= 0
        cuts.add(i)
        mu = q(val)
        b = buses[i]
        l = b[12] ** 2
        u = b[11] ** 2
        coeff = mu * (b[2] ** 2 + b[3] ** 2) / (base**2 * l * u)
        const -= coeff * (l + u)
        K[i, i] += coeff
        nz = [j for j in range(n) if Y[i, j] != 0]
        for j in nz:
            for k in nz:
                K[j, k] += mu * Y[i, j].conjugate() * Y[i, k]
    zero = [i for i in fixed if not (buses[i][2] or buses[i][3])]
    assert set(fixed) - set(zero) == cuts
    keep = [i for i in range(n) if i not in zero]
    assert len(keep) == 20
    block = lambda r, c: acb_mat([[Y[i, j] for j in c] for i in r])
    M = -block(zero, zero).solve(block(zero, keep))
    T = acb_mat(n, len(keep))
    for k, j in enumerate(keep):
        T[j, k] = 1
    for m, i in enumerate(zero):
        for k in range(len(keep)):
            T[i, k] = M[m, k]
    K = (K + K.conjugate().transpose()) / 2
    H = T.conjugate().transpose() * K * T
    # Instead of the supplied real Cholesky factor and Gershgorin perturbation,
    # use a complex Hermitian LDL decomposition with interval pivots.
    delta = q(w["psd_shift_numerator"])
    if fit is not None:
        fit(H, scale, const, buses, keep)
    B = acb_mat(H)
    for j in range(len(keep)):
        B[j, j] += delta
    pivot = positive_pivot(B)
    L = scale * (const - delta * sum(buses[i][11] ** 2 for i in keep))
    extra = None
    diagonal = HERE / "inputs/diagonal.json"
    if diagonal.is_file():
        d = [rational(t) for t in json.loads(diagonal.read_text())]
        assert len(d) == len(keep)
        B = H * arb(scale)
        for k, t in enumerate(d):
            B[k, k] -= t
        positive = positive_pivot(B)
        stronger = scale * const + sum(
            min(t * buses[i][12] ** 2, t * buses[i][11] ** 2) for t, i in zip(d, keep)
        )
        assert stronger > L
        extra = dict(
            lower_interval=str(stronger),
            minimum_LDL_pivot=positive,
            lower_floor_seven_places=int((stronger * 10**7).floor().unique_fmpz()),
        )
    floor = int((L * 10**7).floor().unique_fmpz())
    old = rational(
        json.loads((HERE / "inputs/claims.json").read_text())["engineering_lower"]
    )
    assert arb(old) <= L, (
        "independent alternative bound must dominate the claimed endpoint",
        L,
        old,
    )
    return dict(
        diagonal=extra,
        exact_lower_claim=str(old),
        independent_lower_floor_seven_places=floor,
        independent_lower_interval=str(L),
        min_LDL_pivot_lower=pivot,
        eliminated=[int(buses[i][0]) for i in zero],
        fixed_PQ=[int(buses[i][0]) for i in sorted(cuts)],
        weighted_secant_count=sum(z > 0 for z in w["current_secants"].values()),
        aggregate_shift=str(delta),
        certificate_sha256=sha256(raw).hexdigest(),
    )


def upper(net, perturb=None, redispatch=False):
    base, buses, gens, cost, edges, Y, ids = net
    n = len(buses)
    fn = HERE / "inputs/upper-center.json"
    txt = json.loads(fn.read_text())
    c = [rational(v) for v in txt["c"].split()]
    r = rational(txt["r"])
    gmap = [[j for j, g in enumerate(gens) if ids[int(g[0])] == i] for i in range(n)]
    equations = []
    for i, js in enumerate(gmap):
        for tag, lo, hi in [("p", 9, 8), ("q", 4, 3)]:
            if all(gens[j][lo] == gens[j][hi] for j in js):
                equations.append(
                    (i, tag, sum((gens[j][lo] for j in js), fmpq(0)) / base)
                )
    unknowns = [
        ("x", k - 1) if k <= n else ("y", k - n) for k in map(int, txt["s"].split())
    ]
    m = len(equations)
    assert m == len(unknowns) == len(set(unknowns)) == 27
    assert all(
        (tag == "x" and 0 <= i < n) or (tag == "y" and 1 <= i < n)
        for tag, i in unknowns
    )
    if perturb:
        i, dv = perturb
        assert ("x", i) not in unknowns
        c[1 + i] += dv

    def vac(extra):
        v = [acb(arb(c[1 + i]), arb(c[n + i]) if i else 0) for i in range(n)]
        for tag, i in unknowns:
            v[i] += acb(extra) if tag == "x" else acb(0, extra)
        return acb_mat([[z] for z in v])

    def jac(V):
        cur = Y * V
        J = arb_mat(len(unknowns), len(unknowns))
        for eq, (i, kind, _) in enumerate(equations):
            for col, (tag, k) in enumerate(unknowns):
                a = cur[i, 0].conjugate() if i == k else acb(0)
                b = V[i, 0] * Y[i, k].conjugate()
                d = a + b if tag == "x" else acb(0, 1) * (a - b)
                J[eq, col] = d.real if kind == "p" else d.imag
        return J

    def mismatch(V0):
        cur = Y * V0
        F = arb_mat(m, 1)
        for j, (i, kind, target) in enumerate(equations):
            value = V0[i, 0] * cur[i, 0].conjugate() + acb(
                arb(buses[i][2] / base), arb(buses[i][3] / base)
            )
            F[j, 0] = (value.real if kind == "p" else value.imag) - target
        return F

    if perturb:
        # Floating-point updates merely choose a candidate center. Its exact
        # decimal values are re-tested with an interval fixed-point proof below.
        for _ in range(2):
            V0 = vac(arb(0))
            step = jac(V0).solve(mismatch(V0))
            for j, (tag, i) in enumerate(unknowns):
                c[1 + i if tag == "x" else n + i] -= rational(float(step[j, 0]))
    V0 = vac(arb(0))
    box = vac(arb(0, r))
    F = mismatch(V0)
    C = jac(V0).inv()
    eye = arb_mat(m, m)
    for i in range(m):
        eye[i, i] = 1
    residual = C * F
    gap = eye - C * jac(box)
    contraction = max(sum(abs(gap[i, j]) for j in range(m)) for i in range(m))
    move = max(abs(residual[i, 0]) for i in range(m))
    assert move + r * contraction < r and contraction < 1, (r, move, contraction)
    # Bound the root distance to the supplied center using the contraction factor.
    local_radius = ((move / (1 - contraction)) * rational("1.001")).upper()
    box = vac(arb(0, local_radius))
    cur = Y * box
    objective = arb(0)
    max_secant_slack = 0.0
    min_secant_slack = float("inf")
    min_voltage_slack = float("inf")
    min_generator_slack = float("inf")
    min_thermal_slack = float("inf")
    min_angle_slack = float("inf")
    cp = iter(c[2 * n :])
    pg = [next(cp) * base if g[8] != g[9] else g[9] for g in gens]
    assert next(cp, None) is None
    for i, b in enumerate(buses):
        vm = abs(box[i, 0])
        vv = vm**2
        assert vm >= b[12] and vm <= b[11], ("voltage", i, vm)
        min_voltage_slack = min(
            min_voltage_slack, float((vm - b[12]).lower()), float((b[11] - vm).lower())
        )
        inj = box[i, 0] * cur[i, 0].conjugate() * base + acb(arb(b[2]), arb(b[3]))
        if gmap[i]:
            js = gmap[i]
            reactive_lo = sum(gens[j][4] for j in js)
            reactive_hi = sum(gens[j][3] for j in js)
            if reactive_hi != reactive_lo:
                assert reactive_lo <= inj.imag <= reactive_hi, ("aggregate Q", i, inj)
                min_generator_slack = min(
                    min_generator_slack,
                    float((inj.imag - reactive_lo).lower()),
                    float((reactive_hi - inj.imag).lower()),
                )
            # Fix all but one active output to a value chosen from the rational center.
            # The last output balances the physical residual at the true voltage.
            flex = [j for j in js if gens[j][8] > gens[j][9]]
            take = (
                max(flex, key=lambda j: min(pg[j] - gens[j][9], gens[j][8] - pg[j]))
                if flex
                else None
            )
            if redispatch:
                # Pairwise economic dispatch preserves the exact sum of the rational centers.
                # A small margin at the balancing unit accommodates the proved voltage interval.
                for _ in range(50):
                    gain = fmpq(0)
                    best = None
                    for j in flex:
                        lo = gens[j][9] + (fmpq(1, 10**7) if j == take else 0)
                        for k in flex:
                            if k == j:
                                continue
                            hi = gens[k][8] - (fmpq(1, 10**7) if k == take else 0)
                            headroom = min(pg[j] - lo, hi - pg[k])
                            margin = (2 * cost[j][4] * pg[j] + cost[j][5]) - (
                                2 * cost[k][4] * pg[k] + cost[k][5]
                            )
                            curvature = cost[j][4] + cost[k][4]
                            if margin <= 0 or headroom <= 0:
                                continue
                            amount = (
                                min(headroom, margin / (2 * curvature))
                                if curvature
                                else headroom
                            )
                            saved = amount * (margin - curvature * amount)
                            if saved > gain:
                                gain = saved
                                best = j, k, amount
                    if gain < fmpq(1, 10**11):
                        break
                    j, k, amount = best
                    pg[j] -= amount
                    pg[k] += amount
            for j in js:
                g, cc = gens[j], cost[j]
                p = (
                    inj.real - sum(pg[k] for k in js if k != take)
                    if j == take
                    else arb(pg[j])
                )
                if j == take:
                    assert g[9] <= p <= g[8], ("active dispatch", i, j, p)
                else:
                    assert g[9] <= pg[j] <= g[8]

                if g[8] > g[9]:
                    min_generator_slack = min(
                        min_generator_slack,
                        float((p - g[9]).lower()),
                        float((g[8] - p).lower()),
                    )
                objective += cc[4] * p**2 + cc[5] * p + cc[6]
        elif b[2] or b[3]:
            l, u = b[12] ** 2, b[11] ** 2
            slack = (b[2] ** 2 + b[3] ** 2) * (l + u - vv) / (base**2 * l * u) - abs(
                cur[i, 0]
            ) ** 2
            assert slack > 0, ("secant contradiction at feasible witness", i, slack)
            max_secant_slack = max(max_secant_slack, float(slack.upper()))
            min_secant_slack = min(min_secant_slack, float(slack.lower()))
    theta = [
        (box[i, 0].imag / box[i, 0].real).atan() * 180 / arb.pi() for i in range(n)
    ]
    assert all(box[i, 0].real > 0 for i in range(n))
    for i, j, ff, ft, tt, limit, lo, hi in edges:
        ang = theta[i] - theta[j]
        assert ang >= lo and ang <= hi, ("physical phase", i, j, ang)
        min_angle_slack = min(
            min_angle_slack, float((ang - lo).lower()), float((hi - ang).lower())
        )
        for u, v, a in [(i, j, ff), (j, i, tt)]:
            s = box[u, 0] * (a * box[u, 0] + ft * box[v, 0]).conjugate() * base
            assert abs(s) <= limit, ("thermal", u, v, s)
            min_thermal_slack = min(min_thermal_slack, float((limit - abs(s)).lower()))
    published_upper = rational(
        json.loads((HERE / "inputs/claims.json").read_text())["external_upper"]
    )
    assert perturb or objective < published_upper, (
        "upper check",
        objective,
        published_upper,
    )
    return dict(
        feasible_box_extract_sha256=sha256(fn.read_bytes()).hexdigest(),
        objective_interval=str(objective),
        upper_ceiling_six_places=int((objective.upper() * 10**6).ceil().unique_fmpz()),
        contraction_upper=float(contraction.upper()),
        center_move_pu_upper=float(move.upper()),
        radius_pu=str(r),
        localized_radius_pu_upper=float(local_radius.upper()),
        minimum_voltage_slack_pu=min_voltage_slack,
        minimum_generator_slack=min_generator_slack,
        minimum_branch_slack_MVA=min_thermal_slack,
        minimum_angle_slack_degrees=min_angle_slack,
        secant_slack_pu2=[min_secant_slack, max_secant_slack],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--report",
        type=Path,
        help="Optional JSON destination for detailed verification output.",
    )
    args = parser.parse_args()
    model = load()
    lo = lower(model)
    hi = upper(model)
    optimized = upper(model, redispatch=True)
    low = lo["diagonal"]["lower_floor_seven_places"]
    up = optimized["upper_ceiling_six_places"]
    assert low >= 1612160039323 and up <= 161222913064
    assert fmpq(161215) < fmpq(low, 10**7) <= fmpq(up, 10**6) < fmpq(161225)

    samples = []
    for bus, sign in [(1, -1), (2, 1), (7, -1), (13, 1), (16, -1), (22, 1)]:
        result = upper(model, (bus - 1, fmpq(sign, 10**9)))
        samples.append(
            dict(
                bus=bus,
                real_voltage_change=str(fmpq(sign, 10**9)),
                objective_interval=result["objective_interval"],
                secant_slack=result["secant_slack_pu2"],
                contraction_upper=result["contraction_upper"],
            )
        )
    out = dict(
        model_sha256=HASH,
        precision_bits=ctx.prec,
        lower=lo,
        upper=hi,
        fixed_voltage_economic_dispatch=optimized,
        samples=samples,
    )
    if args.report:
        args.report.write_text(json.dumps(out, indent=2) + "\n")
    print(
        f"Verified minimum generation cost: [{low / 10**7:.7f}, {up / 10**6:.6f}] USD/h"
    )
    print("Nearest ten dollars per hour: 161220")
    print(f"Confirmed {len(samples)} additional feasible-voltage perturbations.")
