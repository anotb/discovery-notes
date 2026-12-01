# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Verify cost-affine reactive-power restrictions and exhaustive lower-price covers."""

from itertools import product
import importlib.util, json, hashlib
from pathlib import Path
from flint import acb, acb_mat, arb, fmpq, ctx

HERE = Path(__file__).resolve().parent
helper = HERE.parents[1] / "independent/check.py"
spec = importlib.util.spec_from_file_location("interval_network", helper)
net = importlib.util.module_from_spec(spec)
spec.loader.exec_module(net)
Q = net.exact
ctx.prec = 384


def lower_micro(x):
    return fmpq(int((x.lower() * 10**6).floor().unique_fmpz()), 10**6)


def compile_witness(label, model, joined=False):
    base, bus, gen, cost, edges, Y, ids = model
    n = len(bus)
    raw = (HERE.parent / "witnesses" / (label + ".json")).read_bytes()
    assert (
        hashlib.sha256(raw).hexdigest()
        == json.loads((HERE / "hashes.json").read_text())[label]
    )
    w = json.loads(raw)
    assert (
        not w.get("cross_cuts")
        and not w.get("rank_cuts")
        and w["denominator"] > 0
        and w["objective_scale"] > 0
    )
    d = w["denominator"]
    S = w["objective_scale"]
    q = lambda x: fmpq(x, d)
    lam = [tuple(map(q, r)) for r in w["balance"]]
    aux = w.get("obbt")
    if aux:
        goal, sign, cap, m = aux
        assert goal in (8, 69, 113) and sign in (-1, 1) and m >= 0
        weight = q(m)
        unit = base
    else:
        goal = 0
        sign = 0
        cap = 0
        weight = fmpq(1)
        unit = S
    C = arb(-weight * cap / S)
    H = acb_mat(n, n)
    by_bus = {ids[int(g[0])]: k for k, g in enumerate(gen)}
    assert len(by_bus) == len(gen)
    vbound = [(b[12] ** 2, b[11] ** 2) for b in bus]

    def add_current(values, mu):
        for j, y in values:
            for k, z in values:
                H[j, k] += mu * y.conjugate() * z

    def nodal(i, mu):
        add_current([(j, Y[i, j]) for j in range(n) if Y[i, j] != 0], mu)

    for i, b in enumerate(bus):
        p, r = lam[i]
        l, h = [q(a[i]) for a in w["voltage"]]
        assert l >= 0 and h >= 0
        lo, hi = vbound[i]
        C += l * lo - h * hi - (p * b[2] + r * b[3]) / base
        H[i, i] += h - l
        for j in range(n):
            H[j, i] -= (acb(arb(p), arb(r)) * Y[i, j]).conjugate()
    for i0, m in w["current_secants"].items():
        i = int(i0)
        mu = q(m)
        assert mu >= 0
        assert i not in by_bus or all(gen[by_bus[i]][k] == 0 for k in (3, 4, 8, 9))
        lo, hi = vbound[i]
        coef = mu * (bus[i][2] ** 2 + bus[i][3] ** 2) / (base**2 * lo * hi)
        H[i, i] += coef
        C -= coef * (lo + hi)
        nodal(i, mu)
    slopes = [[] for b in bus]
    offsets = [[fmpq(0), fmpq(0)] for b in bus]
    for i, abc, m in w["variable_current"]:
        a, b, c = map(q, abc)
        mu = q(m)
        assert mu >= 0 and 0 <= i < n
        if not mu:
            continue
        nodal(i, mu)
        H[i, i] -= mu * c
        if not joined:
            C += mu * (a * bus[i][2] + b * bus[i][3]) / base
            offsets[i][0] -= mu * a
            offsets[i][1] -= mu * b
        assert i in by_bus
        slopes[i].append((a, b, c, mu))
    for e, (i, j, ff, ft, tt, limit, low, high) in enumerate(edges):
        for side, (u, v, h) in enumerate([(i, j, ff), (j, i, tt)]):
            co = acb(*[arb(q(i)) for i in w["thermal"][e][side]])
            C -= abs(co) * limit / base
            H[u, u] += (co * h).conjugate()
            H[v, u] += (co * ft).conjugate()
            mu = q(w["line_current"][side][e])
            assert mu >= 0
            vl, vu = vbound[u]
            coef = mu * (limit / base) ** 2 / (vl * vu)
            C -= coef * (vl + vu)
            H[u, u] += coef
            add_current([(u, h), (v, ft)], mu)
        l, h = map(q, w["angle"][e])
        assert l >= 0 and h >= 0
        H[j, i] += acb(
            l * (arb(low) * arb.pi() / 180).tan()
            - h * (arb(high) * arb.pi() / 180).tan(),
            arb(l - h),
        )
    zero = [
        i
        for i, b in enumerate(bus)
        if b[2] == b[3] == 0
        and (i not in by_bus or all(gen[by_bus[i]][k] == 0 for k in (3, 4, 8, 9)))
    ]
    keep = [i for i in range(n) if i not in zero]
    assert len(keep) == 108
    sub = lambda a, b: acb_mat([[Y[i, j] for j in b] for i in a])
    A = -sub(zero, zero).solve(sub(zero, keep))
    T = acb_mat(n, len(keep))
    for j, i in enumerate(keep):
        T[i, j] = 1
    for z, i in enumerate(zero):
        for j in range(len(keep)):
            T[i, j] = A[z, j]
    star = lambda a: a.conjugate().transpose()
    matrix = star(T) * ((H + star(H)) / 2) * T
    rho = -q(w["psd_shift_numerator"])
    assert rho <= 0
    for j in range(len(keep)):
        matrix[j, j] -= rho
    pivot = net.positive_pivot(matrix)
    C += rho * sum(vbound[i][1] for i in keep)
    funcs = {}
    for i, k in by_bus.items():
        g = gen[k]
        cc = cost[k]
        lq = (lam[i][1] + offsets[i][1] + (sign if int(g[0]) == goal else 0)) / base
        lp = (lam[i][0] + offsets[i][0]) / base
        a, b = weight * cc[4] / S, weight * cc[5] / S + lp
        test = [g[8], g[9]]
        if a and g[9] <= -b / (2 * a) <= g[8]:
            test.append(-b / (2 * a))
        if not joined:
            C += min(a * x**2 + b * x for x in test) + weight * cc[6] / S
        pbox = [(g[j] - bus[i][2]) / base for j in (9, 8)]
        vl, vu = vbound[i]
        # With P and w at their corners, the perspective extrema in Q occur at an endpoint.
        terms = [
            (
                mu,
                tuple(
                    (p * p / v - aa * p - cc * v, 1 / v, -bb)
                    for p, v in product(pbox, (vl, vu))
                ),
            )
            for aa, bb, cc, mu in slopes[i]
        ]

        def minbox(low, high, lq=lq, terms=terms, load=bus[i][3]):
            ql = (low - load) / base
            qh = (high - load) / base
            return min(lq * low, lq * high) - sum(
                mu
                * max(
                    c + beta * r * r + gamma * r
                    for c, beta, gamma in ts
                    for r in (ql, qh)
                )
                for mu, ts in terms
            )

        if joined:
            # Use the exact current equality before taking the joint minimum
            # over the generator cost and all current constraints at the bus.
            # The adverse choice of each voltage endpoint only enters a lower
            # envelope. The resulting P/Q quadratics separate.
            choices = []
            pd, qd = bus[i][2:4]
            for pattern in product((vl, vu), repeat=len(slopes[i])):
                t = sum(
                    (
                        mu / (u * base**2)
                        for (_, _, c, mu), u in zip(slopes[i], pattern)
                    ),
                    fmpq(0),
                )
                add = sum(
                    (mu * c * u for (_, _, c, mu), u in zip(slopes[i], pattern)),
                    fmpq(0),
                )
                ap = a - t
                bp = b + 2 * t * pd
                active = [g[8], g[9]]
                if ap > 0 and g[9] <= -bp / (2 * ap) <= g[8]:
                    active.append(-bp / (2 * ap))
                fixed = (
                    min(ap * x**2 + bp * x for x in active)
                    + weight * cc[6] / S
                    + add
                    - t * (pd**2 + qd**2)
                )
                choices.append((fixed, -t, lq + 2 * t * qd))

            def minbox(low, high, choices=choices):
                return min(
                    fixed + min(a * low**2 + b * low, a * high**2 + b * high)
                    for fixed, a, b in choices
                )

        if int(g[0]) in (8, 69, 113):
            funcs[int(g[0])] = minbox
        else:
            C += minbox(g[4], g[3])
    origin = {int(g[0]): (g[4], g[3]) for g in gen if int(g[0]) in (8, 69, 113)}

    def replay(box):
        assert set(box) == set(origin)
        assert all(
            origin[j][0] <= lo <= hi <= origin[j][1] for j, (lo, hi) in box.items()
        )
        return lower_micro(unit * (C + sum(funcs[j](*box[j]) for j in box)))

    return dict(
        label=label,
        aux=aux,
        domain=w.get("domain", {}),
        origin=origin,
        check=replay,
        slope=base * weight / S if aux else 0,
        pivot=pivot,
    )


def run(joined=False):
    m = net.model()
    certified = {}
    for i, s in [(8, 1), (69, -1), (113, -1)]:
        w = compile_witness(f"Q{i}-{s}", m, joined)
        assert not w["domain"] and tuple(w["aux"][:3]) == (i, s, 249616)
        certified[i] = (s, w["check"](w["origin"]), w["slope"])
    orig = w["origin"]
    assert orig == {8: (-300, 300), 69: (-300, 300), 113: (-168, 200)}, orig
    split = {8: 12, 69: -125}
    leaf = {}
    baseline = []
    for a, b in product((0, 1), repeat=2):
        domain = {
            8: ((-284, 12), (12, 300))[a],
            69: ((-300, -125), (-125, 138))[b],
            113: (-168, 162),
        }
        w = compile_witness(f"region{a}{b}", m, joined)
        assert not w["aux"] and w["domain"] == {
            str(j): list(v) for j, v in domain.items()
        }
        leaf[a, b] = w["check"]
        baseline.append(leaf[a, b](domain))
    cap = 249616
    endpoint = {j: s * z for j, (s, z, k) in certified.items()}
    assert endpoint[8] >= -284 and endpoint[69] <= 138 and endpoint[113] <= 162
    assert min(baseline) >= Q("246556.932727")

    def evaluate(T):
        global_box = orig.copy()
        for j, (sign, B, slope) in certified.items():
            z = sign * (B + slope * (cap - T))
            lo, hi = global_box[j]
            global_box[j] = (max(lo, z), hi) if sign > 0 else (lo, min(hi, z))
        if any(lo > hi for lo, hi in global_box.values()):
            return []
        out = []
        for a, b in product((0, 1), repeat=2):
            dom = global_box.copy()
            for j, bit in [(8, a), (69, b)]:
                lo, hi = dom[j]
                s = split[j]
                dom[j] = (max(lo, s), hi) if bit else (lo, min(s, hi))
            if all(lo <= hi for lo, hi in dom.values()):
                out.append(leaf[a, b](dom))
        return out

    refinement = 10**6
    low = int(min(baseline)) * refinement
    high = cap * refinement
    while low + 1 < high:
        mid = (low + high) // 2
        T = fmpq(mid, refinement)
        vals = evaluate(T)
        if not vals or min(vals) >= T:
            low = mid
        else:
            high = mid
    T = fmpq(low, refinement)
    values = evaluate(T)
    assert values and min(values) >= T
    assert cap > min(baseline) and cap > T
    out = dict(
        range_certificates={
            str(i): [int(s), str(b), str(k)] for i, (s, b, k) in certified.items()
        },
        original_regions=list(map(str, baseline)),
        baseline_lower=str(min(baseline)),
        strengthened_lower=str(T),
        strengthened_regions=list(map(str, values)),
    )
    print(json.dumps(out, indent=2), flush=True)
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    (HERE / "report.json").write_text(
        json.dumps({"facets": run(), "joint": run(True)}, indent=2) + "\n"
    )
