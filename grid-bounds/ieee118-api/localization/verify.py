"""Replay the exact range and region certificates, including their coverage implications."""

import importlib.util
from fractions import Fraction
from pathlib import Path
from itertools import product
import json
import sys
from flint import fmpq as Q, fmpq_mat as Matrix

root = Path(__file__).resolve().parent
pkg = root.parent
spec = importlib.util.spec_from_file_location("main_check", pkg / "verify.py")
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)
from verify_lower import build_lagrangian, read_case, eliminate_zero_current, ensure
from flint import fmpq as Q

rec = json.loads((pkg / "endpoints.json").read_text())
claims = json.loads((root / "claims.json").read_bytes())


def verify(label, expected_domain, expected_objective):
    w = json.loads((root / "witnesses" / (label + ".json")).read_bytes())
    assert w.get("domain", {}) == expected_domain
    base, bb, gg, br, cost = read_case(pkg, rec)
    den = w["denominator"]
    scale = w["objective_scale"]
    for key, (lo, hi) in expected_domain.items():
        g = [g for g in gg if int(g[0]) == int(key)]
        assert len(g) == 1
        g[0][4] = max(Q(lo), g[0][4])
        g[0][3] = min(Q(hi), g[0][3])
        assert g[0][4] <= g[0][3]
    if expected_objective:
        bus, sign, cutoff, mu = w["obbt"]
        assert (bus, sign, cutoff) == expected_objective and mu >= 0
        for c in cost:
            for k in (4, 5, 6):
                c[k] *= Q(mu, den)
    else:
        assert not w.get("obbt")
    H, G, B, const = build_lagrangian(base, bb, gg, br, cost, w)
    const = v.add_generator_current_envelopes(H, G, B, const, base, bb, gg, cost, w)
    const = v.add_branch_current_envelopes(H, const, base, bb, br, w)
    assert not w.get("cross_cuts", []) and not w.get("rank_cuts", [])
    if expected_objective:
        i = next(i for i, b in enumerate(bb) if b[0] == bus)
        gen = [g for g in gg if g[0] == bus]
        assert len(gen) == 1
        g = gen[0]
        qcoeff = Q(w["balance"][i][1], den) - sum(
            Q(m, den) * Q(slopes[1], den)
            for j, slopes, m in w["variable_current"]
            if j == i
        )
        raw = min(qcoeff * g[4] / base, qcoeff * g[3] / base)
        adjust = min((qcoeff + sign) * g[4] / base, (qcoeff + sign) * g[3] / base)
        const += adjust - raw - Q(mu, den) * Q(cutoff, scale)
    matrix, Vmax2, z = eliminate_zero_current(H, G, B, bb, gg)
    n = matrix.nrows()
    F = Matrix(n, n)
    assert matrix == matrix.transpose()
    for i, row in enumerate(w["cholesky_lower"]):
        assert len(row) == i + 1
        for j, k in enumerate(row):
            F[i, j] = Q(k, den)
    shift = Q(w["psd_shift_numerator"], den)
    assert shift >= 0
    E = matrix - F * F.transpose()
    for i in range(n):
        E[i, i] += shift
    norm = max(sum(abs(E[i, j]) for j in range(n)) for i in range(n))
    lower = (const - (shift + norm) * Vmax2) * (base if expected_objective else scale)
    assert lower == Q(claims[label])
    return lower


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit(
            "Run with normal Python so the rational checks remain enabled."
        )
    assert Q(rec["upper_rational"]) < 249616
    _, _, generators, _, _ = read_case(pkg, rec)
    for bus, low, high in ((8, -300, 300), (69, -300, 300), (113, -168, 200)):
        at_bus = [gen for gen in generators if int(gen[0]) == bus]
        assert len(at_bus) == 1 and (at_bus[0][4], at_bus[0][3]) == (low, high)
    # Rational outward rounding ensures every optimal solution is in the new boxes.
    for bus, sign, bound in ((69, -1, -138), (8, 1, -284), (113, -1, -162)):
        value = verify(f"Q{bus}-{sign}", {}, (bus, sign, 249616))
        assert value >= bound
        print("range", bus, sign, float(Fraction(str(value))), flush=True)
    leaves = []
    for a, b in product((0, 1), repeat=2):
        region = {
            "8": [-284, 12] if not a else [12, 300],
            "69": [-300, -125] if not b else [-125, 138],
            "113": [-168, 162],
        }
        value = verify(f"region{a}{b}", region, None)
        leaves.append(value)
        print("region", a, b, float(Fraction(str(value))), flush=True)
    lower = Fraction(str(min(leaves)))
    assert lower >= Fraction("246556.932727727")
    print("All seven certificates accepted. Global cost >= 246556.932727727 USD/h.")
