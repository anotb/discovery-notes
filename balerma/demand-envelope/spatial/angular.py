"""Enumerate the demand-weighted half-network load for every straight sweep direction."""

from fractions import Fraction
from math import atan2, gcd, lcm, pi
import json
import numpy as np
from replay import HERE, COLUMNS, inputs, simulate


def enumerate_loads(demand, coords):
    ids = sorted(k for k, v in demand.items() if v > 0)
    qscale = lcm(*(demand[k].denominator for k in ids))
    cscale = lcm(*(t.denominator for k in ids for t in coords[k]))
    q = np.array([int(demand[k] * qscale) for k in ids], dtype=np.int64)
    pos = [tuple(int(t * cscale) for t in coords[k]) for k in ids]
    xy = np.array(pos, dtype=np.int64)
    rays = set()
    for i, (x, y) in enumerate(pos):
        for u, v in pos[:i]:
            a, b = y - v, u - x
            g = gcd(a, b)
            assert g > 0
            a //= g
            b //= g
            rays.add((a, b))
            rays.add((-a, -b))

    def angle(r):
        return atan2(r[1], r[0]) % (2 * pi)

    rays = sorted(rays, key=angle)
    vectors = []
    angles = []
    for r, t in zip(rays, rays[1:] + rays[:1]):
        # Positive oriented area certifies the ordering and puts r+t strictly inside this arc.
        assert r[0] * t[1] > r[1] * t[0]
        vectors.extend([r, (r[0] + t[0], r[1] + t[1])])
        angles.extend([0.0, (angle(t) - angle(r)) % (2 * pi)])
    assert abs(sum(angles) - 2 * pi) < 1e-9
    assert (
        max(abs(x) for r in vectors for x in r)
        * max(abs(x) for r in pos for x in r)
        * 2
        < 2**62
    )
    lookup = {}
    loads = {}
    records = []
    for start in range(0, len(vectors), 512):
        vec = np.array(vectors[start : start + 512], dtype=np.int64)
        order = np.argsort(vec @ xy.T, axis=1, kind="stable")
        sorted_q = 2 * q[order]
        take = np.clip(q.sum() - np.cumsum(sorted_q, axis=1) + sorted_q, 0, sorted_q)
        out = np.zeros_like(take)
        np.put_along_axis(out, order, take, axis=1)
        assert np.all(out.sum(axis=1) == q.sum()) and out.max() < 2**31
        for offset, row in enumerate(out):
            key = row.astype("<i4").tobytes()
            if key not in lookup:
                name = str(len(lookup))
                lookup[key] = name
                loads[name] = {
                    k: Fraction(int(u), 4 * qscale) for k, u in zip(ids, row) if u
                }
            records.append(lookup[key])
    return loads, records, angles, len(rays)


if __name__ == "__main__":
    demand, coords, model = inputs()
    loads, series, angles, nr = enumerate_loads(demand, coords)
    print(nr, "critical rays,", len(loads), "unique load profiles", flush=True)
    results = simulate(loads, model, demand)
    old, new = (results[k] for k in COLUMNS)
    summary = {
        "tie_rays": nr,
        "open_arcs": nr,
        "unique_profiles": len(loads),
        "cases": {},
    }
    for name, source in zip(COLUMNS, (old, new)):
        v = [s["physical_short_lps"] for s in source.values()]
        summary["cases"][name] = [min(v), max(v)]
    diff = {
        k: old[k]["physical_short_lps"] - new[k]["physical_short_lps"] for k in loads
    }
    for tolerance in (0.0, 0.1):
        wins = sum(a for a, s in zip(angles, series) if diff[s] > tolerance) * 180 / pi
        losses = (
            sum(a for a, s in zip(angles, series) if diff[s] < -tolerance) * 180 / pi
        )
        summary[f"angle_degrees_at_tol_{tolerance}"] = {
            "growth_design_wins": wins,
            "resilience_design_wins": losses,
        }
    summary["paired_gain_range_lps"] = [min(diff.values()), max(diff.values())]
    summary["maximum_node_model_error_lps"] = max(
        s["formula_max_error_lps"] for g in results.values() for s in g.values()
    )
    print(json.dumps(summary, indent=2))
    (HERE / "angular-summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (HERE / "angular-results.json").write_text(
        json.dumps(results, separators=(",", ":")) + "\n"
    )
