"""Check spatial enumeration and replay pressure-dependent service in EPANET 2.0."""

import csv
from fractions import Fraction
import json
from math import gcd, lcm
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from wntr.epanet.toolkit import ENepanet
from replay import HERE, CERT, COLUMNS, inputs


def independent_profiles(demand, xy):
    ids = sorted(n for n in demand if demand[n])
    scale = lcm(*(v.denominator for n in ids for v in xy[n]))
    dscale = lcm(*(demand[n].denominator for n in ids))
    pos = np.array([[int(v * scale) for v in xy[n]] for n in ids], dtype=np.int64)
    d = np.array([int(demand[n] * dscale) for n in ids])
    rays = set()
    for i, coords in enumerate(pos):
        delta = pos[:i] - coords
        for dx, dy in delta.tolist():
            g = gcd(dx, dy)
            rays.update(((dy // g, -dx // g), (-dy // g, dx // g)))
    rays = list(rays)
    table = {}
    for lo in range(0, len(rays), 384):
        u = np.array(rays[lo : lo + 384])
        primary = u @ pos.T
        secondary = np.column_stack((-u[:, 1], u[:, 0])) @ pos.T
        for order in (
            np.argsort(primary, axis=1, kind="stable"),
            np.lexsort((secondary, primary), axis=1),
        ):
            weights = 2 * d[order]
            take = np.clip(d.sum() - weights.cumsum(axis=1) + weights, 0, weights)
            out = np.empty_like(take)
            np.put_along_axis(out, order, take, axis=1)
            for row in out:
                sig = row.astype("<i4").tobytes()
                if sig not in table:
                    table[sig] = {
                        n: Fraction(int(v), 4 * dscale) for n, v in zip(ids, row) if v
                    }
    return table


def check_fixedpoint(engine, idx, values):
    # Every DDA solve uses the current withdrawals. The independent outer iteration
    # equates them to the explicitly capped pressure/demand relation.
    requested = values * 0.45
    q = values.copy()
    for it in range(70):
        for j in np.flatnonzero(q != old) if it else range(len(q)):
            engine.ENsetnodevalue(idx[j], 1, float(q[j]))
        engine.ENinitH(0)
        engine.ENrunH()
        status = engine.errcode
        if status not in (0, 6):
            raise RuntimeError(
                f"DDA solve at iteration {it} returned EPANET warning {status}."
            )
        p = np.array([engine.ENgetnodevalue(k, 11) for k in idx])
        target = values * np.sqrt(np.clip(p / 20, 0, 1))
        if max(abs(target - q)) < 0.00002:
            assert status == 0 and p.min() > 0
            return float((requested - 0.45 * target).sum()), float(p.min()), it + 1
        old = q
        q = 0.5 * (q + target)
    raise RuntimeError("Water delivery did not converge")


def cross_check(selected, models, demand, model):
    with CERT.open() as f:
        pipes = list(csv.DictReader(f))
    pda = [
        " DEMAND MODEL PDA",
        " MINIMUM PRESSURE 0",
        " REQUIRED PRESSURE 20",
        " PRESSURE EXPONENT 0.5",
    ]
    for line in pda:
        model = model.replace(line + "\n", "")
    outputs = {}
    with TemporaryDirectory() as tmp:
        for name, column, override in models:
            fn = Path(tmp) / (name + ".inp")
            fn.write_bytes(model.encode("latin1"))
            eng = ENepanet(version=2.0)
            eng.ENopen(
                str(fn), str(fn.with_suffix(".rpt")), str(fn.with_suffix(".bin"))
            )
            try:
                nodes = list(demand)
                idx = [eng.ENgetnodeindex(n) for n in nodes]
                for row in pipes:
                    diam = override.get(row["pipe_id"], float(row[column]))
                    eng.ENsetlinkvalue(eng.ENgetlinkindex(row["pipe_id"]), 0, diam)
                eng.ENopenH()
                try:
                    outputs[name] = {
                        key: check_fixedpoint(
                            eng,
                            idx,
                            np.array([float(demand[n] + a.get(n, 0)) for n in nodes]),
                        )
                        for key, a in selected.items()
                    }
                finally:
                    eng.ENcloseH()
            finally:
                eng.ENclose()
    return outputs


if __name__ == "__main__":
    from angular import enumerate_loads

    d, xy, model = inputs()
    loads, _, _, _ = enumerate_loads(d, xy)
    other = independent_profiles(d, xy)
    canonical = lambda a: tuple(sorted(a.items()))
    assert {canonical(v) for v in loads.values()} == {
        canonical(v) for v in other.values()
    }
    direct = json.loads((HERE / "angular-results.json").read_bytes())
    rng = np.random.default_rng(20261201)
    keys = {str(k) for k in rng.choice(len(loads), 20, replace=False)}
    for result in direct.values():
        keys.update(
            [
                min(result, key=lambda k: result[k]["physical_short_lps"]),
                max(result, key=lambda k: result[k]["physical_short_lps"]),
            ]
        )
    selected = {k: loads[k] for k in sorted(keys, key=int)}
    models = [(col, col, {}) for col in COLUMNS]
    result = cross_check(selected, models, d, model)
    err = max(
        abs(row[0] - direct[n][k]["physical_short_lps"])
        for n, rows in result.items()
        for k, row in rows.items()
    )
    pressure_err = max(
        abs(row[1] - direct[n][k]["minimum_pressure_m"])
        for n, rows in result.items()
        for k, row in rows.items()
    )
    assert err < 0.04 and pressure_err < 0.02, (err, pressure_err)
    print(
        len(loads),
        "exact profiles by both geometric constructions;",
        len(selected),
        "paired cross-version checks. Maximum discrepancies",
        err,
        "L/s,",
        pressure_err,
        "m",
    )
    (HERE / "independent-results.json").write_text(
        json.dumps(
            dict(
                profiles=len(loads),
                checked_per_design=len(selected),
                maximum_discrepancy_lps=err,
                maximum_discrepancy_m=pressure_err,
                checks=result,
            ),
            indent=2,
        )
        + "\n"
    )
