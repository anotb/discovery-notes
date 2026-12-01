"""Open a boundary slot by sliding its neighboring turbines, then move one in from another zone."""

import argparse
import json
import time
from optimize import ANGLES, ROSE, ROOT, WS, POLYS, checks, polish, score
from numba import njit, prange
import numpy as np
from shapely.geometry import Point
from scipy.spatial.distance import pdist


def inside(x):
    return np.array([np.argmin([p.distance(Point(t)) for p in POLYS]) for t in x])


def slots(x, reg):
    """Generate feasible insertions. Along a boundary a new turbine may push a chain left and right."""
    out = []
    for o, p in enumerate(POLYS):
        ids = np.flatnonzero(reg == o)
        line = p.exterior
        leng = line.length
        bp = np.array([line.project(Point(y)) for y in x[ids]])
        near = np.array([line.distance(Point(y)) for y in x[ids]]) < 100
        edgeids = ids[near]
        boundary = bp[near]
        for s in np.arange(0, leng, 120.0):
            delta = (boundary - s + leng / 2) % leng - leng / 2
            trial = x.copy()
            shifted = []
            for sign in [-1, 1]:
                mark = 0.0
                for k in np.flatnonzero(sign * delta > 0)[
                    np.argsort(abs(delta[sign * delta > 0]))
                ]:
                    target = max(abs(delta[k]), mark + 410.0)
                    if abs(target - delta[k] * sign) < 0.001:
                        break
                    xy = line.interpolate((s + target * sign) % leng)
                    # Tiny inward normal displacement, retaining boundary membership under roundoff.
                    xy = p.buffer(-0.2).exterior.interpolate(
                        p.buffer(-0.2).exterior.project(xy)
                    )
                    trial[edgeids[k]] = xy.coords[0]
                    shifted.append(int(edgeids[k]))
                    mark = target
            xy = line.interpolate(s)
            xy = p.buffer(-0.2).exterior.interpolate(
                p.buffer(-0.2).exterior.project(xy)
            )
            trial = np.concatenate([trial, [xy.coords[0]]])
            if pdist(trial).min() >= 396.001:
                out.append((o, trial, shifted))
        ar, br, cr, dr = p.bounds
        for a in np.arange(ar + 200, cr, 275):
            for b in np.arange(br + 200, dr, 275):
                xy = [a, b]
                if (
                    p.covers(Point(xy))
                    and np.min(np.linalg.norm(x - xy, axis=1)) >= 396.001
                ):
                    out.append((o, np.concatenate([x, [xy]]), []))
    return out


@njit(cache=True, parallel=True)
def simple(x, theta, rose, ws, k_wake=0.0324555):
    loss = np.zeros((len(theta), len(x)))
    energy = np.zeros(len(theta))
    for t in prange(len(theta)):
        c = np.cos(theta[t])
        s = np.sin(theta[t])
        for i in range(len(x)):
            z = 0.0
            for j in range(len(x)):
                a = x[i, 0] - x[j, 0]
                b = x[i, 1] - x[j, 1]
                u = c * a + s * b
                if u > 0:
                    v = -s * a + c * b
                    sig = k_wake * u + 198 / np.sqrt(8)
                    deficit = 1 - np.sqrt(1 - (8.0 / 9.0) / (8 * sig * sig / (198**2)))
                    z += deficit**2 * np.exp(-((v / sig) ** 2))
            damp = 1 - np.sqrt(z)
            for k, w in enumerate(ws):
                eff = damp * w
                if 4 <= eff < 11:
                    energy[t] += 87.6 * rose[t, k] * ((eff - 4) / 7) ** 3
                elif 11 <= eff < 25:
                    energy[t] += 87.6 * rose[t, k]
    return np.sum(energy)


def coarse(x):
    # The 120-direction screen selects candidates; all finalists use all 360 directions and all 20 speeds.
    return simple(x, ANGLES[1::3], ROSE.reshape(120, 3, 20).sum(1), WS)


def main():
    tic = time.monotonic()
    cli = argparse.ArgumentParser()
    cli.add_argument("--input", default="polish.json")
    cli.add_argument("--prefix", default="")
    args = cli.parse_args()
    prefix = args.prefix
    x = np.array(json.loads((ROOT / args.input).read_text()))
    regions = inside(x)
    source = []
    for k in range(5):
        ids = np.flatnonzero(regions == k)
        source.append(sorted(ids, key=lambda i: -coarse(np.delete(x, i, axis=0)))[:4])
    candidates = slots(x, regions)
    print(
        "legal incoming slots",
        len(candidates),
        "including strings",
        sum(bool(c[-1]) for c in candidates),
        flush=True,
    )
    # First rank added positions per recipient zone, then account for the donor and new wake interactions.
    pre = []
    for dst in range(5):
        fs = [row for row in candidates if row[0] == dst]
        ranked = sorted(fs, key=lambda row: -coarse(row[1]))
        pre.extend(ranked[:7])
        pre.extend([r for r in ranked if r[-1]][:3])
    unique = {}
    for dst, extra, string in pre:
        for src, ids in enumerate(source):
            if src == dst:
                continue
            for i in ids:
                key = (dst, src, tuple(extra[-1]), i)
                y = extra[:-1].copy()
                y[i] = extra[-1]
                unique[key] = (coarse(y), y, (dst, src, i, string))
    top = sorted(unique.values(), key=lambda r: -r[0])[:60]
    best = sorted(
        [(simple(y, ANGLES, ROSE, WS), y, info) for _, y, info in top],
        key=lambda r: -r[0],
    )
    trials = []
    seen = set()
    for e, y, info in best:
        group = (info[0], info[1], bool(info[-1]))
        if group in seen:
            continue
        seen.add(group)
        trials.append((e, y, info))
        if len(trials) >= 6:
            break
    info = [
        {
            "pre_gwh": float(e),
            "destination": int(row[0]),
            "source": int(row[1]),
            "turbine": int(row[2]),
            "pushed": row[3],
        }
        for e, y, row in trials
    ]
    print("top trial raw AEPs", info, flush=True)
    (ROOT / f"{prefix}relocate_trials.json").write_text(json.dumps(info, indent=2))
    for j, (e, y, style) in enumerate(trials):
        (ROOT / f"{prefix}region-{j}-start.json").write_text(json.dumps(y.tolist()))
        yp, opt = polish(y, maxiter=160, range_m=350)
        res = score(yp)[0]
        (ROOT / f"{prefix}region-{j}.json").write_text(json.dumps(yp.tolist()))
        info[j].update(final_gwh=res, checks=checks(yp))
        (ROOT / f"{prefix}relocate_trials.json").write_text(json.dumps(info, indent=2))
        print(j, e, res, checks(yp), "elapsed", time.monotonic() - tic, flush=True)


if __name__ == "__main__":
    main()
