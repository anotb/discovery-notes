"""Reanalyze the ordinary Fig. 5b/c device shots after the authors' ancilla selection."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


EDGES = sorted(
    [(10*x+2*y+5, 3*x+y, 3*(x+1)+y) for x in range(3) for y in range(3)]
    + [(10*x+2*y+1, 3*x+y, 3*x+y+1) for x in range(4) for y in range(2)]
)
LINK_IDS = [q for q, _, _ in EDGES]
ORIGINAL = [7, 13, 19, 23, 27]
STRAIGHT = [7, 17, 27]
SOURCE, TARGET = 1, 10  # Coord (0,1), (3,1); Zenodo physical vertex labels 2 and 32.


def graph_events():
    masks = np.arange(1 << len(EDGES), dtype=np.uint32)
    occupied = ((masks[:, None] >> np.arange(len(EDGES))) & 1).astype(bool)
    reached = np.zeros((12, len(masks)), dtype=bool)
    reached[SOURCE] = True
    for _ in range(11):  # Every reachable vertex has a simple path of at most eleven edges.
        for e, (_, u, v) in enumerate(EDGES):
            reached[u] |= occupied[:, e] & reached[v]
            reached[v] |= occupied[:, e] & reached[u]
    def all_occupied(route):
        return np.all(occupied[:, [LINK_IDS.index(q) for q in route]], axis=1)
    any_path = reached[TARGET]
    original, straight = all_occupied(ORIGINAL), all_occupied(STRAIGHT)
    assert np.all(any_path[original]) and np.all(any_path[straight])
    assert not any_path[0] and any_path[-1]
    for path in (ORIGINAL, STRAIGHT):
        mask = sum(1 << LINK_IDS.index(q) for q in path)
        assert any_path[mask] and all(not any_path[mask ^ (1 << LINK_IDS.index(q))] for q in path)
    return occupied, {"connected": any_path, "original": original, "straight": straight,
                      "connected_original_absent": any_path & ~original}


def product_distribution(p):
    mass = np.array([1.0])
    for weight in p:
        mass = np.concatenate(((1-weight)*mass, weight*mass))
    assert abs(mass.sum()-1) < 1e-12
    return mass


def analyze(hist, bits, events, sensitivities):
    n = int(hist.sum())
    weights = hist.astype(float)/n
    rates = weights @ bits
    product = product_distribution(rates)
    counts = {k:int(hist[mask].sum()) for k,mask in events.items()}
    probs = {k:float(product[mask].sum()) for k,mask in events.items()}
    q = counts["connected"]/n
    delta = q-probs["connected"]
    finding = {"shots":n, "count":counts, "marginal_by_link":rates.tolist(),
               "independent":probs, "excess_connected":delta}
    if sensitivities:
        # Joint shot-level uncertainty for the observed event AND its fitted product reference.
        # For link j the derivative is its pivotal probability under the other 16 marginals.
        deriv = []
        for j, p in enumerate(rates):
            low = rates.copy()
            low[j] = 0
            marginal_without = product_distribution(low)[~bits[:,j]]
            event_if_on = events["connected"][bits[:,j]]
            event_if_off = events["connected"][~bits[:,j]]
            assert np.all(~event_if_off | event_if_on)
            deriv.append(float(marginal_without[event_if_on & ~event_if_off].sum()))
        score = events["connected"].astype(float) - bits @ deriv
        score -= weights @ score
        finding["se_excess_if_independent_shots"] = float(np.sqrt(weights @ (score*score)/(n-1)))
    return finding


def score_file(meta_path, bits, events, sensitivities=True):
    metadata = json.loads(meta_path.read_text())
    assert metadata["link_ids"] == LINK_IDS
    path = meta_path.with_suffix(".npz")
    assert sha256(path.read_bytes()).hexdigest() == metadata["histogram_sha256"]
    records = []
    with np.load(path, allow_pickle=False) as bins:
        for row in metadata["conditions"]:
            i = row["row"]
            rec = {k:row[k] for k in ("row","Je","Jm","he","lambda","dt","initial_state","step")}
            for policy, key in [("unfiltered","shots_before"),("ancillas_zero","shots_after")]:
                assert bins[policy][i].sum() == row[key]
                rec[policy] = analyze(bins[policy][i], bits, events, sensitivities and policy=="ancillas_zero")
            records.append(rec)
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("metadata",type=Path,nargs="+")
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    bits, events = graph_events()
    records = []
    for p in args.metadata:
        records.extend(score_file(p,bits,events))
    args.output.write_text(json.dumps({"link_ids":LINK_IDS,"original":ORIGINAL,"straight":STRAIGHT,
                                       "rows":records}, indent=2)+"\n",encoding="utf-8")
    for r in records:
        if r["step"] in (0,9):
            a = r["ancillas_zero"]
            print(r["initial_state"],r["lambda"],r["step"],a["shots"],
                  *(round(a["count"][k]/a["shots"],5) for k in ("connected","original","straight")),
                  round(a["independent"]["connected"],5))
