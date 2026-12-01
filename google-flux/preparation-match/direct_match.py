"""Compare the two measured preparations with the same distribution of parity and edge count."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from score import EDGES, graph_events


def group_indices(bits, connected):
    parity = np.zeros(len(bits), dtype=np.uint16)
    for e, (_, u, v) in enumerate(EDGES):
        parity ^= bits[:, e].astype(np.uint16) * ((1 << u) | (1 << v))
    length = bits.sum(axis=1, dtype=np.int32)
    classes, group, size = np.unique(
        18 * parity.astype(np.int32) + length, return_inverse=True, return_counts=True
    )
    n_connected = np.bincount(group, weights=connected, minlength=len(classes))
    variable = (n_connected > 0) & (n_connected < size)
    assert len(classes) == 11134 and variable.sum() == 6000
    return group, variable


def by_class(weights, groups, connected):
    n = int(groups.max()) + 1
    return np.array([np.bincount(groups, weights=weights, minlength=n),
                     np.bincount(groups, weights=weights*connected, minlength=n)])


def read_arm(folder, name, groups, connected, coupling, step):
    stem = folder / ("fig5bc_raw_bitstrings_" + name)
    meta = json.loads(stem.with_suffix(".hist.json").read_text())
    row, = [c["row"] for c in meta["conditions"] if c["lambda"] == coupling and c["step"] == step]
    with np.load(stem.with_suffix(".hist.npz")) as source:
        raw = by_class(source["unfiltered"][row], groups, connected)
        selected = by_class(source["ancillas_zero"][row], groups, connected)
    blocks = []
    with np.load(stem.with_suffix(".batches.npz")) as source:
        ptr, ids, counts = (source[key] for key in ("indptr", "indices", "counts"))
        for j in range(30):
            lo, hi = ptr[30*row+j:30*row+j+2]
            block = np.zeros(len(groups))
            block[ids[lo:hi]] = counts[lo:hi]
            blocks.append(by_class(block, groups, connected))
    blocks = np.array(blocks)
    assert np.array_equal(blocks.sum(axis=0), selected)
    return raw, selected, (blocks / blocks[:,0,:].sum(axis=1)[:,None,None]).mean(axis=0)


def compare(left, right, counts_l, counts_r, variable, minimum=1):
    a, ay = left / left[0].sum()
    b, by = right / right[0].sum()
    keep = (counts_l[0] >= minimum) & (counts_r[0] >= minimum)
    a, b, ay, by = a[keep], b[keep], ay[keep], by[keep]
    overlap = a*b/(a+b)
    weights = overlap / overlap.sum()
    left_event = weights @ (ay/a)
    right_event = weights @ (by/b)
    return {"min_per_class":minimum, "classes":int(keep.sum()),
            "classes_with_variable_connectivity":int(variable[keep].sum()),
            "left_observed_support":float(a.sum()), "right_observed_support":float(b.sum()),
            "overlap_index":float(2*overlap.sum()), "variable_weight":float(weights @ variable[keep]),
            "left_connected":float(left_event), "right_connected":float(right_event),
            "difference":float(left_event-right_event)}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("data",type=Path)
    ap.add_argument("--output",type=Path,required=True)
    args = ap.parse_args()
    bits, events = graph_events()
    conn = events["connected"]
    groups, variable = group_indices(bits, conn)
    prepared, vacuum = [read_arm(args.data, name, groups, conn, 0.5, 9)
                        for name in ("initial_string", "no_initial_string")]
    result = {}
    for idx, name in enumerate(("raw_pooled", "selected_pooled", "selected_equal_compilation")):
        obs = min(idx,1)
        thresholds = (1,3,5,10,20)
        result[name] = [compare(prepared[idx],vacuum[idx],prepared[obs],vacuum[obs],variable,k)
                        for k in thresholds]
        for metrics in result[name]:
            print(name, metrics["min_per_class"], metrics["classes"],
                  *(f"{metrics[key]:.6f}" for key in ("left_connected","right_connected","difference",
                                                      "left_observed_support","right_observed_support",
                                                      "overlap_index","variable_weight")))
    args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
