"""Verify the sparse probability edits and tight TV bounds using only NumPy."""
import argparse
import json
from pathlib import Path
import numpy as np

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--bins", type=Path, default=here/"case4-bins.npz")
parser.add_argument("--results", type=Path, default=here/"results.json")
args = parser.parse_args()
data = np.load(args.bins)
report = json.loads(args.results.read_text())
weights = data["original_joint_weights"]
joint = weights/weights.sum()
marginal = joint.sum(axis=1)
conditional = joint/marginal[:,None]
g = data["frozen_mw"] - data["debo_mw"]
d = (g*conditional).sum(axis=1)

assert abs(8760*(weights*data["debo_mw"]).sum()-2913220.604170285)<1e-7
assert abs(8760*(weights*data["frozen_mw"]).sum()-2915071.673115305)<1e-7


def index(label, joint_model):
    direction = int(label["direction_deg"])
    if not joint_model:
        return direction
    match = np.flatnonzero(data["speeds"]==label["speed_m_s"])
    assert len(match)==1
    return direction*g.shape[1]+int(match[0])


def assert_distribution(values, gain, target_mwh):
    assert np.min(values)>=-1e-12 and abs(values.sum()-1)<1e-11
    assert abs(8760*np.sum(values*gain)-target_mwh)<1e-6


for tag,target in [("tie",0),("minus_one_mwh",-1)]:
    for model in ("direction_fixed_conditionals","joint"):
        is_joint = model == "joint"
        p = joint.ravel() if is_joint else marginal
        gain = g.ravel() if is_joint else d
        result = report[model][tag]
        q = p.copy()
        receiver = index(result["receiver"],is_joint)
        for donor in result["donors"]:
            i = index(donor["source"],is_joint)
            q[i] -= donor["mass"]
            q[receiver] += donor["mass"]
        assert_distribution(q,gain,target)
        tv = np.abs(q-p).sum()/2
        # Upper bound on possible score reduction at TV=t, valid for every q.
        eta = result["dual_slope_mw"]
        loss_bound = eta*tv + (p*np.maximum(gain-gain.min()-eta,0)).sum()
        assert abs((p-q)@gain-loss_bound)<1e-11
        assert max(abs(tv-result[k]) for k in ("tv","independent_lp_tv","dual_lower_bound_tv"))<1e-10
        # Bounded relative changes across many bins: a median-balanced witness.
        relative = report[model]["pointwise_reweighting"][tag]
        m = relative["median_gain_mw"]
        fraction = relative["smallest_max_fractional_bin_change"]
        delta = np.sign(m-gain)
        equal = gain==m
        delta[equal] = -(p[~equal] @ delta[~equal])/p[equal].sum()
        assert np.max(np.abs(delta)) <= 1+1e-10
        assert_distribution(p*(1+fraction*delta),gain,target)
        assert abs(8760*(((p*gain).sum()-fraction*(p*abs(gain-m)).sum()))-target)<1e-6

    # One-step witness moves each donor's original speed mixture to a neighbor.
    near = report["adjacent_preserve_speed"][tag]
    taken = np.zeros(360)
    q = joint.copy()
    for t in near["transfers"]:
        i,j = t["origin"],t["destination"]
        assert (i-j)%360 in (1,359)
        taken[i] += t["mass"]
        moved = t["mass"]*conditional[i]
        q[i] -= moved
        q[j] += moved
    assert np.all(taken<=marginal+1e-13)
    assert np.max(np.abs(q.sum(axis=0)-joint.sum(axis=0)))<1e-12
    assert abs(taken.sum()-near["lp_objective"])<1e-9
    assert_distribution(q,g,target)
    benefits=np.maximum(*[np.sum(conditional*(g-np.roll(g,shift,axis=0)),axis=1) for shift in (-1,1)])
    slope=near["dual_slope_mw"]
    lower=(marginal@d-target/8760 - marginal@np.maximum(benefits-slope,0))/slope
    assert slope>0 and abs(lower-taken.sum())<1e-9

    # Circle transport witness may move mass over multiple adjacent edges.
    w1 = report["circular_w1_fixed_conditionals"][tag]
    q = marginal.copy()
    for edge in w1["nonzero_edge_flows"]:
        i,j,mass=edge["from"],edge["to"],edge["mass"]
        assert (i-j)%360 in (1,359)
        q[i] -= mass
        q[j] += mass
    assert_distribution(q,d,target)
    cum = np.cumsum(marginal-q)
    assert abs(np.abs(cum-np.median(cum)).sum()-w1["earthmover_degrees"])<1e-9
    delta = np.abs(np.arange(360)[:,None]-np.arange(360)[None,:])
    beta = w1["dual_beta_degrees_per_mw"]
    lower = marginal @ np.min(np.minimum(delta,360-delta)+beta*d[None,:],axis=1)-beta*target/8760
    assert beta>=0 and abs(lower-w1["earthmover_degrees"])<1e-9
    print(f"{tag}: verified TV and relative-change certificates, neighboring moves and circular transport")
