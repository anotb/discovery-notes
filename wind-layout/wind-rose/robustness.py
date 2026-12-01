# /// script
# requires-python = ">=3.11, <3.15"
# dependencies = ["numpy==2.5.2", "scipy==1.18.1"]
# ///
"""Minimum TV and circular transport required to reverse the frozen layout comparison."""
import argparse
import json
import os
from pathlib import Path
import warnings
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[key]="1"
import numpy as np
from scipy.optimize import linprog, OptimizeWarning
from scipy.sparse import csr_matrix, eye, hstack

HERE=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--bins",type=Path,default=HERE/"case4-bins.npz")
parser.add_argument("--output-dir",type=Path,default=HERE/"replay")
args=parser.parse_args()
A=np.load(args.bins)
raw=A["original_joint_weights"]
P=raw/raw.sum()
PD=P.sum(axis=1)
C=P/PD[:,None]
G=A["frozen_mw"]-A["debo_mw"]
D=(C*G).sum(axis=1)
HOURS=8760.
gain_mw=float(np.sum(P*G))
OPTIONS={"threads":1,"primal_feasibility_tolerance":1e-10,"dual_feasibility_tolerance":1e-10}
warnings.filterwarnings("ignore",message="Unrecognized options detected",category=OptimizeWarning)
assert np.all(P>0) and np.isclose(gain_mw,PD@D)


def lc(c,**kwargs):
    return linprog(c,method="highs",options=OPTIONS,**kwargs)


def label(i,n):
    if n==360:return {"direction_deg":int(i)}
    d,s=np.unravel_index(i,G.shape)
    return {"direction_deg":int(d),"speed_m_s":float(A["speeds"][s])}


def greedy(p,g,target):
    # TV is total removed mass. For a fixed removed mass, place it in a
    # lowest-gain bin; remove from highest-gain bins first, respecting capacity.
    r=float(p@g)-target
    q=p.copy(); dest=int(np.argmin(g)); transfers=[]
    for i in np.argsort(-g,kind="stable"):
        if r<=2e-16: break
        benefit=float(g[i]-g[dest])
        if benefit<=0:break
        amount=min(float(p[i]), r/benefit)
        r-=amount*benefit
        q[i]-=amount; q[dest]+=amount
        transfers.append({"source":label(i,len(p)),"mass":amount})
    assert np.isclose(q.sum(),1,atol=2e-14) and q.min()>=-1e-15
    assert abs(q@g-target)*HOURS<1e-6
    tv=float(np.abs(q-p).sum()/2)
    # A certificate independent of the LP: for any TV budget b and slope eta,
    # obtainable loss <= eta*b + sum_i p_i max(g_i-min(g)-eta,0).
    eta=benefit
    bound=(p@g-target-np.sum(p*np.maximum(g-g[dest]-eta,0)))/eta
    assert abs(tv-bound)<1e-10
    return q,{"tv":tv,"dual_lower_bound_tv":float(bound),"dual_slope_mw":eta,"final_gain_mwh":float(q@g)*HOURS,
              "receiver":label(dest,len(p)), "receiver_gain_mw":float(g[dest]),
              "receiver_probability_before":float(p[dest]),"receiver_probability_after":float(q[dest]),
              "donors":transfers}


def tv_lp(p,g,target):
    n=len(p);ones=np.ones(n)
    # r<=p, a>=0, equal total removal/addition.
    sol=lc(np.r_[ones,np.zeros(n)],A_eq=[np.r_[ones,-ones]],b_eq=[0],
           A_ub=[np.r_[-g,g]],b_ub=[target-p@g],
           bounds=[(0,pi) for pi in p]+[(0,None)]*n)
    assert sol.success,sol.message
    q=p-sol.x[:n]+sol.x[n:]
    assert q.min()>-1e-9 and abs(q.sum()-1)<1e-9 and abs(q@g-target)*HOURS<1e-5
    return float(sol.fun)


def relative_change(p,g,target):
    # For |q_i/p_i - 1| <= e, the best possible score reduction is
    # e*E_p |g-median(g)| as long as e<=1. This uses equal mass in/out.
    order=np.argsort(g,kind="stable")
    median=float(g[order[np.searchsorted(np.cumsum(p[order]),.5)]])
    direction=np.sign(median-g)
    tie=(g==median)
    direction[tie]=-np.sum(p[~tie]*direction[~tie])/p[tie].sum()
    eps=float((p@g-target)/np.dot(p,np.abs(g-median)))
    assert 0 < eps < 1 and np.max(np.abs(direction))<=1+1e-10
    q=p*(1+eps*direction)
    assert abs(q.sum()-1)<2e-13 and abs(q@g-target)*HOURS<1e-5
    return {"smallest_max_fractional_bin_change":eps,"median_gain_mw":median,
            "tv":np.abs(q-p).sum()/2,"smallest_density_ratio":(q/p).min(),
            "largest_density_ratio":(q/p).max(),"final_gain_mwh":float(q@g)*HOURS},q


def neighbor_keep_speed(target):
    # Each origin direction can send a fraction of its samples +/-1 degree.
    # The same fraction moves for every speed at that origin: speed is carried
    # with its sample and the global speed marginal is unchanged.
    down=np.sum(C*(G-np.roll(G,1,axis=0)),axis=1)
    up=np.sum(C*(G-np.roll(G,-1,axis=0)),axis=1)
    benefit=np.maximum(down,up)
    r=gain_mw-target; kept=P.copy(); transfers=[]; movement=0.
    for i in np.argsort(-benefit,kind="stable"):
        if r<=2e-16 or benefit[i]<=0: break
        j=int((i+(-1 if down[i]>=up[i] else 1))%360)
        amount=min(float(PD[i]), r/benefit[i])
        r-=amount*benefit[i]
        kept[i]-=amount*C[i]; kept[j]+=amount*C[i];movement+=amount
        transfers.append(dict(origin=int(i),destination=j,mass=amount))
    cap=hstack([eye(360),eye(360)],format="csr")
    sol=lc(np.ones(720),A_ub=csr_matrix(np.vstack([cap.toarray(),-np.r_[down,up]])),
           b_ub=np.r_[PD,target-gain_mw],bounds=(0,None))
    floor_mwh=(gain_mw-sum(PD*np.maximum(benefit,0)))*HOURS
    if r>1e-9:
        assert sol.status==2
        return {"feasible":False,"minimum_possible_gain_mwh":floor_mwh}, None
    assert sol.success and abs(sol.fun-movement)<1e-9
    slope = benefit[transfers[-1]["origin"]]
    lower = (gain_mw-target - np.sum(PD*np.maximum(benefit-slope,0)))/slope
    assert abs(lower-movement)<1e-10
    assert np.min(kept)>-1e-15 and np.max(np.abs(kept.sum(axis=0)-P.sum(axis=0)))<1e-14
    assert abs((kept*G).sum()-target)*HOURS<1e-6
    return {"feasible":True,"minimum_mass_moved_one_degree":movement,"lp_objective":sol.fun,
            "dual_lower_bound_mass":lower, "dual_slope_mw":slope,
            "final_gain_mwh":float(np.sum(kept*G))*HOURS,"minimum_possible_gain_mwh":floor_mwh,
            "joint_tv":np.abs(kept-P).sum()/2,"transfers":transfers},kept


def circular_w1(target):
    # Directed edges of a 360-node circle. Movement cost is probability*degrees.
    n=360
    incidence=np.zeros((n,2*n))
    for i in range(n):
        incidence[i,i]=-1;incidence[(i+1)%n,i]=1
        incidence[i,n+i]=-1;incidence[(i-1)%n,n+i]=1
    sol=lc(np.ones(2*n),A_ub=csr_matrix(np.vstack([-incidence,D@incidence])),
           b_ub=np.r_[PD,target-gain_mw],bounds=(0,None))
    assert sol.success
    q=PD+incidence@sol.x
    assert q.min()>-1e-9 and abs(np.sum(q)-1)<1e-9 and abs(q@D-target)*HOURS<1e-6
    cumul=np.cumsum(PD-q)
    circular_cost=float(np.sum(np.abs(cumul-np.median(cumul))))
    assert abs(circular_cost-sol.fun)<1e-9
    # A lower bound for any transport coupling with row sums PD and q @ D <= target:
    # for beta>=0, sum_i PD_i min_j(distance_ij+beta*D_j) - beta*target.
    beta = -sol.ineqlin.marginals[-1]
    separation = np.abs(np.arange(n)[:,None]-np.arange(n)[None,:])
    costs = np.minimum(separation,n-separation)
    lower = PD @ np.min(costs+beta*D[None,:],axis=1) - beta*target
    assert beta>=0 and abs(lower-circular_cost)<1e-9
    return {"earthmover_degrees":circular_cost,"lp_objective":sol.fun,
            "dual_lower_bound_degrees":lower, "dual_beta_degrees_per_mw":beta,
            "direction_tv":np.abs(q-PD).sum()/2,"final_gain_mwh":float(q@D)*HOURS,
            "nonzero_edge_flows":[{"from":i%n,"to":(i%n+(1 if i<n else -1))%n,"mass":v}
                                  for i,v in enumerate(sol.x) if v>1e-12]},q


if __name__=="__main__":
    report={"nominal_gain_mwh":gain_mw*HOURS,"raw_joint_probability_sum":raw.sum(),
            "min_max_original_direction_marginal":[float(PD.min()),float(PD.max())],
            "direction_gain_mw_range":[float(D.min()),float(D.max())],
            "joint_gain_mw_range":[float(G.min()),float(G.max())]}
    witnesses={}
    for name,p,g in (("direction_fixed_conditionals",PD,D),("joint",P.ravel(),G.ravel())):
        report[name]={}
        for tag,target in (("tie",0.),("minus_one_mwh",-1/HOURS)):
            q,result=greedy(p,g,target)
            result["independent_lp_tv"]=tv_lp(p,g,target)
            assert abs(result["independent_lp_tv"]-result["tv"])<2e-9
            report[name][tag]=result
            witnesses[name+"_"+tag]=q[:,None]*C if len(p)==360 else q.reshape(G.shape)
            print(name,tag,result["tv"],"receiver",result["receiver"],"donors",len(result["donors"]),flush=True)
            relative,relative_q=relative_change(p,g,target)
            report[name].setdefault("pointwise_reweighting",{})[tag]=relative
            witnesses[name+"_relative_"+tag]=relative_q[:,None]*C if len(p)==360 else relative_q.reshape(G.shape)
    for name,fn in (("adjacent_preserve_speed",neighbor_keep_speed),("circular_w1_fixed_conditionals",circular_w1)):
        report[name]={}
        for tag,target in (("tie",0.),("minus_one_mwh",-1/HOURS)):
            value,q=fn(target);report[name][tag]=value
            if q is not None:
                witnesses[name+"_"+tag] = q if q.ndim==2 else q[:,None]*C
            print(name,tag,{k:v for k,v in value.items() if k not in ('transfers','nonzero_edge_flows')},flush=True)
    witnesses["original"]=P
    args.output_dir.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(args.output_dir/"witnesses.npz",**witnesses)
    (args.output_dir/"results.json").write_text(json.dumps(report,indent=2)+"\n")
