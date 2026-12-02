"""Direct positive-probability replay of full and persistent-rate d3 DEM posteriors.

The public decoder propagates signed and unsigned masses from past to future.
This verifier propagates separate even/odd likelihoods from future to past.
It reads no logical outcomes or released decoder calls.
"""
import argparse
from functools import lru_cache
import itertools
from pathlib import Path
import re
import numpy as np


PRIORS=("simplex_decoder_with_frequency_calibrated_prior","simplex_decoder_with_si1000_prior",
        "chromobius_decoder_with_rl_optimized_prior")
CHAIN=np.array([[.98,.02],[.20,.80]])
STATIONARY=np.array([10./11,1./11])
PATTERN=re.compile(r"([a-z_]+)\(([^)]+)\) (.*)")


def model(path):
    faults=[]
    coords={}
    for line in path.read_text().splitlines():
        kind,param,ids=PATTERN.fullmatch(line).groups()
        if kind=="detector":
            idx=int(ids[1:]); assert ids[0]=="D" and idx not in coords
            coords[idx]=tuple(map(int,param.split(",")))
        else:
            assert kind=="error"
            prob=float(param)
            assert 0<=prob<.5
            if prob:
                faults.append((prob,ids.split()))
    assert set(coords)==set(range(len(coords)))
    times=sorted({c[2] for c in coords.values()})
    # Change bit ordering independently at each layer to exercise boundaries.
    layers=[sorted([i for i,c in coords.items() if c[2]==t],reverse=bool(k%2))
            for k,t in enumerate(times)]
    assert len(layers[0])==len(layers[-1])==3 and all(len(v)==6 for v in layers[1:-1])
    key={idx:(t,j) for t,ids in enumerate(layers) for j,idx in enumerate(ids)}
    blocks=[[] for v in layers]
    for prob,tokens in faults:
        detectors=set()
        logical=0
        for tok in tokens:
            if tok=="^":
                continue
            if tok=="L0":
                logical ^= 1
            else:
                assert tok[0]=="D"
                detectors.symmetric_difference_update([int(tok[1:])])
        if not detectors and not logical:
            continue
        t=min((key[i][0] for i in detectors),default=0)
        # Exposure of a cross-layer fault is governed by the state at
        # its earliest layer. Pure logical errors are assigned to layer zero.
        left=right=0
        for i in detectors:
            k,j=key[i]
            assert k==t or k==t+1
            if k==t:left ^= 1<<j
            else:right ^= 1<<j
        blocks[t].append((prob,left,right,logical))
    return layers,[tuple(sorted(v)) for v in blocks]


def retune(p,a):
    return -.5*np.expm1(a*np.log1p(-2*p))


@lru_cache(maxsize=48)
def kernel(left,right,events,intensity):
    # No transform or signed cancellation. Enumerate the aggregate parity
    # distribution by convolving the two outcomes of each independent fault.
    p=np.zeros(left*right*2)
    p[0]=1
    state=np.arange(len(p),dtype=np.uint32)
    for prob,l,r,b in events:
        m=(b*right+r)*left+l
        flip=retune(prob,intensity)
        p=(1-flip)*p+flip*p[state ^ m]
    assert abs(p.sum()-1)<1e-12 and np.min(p)>=0
    return tuple(np.ascontiguousarray(k) for k in p.reshape(2,right,left))


def reverse(obs,widths,blocks,rates=(1.,),transition=None,pi=None,xp=np):
    n=obs.shape[0]
    transition=np.ones((1,1)) if transition is None else transition
    pi=np.ones(1) if pi is None else pi
    assert np.allclose(transition.sum(1),1) and np.allclose(pi@transition,pi)
    # Current arrays are suffix likelihoods for both future logical parities,
    # conditional on the incoming error mask and on the current hidden state.
    if xp is not np:
        obs=xp.asarray(obs)
    future=xp.zeros((len(rates),2,n,1))
    future[:,0]=1
    for t in range(len(blocks)-1,-1,-1):
        a=1<<widths[t]
        b=1<<widths[t+1] if t+1<len(widths) else 1
        ix=obs[:,t,None] ^ xp.arange(a)
        temp=[]
        for j,rate in enumerate(rates):
            suffix=sum(transition[j,k]*future[k] for k in range(len(rates)))
            clean,flip=(xp.asarray(v) for v in kernel(a,b,blocks[t],rate))
            # For incoming carry m, fault syndrome at t must be obs[t] XOR m.
            even=suffix[0]@clean+suffix[1]@flip
            odd=suffix[0]@flip+suffix[1]@clean
            temp.append(xp.stack((xp.take_along_axis(even,ix,axis=1),xp.take_along_axis(odd,ix,axis=1))))
        future=xp.stack(temp)
        normal=future.sum(axis=1).max(axis=(0,2))
        assert bool(xp.all(normal>0))
        future/=normal[None,None,:,None]
    even,odd=sum(pi[j]*future[j,:,:,0] for j in range(len(rates)))
    assert bool(xp.all(even+odd>0))
    result=(even-odd)/(even+odd)
    return result if xp is np else xp.asnumpy(result)


def brute():
    # Enumerate all 8 hidden trajectories and 32 fault trajectories before
    # conditioning on the three observed parity bits.
    widths=(1,1,1)
    blocks=(((.08,1,1,0),(.12,0,0,1)),((.15,1,1,1),(.03,1,0,0)),((.19,1,0,1),))
    observations=np.array(list(itertools.product((0,1),repeat=3)))
    tally=np.zeros((8,2))
    for states in itertools.product(range(2),repeat=3):
        path=STATIONARY[states[0]]*CHAIN[states[0],states[1]]*CHAIN[states[1],states[2]]
        for picks in itertools.product((0,1),repeat=5):
            i=0; bits=[0]*4; logical=0; weight=path
            for t,events in enumerate(blocks):
                for p,l,r,b in events:
                    hot=(.8,3.)[states[t]]
                    q=(1-(1-2*p)**hot)/2
                    weight*=q if picks[i] else 1-q
                    if picks[i]:
                        bits[t]^=l;bits[t+1]^=r;logical^=b
                    i+=1
            tally[bits[0]*4+bits[1]*2+bits[2],logical]+=weight
    assert abs(tally.sum()-1)<2e-14
    expected=(tally[:,0]-tally[:,1])/tally.sum(1)
    got=reverse(observations,widths,blocks,(.8,3.),CHAIN,STATIONARY)
    np.testing.assert_allclose(got,expected,atol=2e-14,rtol=0)


def audit_run(path, indices, xp=np):
    packed=np.fromfile(path/"detection_events.b8",np.uint8).reshape(50000,-1)[indices]
    values=[]
    for i,name in enumerate(PRIORS):
        layers,blocks=model(path/"decoding_results"/name/"error_model.dem")
        widths=list(map(len,layers)); masks=[]
        for layer in layers:
            idx=np.array(layer)
            bits=(packed[:,idx//8]>>(idx%8))&1
            masks.append(bits @ (1<<np.arange(len(idx))))
        obs=np.array(masks).T
        values.append(reverse(obs,widths,blocks,xp=xp))
        if i==0:
            burst=reverse(obs,widths,blocks,(.8,3.),CHAIN,STATIONARY,xp=xp)
    return np.column_stack(values+[burst])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("run",type=Path,nargs="?")
    p.add_argument("--reference",type=Path)
    p.add_argument("--out",type=Path)
    p.add_argument("--shots",type=int,default=256)
    a=p.parse_args()
    brute()
    print("Synthetic independent hidden-chain enumeration passed.")
    if a.run:
        ix=np.random.default_rng(199102).choice(50000,size=a.shots,replace=False)
        values=audit_run(a.run,ix)
        if a.reference:
            expect=np.load(a.reference)["scores"][ix]
            diff=np.max(abs(values-expect),axis=0)
            np.testing.assert_allclose(values,expect,atol=5e-8,rtol=0)
            print("Maximum signed-posterior differences:",diff)
        if a.out:np.savez(a.out,rows=ix,scores=values)
