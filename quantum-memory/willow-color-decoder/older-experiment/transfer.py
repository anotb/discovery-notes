"""Logical posterior from all checks of one measured basis in a two-layer DEM."""
from collections import defaultdict

import numpy as np
import stim

FREQ = "simplex_decoder_with_frequency_calibrated_prior"
SI = "simplex_decoder_with_si1000_prior"


def walsh(a):
    result = np.array(a, copy=True)
    step = 1
    while step < len(result):
        block = result.reshape(-1,2,step)
        first = block[:,0].copy()
        block[:,0] = first + block[:,1]
        block[:,1] = first - block[:,1]
        step *= 2
    return result


def build_kernels(block, bits):
    size = 1 << (2*bits)
    chars = np.zeros((2,size))
    for (mask,logical),p in block:
        assert 0 <= p < .5
        chars[logical,mask] += np.log1p(-2*p)
    norm = chars.sum()
    matrices=[]
    for sign in (+1,-1):
        characteristic = np.exp(.5*(norm-walsh(chars[0]+sign*chars[1])))
        matrix = (walsh(characteristic)/size).reshape(1<<bits,1<<bits).T
        matrices.append(matrix)
    total,signed=matrices
    assert np.min(total) > -2e-14 and np.max(np.abs(signed)-total) < 2e-14
    assert abs(total.sum()-1)<1e-12
    total=np.maximum(total,0)
    signed=np.minimum(np.maximum(signed,-total),total)
    return total,signed


def build(run):
    c=stim.Circuit.from_file(str(run/"circuit_ideal.stim"))
    coord={i:tuple(int(x) for x in coords) for i,coords in c.get_detector_coordinates().items()}
    times=sorted({v[2] for v in coord.values()})
    first={v[3]//3 for v in coord.values() if v[2]==times[0]}
    assert len(first)==1
    basis=first.pop()
    # The terminal detectors of the 2025 circuit use the opposite ancilla
    # coordinates. Each layer can use its own ordering of the nine syndrome
    # bits: the fault masks and shot bits undergo the same permutation.
    indices=[]
    ids={}
    for t,tick in enumerate(times):
        selected=sorted((x,y,k,det) for det,(x,y,physical,k) in coord.items()
                        if physical==tick and k//3==basis)
        assert len(selected)==9 and len({row[:3] for row in selected})==9
        chosen=[row[3] for row in selected]
        ids.update({det:(t,j) for j,det in enumerate(chosen)})
        indices.append(chosen)
    last=len(times)-1
    indices=np.asarray(indices,dtype=int)
    dem=stim.DetectorErrorModel.from_file(str(run/"decoding_results"/FREQ/"error_model.dem")).flattened()
    assert dem.num_detectors==len(coord) and dem.num_observables==1
    blocks=[defaultdict(list) for _ in range(last+1)]
    for op in dem:
        if op.type!='error':continue
        targets=op.targets_copy()
        logical=sum(x.is_logical_observable_id() for x in targets)%2
        selected=[ids[x.val] for x in targets if x.is_relative_detector_id() and x.val in ids]
        if not selected and not logical:continue
        t=min((v[0] for v in selected),default=0)
        mask=0
        for u,j in selected:
            assert 0<=u-t<=1
            mask^=1<<(j+9*(u-t))
        blocks[t][mask,logical].append(op.args_copy()[0])
    # Combine independent faults of precisely identical projected action.
    combined=[]
    for block in blocks:
        merged=[]
        for key,probs in sorted(block.items()):
            p=-.5*np.expm1(np.log1p(-2*np.array(probs)).sum())
            merged.append((key,float(p)))
        combined.append(tuple(merged))
    return indices,combined,len(coord)


def classify(run,xp,dtype,all_shots=False):
    freq,si=[np.fromfile(run/"decoding_results"/name/"obs_flips_predicted.b8",np.uint8) for name in (FREQ,SI)]
    assert freq.ndim==1 and freq.shape==si.shape and len(freq)>0 and (freq<2).all() and (si<2).all()
    idx=np.arange(len(freq)) if all_shots else np.flatnonzero(freq!=si)
    indices,blocks,ndet=build(run)
    raw=np.fromfile(run/"detection_events.b8",np.uint8).reshape(len(freq),(ndet+7)//8)
    data=np.unpackbits(raw[idx],axis=1,bitorder='little')[:,indices]
    y=(data * (2**np.arange(9))).sum(axis=2)
    y=xp.asarray(y,dtype=xp.int32)
    n=len(y)
    total=xp.zeros((n,512),dtype=dtype);total[:,0]=1
    signed=total.copy()
    rows=xp.arange(n,dtype=xp.int32)[:,None];masks=xp.arange(512,dtype=xp.int32)[None,:]
    cache={}
    for t,block in enumerate(blocks):
        if block not in cache:
            U,V=build_kernels(block,9)
            cache[block]=(xp.asarray(U,dtype=dtype,order='C'),xp.asarray(V,dtype=dtype,order='C'))
        U,V=cache[block]
        order=y[:,t,None]^masks
        total=total[rows,order]@U
        signed=signed[rows,order]@V
        scale=total.sum(axis=1)
        assert float(scale.min())>1e-15
        total/=scale[:,None];signed/=scale[:,None]
    mean=signed.sum(axis=1)
    if xp is not np:mean=xp.asnumpy(mean)
    assert np.max(np.abs(mean))<1.0001
    # Positive means the posterior favors reversing the calibrated decision.
    raw_score=mean*(2*freq[idx].astype(float)-1)
    return idx,raw_score


def brute_test():
    block=[((1,0),.07),((5,1),.13),((8,0),.04),((10,1),.11),((0,1),.15)]
    U,V=build_kernels(block,2)
    look=np.zeros((2,4,4))
    for configuration in range(1<<len(block)):
        weight=1; m=0; ell=0
        for k,((a,l),p) in enumerate(block):
            if (configuration>>k)&1:
                m^=a;ell^=l;weight*=p
            else:weight*=1-p
        look[ell,m%4,m//4]+=weight
    np.testing.assert_allclose(look.sum(0),U,atol=2e-15)
    np.testing.assert_allclose(look[0]-look[1],V,atol=2e-15)
