"""Forward inference for three independent DEMs and a two-intensity Markov DEM."""
import argparse
import hashlib,json
from pathlib import Path
from collections import defaultdict
import numpy as np
import stim
from get import H,BASE,FR,SI,RL,NN,NNOUT


def transform(a):
    v=np.array(a,copy=True)
    k=1
    while k<len(v):
        pair=v.reshape(-1,2,k)
        x=pair[:,0].copy()
        pair[:,0]=x+pair[:,1];pair[:,1]=x-pair[:,1]
        k*=2
    return v


def circuit(run):
    coords=stim.Circuit.from_file(str(run/'circuit_ideal.stim')).get_detector_coordinates()
    time=sorted({c[2] for c in coords.values()})
    layers=[sorted(((tuple(v[j] for j in (3,0,1)),i) for i,v in coords.items() if v[2]==t)) for t in time]
    assert len(layers[0])==len(layers[-1])==3 and all(len(layer)==6 for layer in layers[1:-1])
    ids={}
    masks=np.full((len(layers),6),len(coords),int)
    kinds=np.full((len(layers),6),-1,int)
    for t,layer in enumerate(layers):
        for j,((kind,x,y),i) in enumerate(layer):
            ids[i]=(t,j);masks[t,j]=i;kinds[t,j]=int(kind)
    assert all(set(row)==set(kinds[1]) for row in kinds[1:-1]) and len(set(kinds[1]))==6
    assert len(coords)==len(ids)==sum(map(len,layers))
    return ids,masks,kinds


def compile_model(file,ids,n):
    blocks=[defaultdict(list) for _ in range(n)]
    for op in stim.DetectorErrorModel.from_file(str(file)).flattened():
        if op.type!='error':continue
        targets=op.targets_copy()
        obs=sum(t.is_logical_observable_id() for t in targets)%2
        support=[ids[t.val] for t in targets if t.is_relative_detector_id()]
        if not support and not obs:continue
        start=min((v[0] for v in support),default=0);mask=0
        for time,j in support:
            assert 0<=time-start<=1
            mask^=1<<(6*(time-start)+j)
        probs=op.args_copy()
        assert len(probs)==1 and 0<=probs[0]<.5
        blocks[start][obs,mask].append(probs[0])
    return blocks


def char_kernel(block,intensity):
    table=np.zeros((2,4096))
    for (ell,mask),ps in block.items():
        table[ell,mask]=np.log1p(-2*np.array(ps)).sum()*intensity
    mass=table.sum()
    matrices=[]
    for sign in (1,-1):
        characteristic=np.exp(.5*(mass-transform(table[0]+sign*table[1])))
        matrices.append((transform(characteristic)/4096).reshape(64,64).T.copy())
    total,signed=matrices
    assert np.abs(total.sum()-1)<1e-12 and np.min(total)>-1e-14 and np.max(np.abs(signed)-total)<1e-14
    total=np.maximum(total,0);signed=np.clip(signed,-total,total)
    return total,signed


def posterior(blocks,y,xp,hot,dtype):
    # Joint distribution of carry syndrome and latent intensity; a second copy
    # is weighted by the current logical parity sign.
    B=len(y)
    rates=(.8,3.) if hot else (1.,)
    pi=(10/11,1/11) if hot else (1.,)
    rows=xp.arange(B)[:,None];vec=xp.arange(64)[None,:]
    weights=[];signed=[]
    for p in pi:
        v=xp.zeros((B,64),dtype=dtype);v[:,0]=p
        weights.append(v);signed.append(v.copy())
    for t,block in enumerate(blocks):
        order=vec^y[:,t,None]
        for k,rate in enumerate(rates):
            u,v=char_kernel(block,rate)
            weights[k]=weights[k][rows,order]@xp.asarray(u,dtype=dtype)
            signed[k]=signed[k][rows,order]@xp.asarray(v,dtype=dtype)
        norm=sum(v.sum(axis=1) for v in weights)
        assert float(norm.min())>1e-20
        for k in range(len(rates)):
            weights[k]/=norm[:,None];signed[k]/=norm[:,None]
        if hot and t+1<len(blocks):
            weights=[.98*weights[0]+.20*weights[1], .02*weights[0]+.80*weights[1]]
            signed=[.98*signed[0]+.20*signed[1], .02*signed[0]+.80*signed[1]]
    result=sum(v.sum(1) for v in signed)
    result=result if xp is np else xp.asnumpy(result)
    assert np.max(np.abs(result))<1.0001
    return result


def data(run,indices,kinds):
    raw=np.fromfile(run/'detection_events.b8',np.uint8).reshape(50000,-1)
    n=np.max(indices)
    unpack=np.unpackbits(raw,axis=1,bitorder='little')[:,:n]
    bits=np.pad(unpack,((0,0),(0,1)))[:,indices]
    # Interior checks are ordered by type then location. Map boundary checks
    # to that same six-column type order for the persistent-site summaries.
    y=(bits@np.array([1,2,4,8,16,32],dtype=np.uint8)).astype(np.int32)
    checks=np.zeros_like(bits)
    for t,types in enumerate(kinds):
        valid=np.flatnonzero(types>=0)
        for j in valid:checks[:,t,types[j]]=bits[:,t,j]
    layer=checks.sum(2)
    feat=[checks[:,:,j].sum(1) for j in range(6)]+[checks[:,:,:3].sum((1,2)),checks[:,:,3:].sum((1,2)),layer[:,0],layer[:,-1],layer.max(1)]
    for lag in (1,2,3,6):
        pairs=checks[:,lag:]&checks[:,:-lag]
        feat.extend(pairs[:,:,j].sum(1) for j in range(6))
    return y,np.column_stack(feat).astype(np.uint16)


def features(run,xp,dtype):
    ids,indices,kinds=circuit(run)
    y,counts=data(run,indices,kinds)
    ys=xp.asarray(y)
    scores=[]
    for source in (FR,SI,RL):
        blocks=compile_model(run/'decoding_results'/source/'error_model.dem',ids,len(indices))
        scores.append(posterior(blocks,ys,xp,False,dtype))
        if source==FR:burst=posterior(blocks,ys,xp,True,dtype)
    scores.append(burst)
    return np.column_stack(scores),counts


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument("split",choices=("train","test"))
    ap.add_argument("--cpu",action="store_true")
    ap.add_argument("--fp32",action="store_true")
    ap.add_argument("--one")
    opt=ap.parse_args()
    if opt.split=="test":assert (H/'frozen.json').exists()
    if opt.cpu:xp=np
    else:import cupy as xp
    for run in sorted((H/'raw'/BASE).glob('*/*/*/r*')):
        ds,patch,basis,duration=run.relative_to(H/'raw'/BASE).parts
        if (ds=='dataset_3')!=(opt.split=='test'):continue
        key='_'.join((ds,patch,basis,duration))
        if opt.one and key!=opt.one:continue
        dest=H/('features-fp32' if opt.fp32 else 'features')/(key+'.npz')
        if dest.exists():continue
        dest.parent.mkdir(exist_ok=True)
        scores,counts=features(run,xp,xp.float32 if opt.fp32 else xp.float64)
        np.savez(dest,scores=scores,counts=counts)
        print(key,flush=True)
