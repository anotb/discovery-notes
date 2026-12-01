"""Search affine classes of polynomial quadratic-character rows for circulant Hadamard blocks."""

import argparse
from collections import Counter
from itertools import combinations_with_replacement, product
import json
from math import gcd, isqrt
from pathlib import Path
import random
from time import perf_counter

import numpy as np

ROOT=Path(__file__).resolve().parent
SCALE=1_000_000


def patterns(p):
    return [r for r in combinations_with_replacement(range(1,isqrt(4*p)+1,2),4)
            if sum(v*v for v in r)==4*p]


def models(p,degree,first,last):
    # All representatives are monic and depressed (no x^(d-1) coefficient).
    # A shift and nonzero input dilation permute the PAF. Leading-coefficient
    # normalization changes at most the overall sign, including filled zero positions.
    if degree==3:
        assert gcd(3,p-1)==1 and p%4==3
        base=[(1,0,a,1) for a in range(p)] + [(1,0,a,0) for a in (0,1,p-1)]
        return base[first:last]
    if degree==4:
        assert gcd(3,p-1)==1 and p%4==3
        rows=[]
        for a in range(first,last):
            if a<p:
                rows.extend((1,0,a,1,c) for c in range(p))
            elif a in (p,p+1):
                rows.extend((1,0,1 if a==p else p-1,0,c) for c in range(p))
            elif a==p+2:
                rows.extend((1,0,0,0,c) for c in (0,1,p-1))
        return rows
    assert degree==5 and gcd(5,p-1)==1 and gcd(3,p-1)==1 and p%4==3
    # For d != 0, uniquely normalize d to 1 by a fifth power. At d = 0,
    # normalize nonzero b to 1 by a cube; then normalize nonzero a
    # up to square class, or (if all earlier coefficients vanish) nonzero c.
    rows=[]
    for i in range(first,last):
        if i<p*p:
            rows.extend((1,0,i//p,i%p,c,1) for c in range(p))
        elif i<p*p+p:
            rows.extend((1,0,i-p*p,1,c,0) for c in range(p))
        elif i<p*p+p+2:
            rows.extend((1,0,1 if i==p*p+p else p-1,0,c,0) for c in range(p))
        else:
            rows.extend((1,0,0,0,c,0) for c in (0,1,p-1))
    return rows


def filled_rows(p, coefficients, table):
    x=np.arange(p,dtype=np.int64)
    pol=np.ones((len(coefficients),p),dtype=np.int64)
    for col in coefficients.T[1:]:
        pol=(pol*x+col[:,None])%p
    words=table[pol]
    counts=(words==0).sum(axis=1)
    for z in np.unique(counts):
        indices=np.flatnonzero(counts==z)
        block=words[indices].copy()
        holes=np.nonzero(block==0)[1].reshape(len(indices),z)
        for number in range(2**int(z)):
            signs=np.array([1 if number>>i&1 else -1 for i in range(z)],dtype=np.int8)
            if z:
                block[np.arange(len(indices))[:,None],holes]=signs
            yield indices,number,block


class Screen:
    def __init__(self,p,device):
        self.p=p
        self.patterns=patterns(p)
        self.admissible={v for t in self.patterns for v in t}
        self.paley={v for t in self.patterns if t[0]==1 for v in t[1:]}
        self.table=np.full(p,-1,dtype=np.int8)
        self.table[np.arange(p)**2%p]=1
        self.table[0]=0
        coordinates=(np.arange(1,p//2+1)[:,None]*np.arange(p))%p
        roots=np.loadtxt(ROOT/f'roots-{p}.txt',dtype=np.int64)
        assert roots.shape==(p,2)
        self.cos=roots[:,0][coordinates]
        self.sin=roots[:,1][coordinates]
        self.device=device
        if device=='cuda':
            import torch
            self.torch=torch
            assert torch.cuda.is_available()
            torch.cuda.set_per_process_memory_fraction(0.12)
            torch.backends.cuda.cufft_plan_cache.max_size=16

    def fft_peak(self,rows):
        if self.device=='cuda':
            padded=1<<(len(rows)-1).bit_length()
            x=self.torch.zeros((padded,self.p),device='cuda',dtype=self.torch.float64)
            x[:len(rows)].copy_(self.torch.as_tensor(rows))
            vals,ks=self.torch.abs(self.torch.fft.rfft(x)[:len(rows),1:]).max(dim=1)
            return ks.cpu().numpy(),vals.cpu().numpy()
        f=np.abs(np.fft.rfft(rows,axis=1)[:,1:])
        k=np.argmax(f,axis=1)
        return k,f[np.arange(len(rows)),k]

    def certified_lower_bounds(self,rows,k):
        # Each grid component errs by <1/SCALE. An exact integer lower bound
        # applies to the true Fourier power; the FFT only chooses a test frequency.
        p=self.p
        r=np.einsum('ij,ij->i',rows,self.cos[k],dtype=np.int64)
        i=np.einsum('ij,ij->i',rows,self.sin[k],dtype=np.int64)
        assert 2*(p*SCALE+p)**2 < np.iinfo(np.int64).max
        return np.maximum(0,abs(r)-p)**2 + np.maximum(0,abs(i)-p)**2

    def shard(self,degree,first,last,mode):
        start=perf_counter()
        rows=models(self.p,degree,first,last)
        totals=Counter()
        accepted=[]
        closest=None
        for offset in range(0,len(rows),1024):
            co=np.array(rows[offset:offset+1024])
            for ix,mask,words in filled_rows(self.p,co,self.table):
                totals['completed_words']+=len(words)
                sums=np.abs(words.sum(axis=1))
                valid=np.isin(sums,list(self.paley if mode=='paley' else self.admissible))
                totals['row_sum_rejected']+=int((~valid).sum())
                if not valid.any(): continue
                v=words[valid]
                ids=ix[valid]
                sums=sums[valid]
                k,peaks=self.fft_peak(v)
                lower=self.certified_lower_bounds(v,k)
                cap=3*self.p-1 if mode=='paley' else 4*self.p
                good=lower<=cap*SCALE*SCALE
                totals['certified_paley_rejections' if mode=='paley' else 'certified_four_block_rejections']+=int((~good).sum())
                for j in np.flatnonzero(good):
                    small=bool(sums[j] in self.paley and lower[j]<=(3*self.p-1)*SCALE*SCALE)
                    accepted.append([co[ids[j]].tolist(),mask,int(sums[j]),small])
                j=int(np.argmin(peaks))
                if closest is None or peaks[j]<closest[0]:
                    closest=[float(peaks[j]),co[ids[j]].tolist(),mask,int(sums[j])]
        return dict(p=self.p,degree=degree,mode=mode,first=first,last=last,models=len(rows),
                    device=self.device,seconds=round(perf_counter()-start,3),counts=totals,
                    closest_peak=closest,accepted=accepted)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prime',type=int,default=599)
    parser.add_argument('--degree',type=int,choices=(3,4,5),required=True)
    parser.add_argument('--first',type=int,default=0)
    parser.add_argument('--last',type=int)
    parser.add_argument('--shard-size',type=int,default=20)
    parser.add_argument('--mode',choices=('four','paley'),default='four')
    parser.add_argument('--order-seed',type=int,help='shuffle whole shards reproducibly')
    parser.add_argument('--seconds',type=float,help='stop after the first completed shard beyond this many seconds')
    parser.add_argument('--device',choices=('cpu','cuda'),default='cpu')
    parser.add_argument('--out',type=Path,required=True)
    a=parser.parse_args()
    limit=a.prime+3 if a.degree!=5 else a.prime**2+a.prime+3
    end=limit if a.last is None else a.last
    assert 0<=a.first<end<=limit and a.shard_size>0
    a.out.mkdir(exist_ok=True,parents=True)
    screen=Screen(a.prime,a.device)
    starts=list(range(a.first,end,a.shard_size))
    if a.order_seed is not None:
        random.Random(a.order_seed).shuffle(starts)
    clock=perf_counter()
    for first in starts:
        last=min(first+a.shard_size,end)
        tag='-paley' if a.mode=='paley' else ''
        path=a.out/f'p{a.prime}-d{a.degree}{tag}-{first}-{last}.json'
        if path.exists(): continue
        result=screen.shard(a.degree,first,last,a.mode)
        tmp=path.with_suffix('.part')
        tmp.write_text(json.dumps(result,separators=(',',':'))+'\n')
        tmp.replace(path)
        print(first,last,result['counts']['completed_words'],len(result['accepted']),result['seconds'],flush=True)
        if a.seconds is not None and perf_counter()-clock>=a.seconds: break
