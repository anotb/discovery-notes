"""Exact four-row join over independent affine dilations of the surviving character profiles."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from character_search import ROOT, SCALE, Screen, patterns


def generator(p):
    for g in range(2,p):
        if len({pow(g,k,p) for k in range(p-1)})==p-1: return g
    raise ValueError('prime order required')


def unpack(p,coef,mask):
    x=np.arange(p)
    leg=np.full(p,-1,dtype=np.int8)
    leg[x*x%p]=1
    leg[0]=0
    value=np.full(p,coef[0],dtype=np.int64)
    for z in coef[1:]: value=(value*x+z)%p
    a=leg[value]
    roots=np.flatnonzero(a==0)
    a[roots]=[1 if mask>>i&1 else -1 for i in range(len(roots))]
    return a


def paf(row,coordinates):
    # PAF(s) = p - 2 Hamming-distance(row, shift(row,s)). All integer.
    bits=sum(1<<int(i) for i in np.flatnonzero(row<0))
    n=len(row);mask=(1<<n)-1
    return np.array([n-2*(bits^(((bits>>int(k))|(bits<<(n-int(k))))&mask)).bit_count()
                     for k in coordinates],dtype=np.int16)


def canonical(v):
    v=np.asarray(v,dtype='<i2')
    n=len(v); repeat=v.tobytes()*2
    return min(repeat[k:k+2*n] for k in range(0,2*n,2))


def catalogue(p, dirs):
    g=generator(p)
    coords=np.array([pow(g,k,p) for k in range(p//2)])
    sc=Screen(p,'cpu')
    loc=np.minimum(coords,p-coords)-1
    C,S=sc.cos[loc],sc.sin[loc]
    profiles=[];bounds=[];items=[];seen=set()
    for dr in dirs:
        for path in sorted(dr.glob(f'p{p}-*.json')):
            for coef,mask,s,small in json.loads(path.read_text())['accepted']:
                a=unpack(p,coef,mask)
                assert abs(a.sum())==s
                ac=paf(a,coords)
                key=canonical(ac)
                if key in seen: continue
                seen.add(key)
                re=np.maximum(0,abs(C@a)-p)
                im=np.maximum(0,abs(S@a)-p)
                bound=(re*re+im*im)//(SCALE*SCALE)
                if bound.max()>4*p: continue
                profiles.append(ac);bounds.append(bound);items.append((coef,mask,s))
    return np.array(profiles,dtype=np.int16),np.array(bounds,dtype=np.int16),items,g


def choose_splits(p, sizes):
    splits={}
    for t in patterns(p):
        if any(v not in sizes for v in t): continue
        options=[]
        for j in (1,2,3):
            a=(t[0],t[j]);b=tuple(x for k,x in enumerate(t) if k not in (0,j))
            def cost(x): return sizes[x[0]]*sizes[x[1]]
            options.append((cost(a)+cost(b),tuple(sorted((a,b)))))
        splits[t]=min(options)[1]
    return splits


class Join:
    def __init__(self,p,device,ac,lo,items):
        self.p=p; self.n=p//2; self.device=device
        self.ac=ac;self.lo=lo;self.items=items
        if device=='cuda':
            import cupy as cp
            self.cp=cp
            self.kernel=cp.RawKernel((ROOT/'join.cu').read_text(),'search_pairs')
            self.gpu=(cp.asarray(ac),cp.asarray(lo),cp.asarray(np.argsort(-lo,axis=1).astype(np.int16)))

    def collect(self,pair):
        ia=[i for i,x in enumerate(self.items) if x[2]==pair[0]]
        ib=[i for i,x in enumerate(self.items) if x[2]==pair[1]]
        pairs=list(combinations_with_replacement(ia,2) if pair[0]==pair[1] else product(ia,ib))
        keys=[]; codes=[]
        for off in range(0,len(pairs),2048):
            chunk=np.asarray(pairs[off:off+2048],dtype=np.int32)
            if self.device=='cuda':
                cp=self.cp;n=self.n
                out=cp.empty(len(chunk)*n,dtype='uint64')
                gp=tuple(cp.asarray(np.ascontiguousarray(v)) for v in chunk.T)
                self.kernel(((len(out)+127)//128,),(128,),self.gpu+gp+(
                    np.int32(len(chunk)),np.int32(n),np.int32(4*self.p),out))
                hits=cp.flatnonzero(out!=np.uint64(2**64-1))
                kk=out[hits].get()
                jj=hits.get()
            else:
                output=[];idx=[]
                for k,(i,j) in enumerate(chunk):
                    for r in range(self.n):
                        if np.max(self.lo[i]+np.roll(self.lo[j],-r))>4*self.p: continue
                        v=self.ac[i].astype(np.int64)+np.roll(self.ac[j],r)
                        output.append((int(v@v)<<32)|(int(v@np.roll(v,1))&0xffffffff))
                        idx.append(k*self.n+r)
                kk=np.array(output,dtype=np.uint64);jj=np.array(idx,dtype=np.int32)
            ij=chunk[jj//self.n].astype(np.uint64)
            ids=(ij[:,0]*len(self.items)+ij[:,1])*self.n+jj%self.n
            keys.append(kk);codes.append(ids.astype(np.uint64))
        return np.concatenate(keys),np.concatenate(codes),len(pairs)*self.n

    def decode(self,id):
        a,r=divmod(int(id),self.n)
        i,j=divmod(a,len(self.items))
        return i,j,r

    def find(self,u,v):
        keys,ids=u; keys2,ids2=v
        common=np.intersect1d(keys,keys2)
        if not len(common): return None
        ix=np.flatnonzero(np.isin(keys,common))
        jx=np.flatnonzero(np.isin(keys2,common))
        joins=defaultdict(dict)
        for k in ix:
            i,j,r=self.decode(ids[k])
            vector=self.ac[i]+np.roll(self.ac[j],r)
            joins[int(keys[k])][canonical(vector)]=(i,j,r)
        for k in jx:
            i,j,r=self.decode(ids2[k])
            vector=self.ac[i]+np.roll(self.ac[j],r)
            pair=joins[int(keys2[k])].get(canonical(-vector))
            if pair is None: continue
            u,v,q=pair
            vec=self.ac[u]+np.roll(self.ac[v],q)
            for s in range(self.n):
                if np.all(vec+np.roll(vector,s)==0): return [u,v,i,j],[0,q,s,(r+s)%self.n]
            raise AssertionError('cyclic key collision')
        return None


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prime',type=int,default=599)
    parser.add_argument('--device',choices=('cpu','cuda'),default='cpu')
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('dirs',type=Path,nargs='+')
    a=parser.parse_args()
    ac,lo,items,g=catalogue(a.prime,a.dirs)
    sizes=Counter(x[2] for x in items)
    splits=choose_splits(a.prime,sizes)
    engine=Join(a.prime,a.device,ac,lo,items)
    run_id=sha256(json.dumps(items).encode()).hexdigest()[:12]
    outdir=a.out/run_id
    outdir.mkdir(exist_ok=True,parents=True)
    stats={}; solution=None
    for pa,pb in sorted(set(splits.values())):
        both=[]
        for pair in (pa,pb):
            key=f'{pair[0]}_{pair[1]}'
            file=outdir/f'{key}.npz'
            if not file.exists():
                st=perf_counter()
                keys,ids,tried=engine.collect(pair)
                staging=file.with_suffix('.part.npz')
                np.savez(staging,keys=keys,ids=ids,tried=np.array(tried))
                staging.replace(file)
                print(key,tried,len(keys),round(perf_counter()-st,2),flush=True)
            with np.load(file) as z:
                both.append((z['keys'],z['ids']))
                stats[key]=[int(z['tried']),len(z['keys'])]
        hit=engine.find(*both)
        if hit:
            indices,rotations=hit
            # A PAF shifted by +r means row argument scaled by g^(-r).
            rows=[unpack(a.prime,*items[i][:2])[(np.arange(a.prime)*pow(g,-r,a.prime))%a.prime]
                  for i,r in zip(indices,rotations)]
            cor=sum(paf(w,np.arange(1,a.prime//2+1)) for w in rows)
            assert np.all(cor==0)
            solution=[w.tolist() for w in rows]
            break
    result=dict(prime=a.prime,catalogue_sha=run_id,unique_profiles=len(items),sizes=sizes,
                pattern_count=len(splits),stats=stats,solution=solution)
    (outdir/'result.json').write_text(json.dumps(result,indent=2)+'\n')
    print('Result',outdir,'profiles',len(items),'relative pairs tested',sum(x[0] for x in stats.values()),
          'spectrally admissible',sum(x[1] for x in stats.values()),'solution',solution is not None)


if __name__=='__main__': main()
