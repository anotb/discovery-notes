"""Verify both bounds using the archived support, integer arithmetic and NumPy."""
from collections import defaultdict
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import struct
import numpy as np

HERE=Path(__file__).resolve().parent
N=14
def require(value,msg):
    if not value:raise ValueError(msg)
def bits(m):
    while m:
        b=m&-m;yield b;m^=b
def add_xors(gens):
    out=[0]
    for g in gens:out+= [v^g for v in out]
    return out
def rank(vectors):
    basis={}
    for v in vectors:
        while v:
            i=v.bit_length()-1
            if i not in basis:basis[i]=v;break
            v^=basis[i]
    return len(basis)
def masks(w):
    return sum(1<<i for i,a in enumerate(w) if a in "XY"),sum(1<<i for i,a in enumerate(w) if a in "YZ")
def projected():
    source=HERE.parent.parent/"inputs/H2OJW.txt"
    words=source.read_text(encoding="ascii").splitlines()
    require(sha256(("\n".join(words)+"\n").encode()).hexdigest()=="5032d95a7264f73a2ddb24c22f7a422a0fe76e08172c277c00a612d8e9a535f5","wrong source")
    one=[sum(1<<j for j in a) for a in combinations(range(7),5)]
    sector={a|(b<<7) for a in one for b in one}
    source_by_x=defaultdict(list)
    for w in words:
        x,z=masks(w);source_by_x[x].append(z)
    rows=[]
    for x,zs in sorted(source_by_x.items()):
        valid=[b for b in sector if (b^x) in sector]
        require(valid,"unexpected zero projected source word")
        diffs=[b^valid[0] for b in valid]
        gens=[]
        for spin in (127,127<<7):
            part=x&spin;k=part.bit_count()//2
            for block,weight in [(part,k),(spin^part,5-k)]:
                if weight==0 or weight==block.bit_count():gens+=list(bits(block))
                elif block:gens.append(block)
        H=add_xors(gens)
        require(len(set(H))==len(H)==1<<(14-rank(diffs)),"wrong character kernel dimension")
        require(all(all(not ((v&d).bit_count()&1) for d in diffs) for v in gens),"wrong character kernel")
        for z in sorted({min(s^h for h in H) for s in zs}):
            if not (x|z):continue
            by_axis=defaultdict(list)
            for h in H:
                zp=z^h;by_axis[zp&x].append(zp)
            minimal=[u for grp in by_axis.values() for u in grp if not any(v!=u and (v&u)==v for v in grp)]
            rows.append((x,minimal))
    require(len(rows)==750,"incorrect projected row count")
    return rows

@lru_cache(maxsize=64)
def offsets(free):
    out=np.array([0],dtype=np.int32)
    for b in bits(free):
        step=3**(b.bit_length()-1)
        out=np.concatenate((out,out+step,out+2*step))
    return out

def coverage():
    archive=gzip.decompress((HERE/"settings.bin.gz").read_bytes())
    m,k,blocks=struct.unpack_from("<III",archive)
    require((m,k,blocks)==(750,67962,12),"unexpected coverage dimensions")
    table=np.frombuffer(archive[12:],dtype=[("id","<u4"),("words","<u8",(blocks,))])
    ids=table["id"].copy()
    allowed=np.unpackbits(table["words"].copy().view(np.uint8).reshape(k,-1),axis=1,bitorder="little")[:,:m].T.copy()
    owners=np.frombuffer(gzip.decompress((HERE/"dominating.bin.gz").read_bytes()),dtype="<u4")
    require(len(table)==k and len(set(map(int,ids)))==k and ids.max()<3**14,"invalid retained settings")
    require(len(owners)==3**14 and owners.max()<k,"invalid dominance assignment")
    actual=np.zeros(3**14,dtype=bool)
    bases=json.loads((HERE/"upper.json").read_text())["bases"]
    require(len(bases)==len(set(bases)) and all(len(w)==14 and set(w)<=set("XYZ") for w in bases),"invalid settings")
    codes=[sum("XYZ".index(a)*3**j for j,a in enumerate(w)) for w in bases]
    classes=projected()
    for r,(x,minimal) in enumerate(classes):
        actual.fill(False)
        for z in minimal:
            base=sum((1 if x&b else 2)*3**(b.bit_length()-1) for b in bits(z))
            points=base+offsets(((1<<14)-1)^(x|z))
            require(np.all(allowed[r,owners[points]]),"dominance assignment omits a measurable class")
            actual[points]=True
        require(np.array_equal(actual[ids],allowed[r]),"listed coverage differs from physical coverage")
        require(np.any(actual[codes]),"upper witness misses a projected term class")
    print(f"{len(bases)} bases cover all {len(classes)} classes. Verified dominance for all {3**14:,} settings.",flush=True)
    return allowed,ids

def proof(allowed,ids):
    data=json.loads(gzip.decompress((HERE/"lower.json.gz").read_bytes()))
    cases=data["cases"];lookup={int(q):j for j,q in enumerate(ids)};prices_checked=0
    def price(slots,needed,budget,weights):
        nonlocal prices_checked
        prices_checked+=1
        require(len({i for i,w in weights})==len(weights),"duplicate term weight")
        require(all(type(i)==int and 0<=i<750 and needed[i] and type(w)==int and w>0 for i,w in weights),"invalid weights")
        num=sum(w for i,w in weights)
        require(0<num<2**48,"weight overflow")
        prices=np.zeros(len(slots),dtype=np.int64)
        for i,w in weights:prices+=allowed[i,slots].astype(np.int64)*w
        cap=int(prices.max())
        return num>budget*cap,slots[prices>=num-(budget-1)*cap]
    def dfs(obj,slots,needed,budget):
        for W in obj["pricings"]:
            if not len(slots):return
            solved,slots=price(slots,needed,budget,W)
            if solved:return
        if "uncovered" in obj:
            r=obj["uncovered"];require(needed[r] and not np.any(allowed[r,slots]),"invalid uncovered cell");return
        r=obj["branch"];branches=obj["children"]
        require(needed[r] and set(map(int,ids[slots[allowed[r,slots]!=0]]))=={q for q,c in branches},"incomplete branch")
        for q,child in branches:
            dfs(child,slots,needed&(allowed[:,lookup[q]]==0),budget-1)
    needed=np.ones(750,dtype=bool)
    done,slots=price(np.arange(len(ids)),needed,29,data["root"])
    require(not done,"unexpected root closure")
    r=cases[0][0]
    require(all(s==r for s,q,w,tree in cases),"inconsistent root row")
    require(set(map(int,ids[slots[allowed[r,slots]!=0]]))=={q for s,q,w,tree in cases},"incomplete root split")
    for s,q,W,tree in cases:
        uncovered=needed&(allowed[:,lookup[q]]==0)
        solved,_=price(slots,uncovered,28,W)
        if not solved:dfs(tree,slots,uncovered,28)
    print(f"Excluded every 29-setting cover through {len(cases)} root choices and {prices_checked} integer pricing checks.")
if __name__=="__main__":proof(*coverage())
