"""Replay all integral derivatives using spin-summed one-body excitations and exact outcome matrices."""
from collections import Counter,defaultdict
from functools import cache
from itertools import combinations_with_replacement,product
import gzip,json,sys
from pathlib import Path

states=[s for s in range(4096) if (s&63).bit_count()==(s>>6).bit_count()==2]
indices=set(states)

@cache
def E(a,b,state):
    entries=[]
    for offset in (0,6):
        src=1<<(b+offset);dest=1<<(a+offset)
        if not src&state:continue
        after=state^src
        if after&dest:continue
        exponent=(state&(src-1)).bit_count()+(after&(dest-1)).bit_count()
        entries.append((after|dest,(-1)**exponent))
    return entries

@cache
def twice_target(g):
    out=defaultdict(int)
    if g[0]=="h":
        p,q=g[1:]
        for a,b in {(p,q),(q,p)}:
            for s in states:
                for t,c in E(a,b,s):out[s,t]+=2*c
    else:
        p,q,r,v=g[1:]
        orbit={(a,b,c,d) for (u,z),(w,y) in [((p,q),(r,v)),((r,v),(p,q))]
               for a,b in {(u,z),(z,u)} for c,d in {(w,y),(y,w)}}
        # E_ab E_cd - delta_bc E_ad equals the normal-ordered spin-independent
        # two-electron operator for the integrals in chemist notation.
        for a,b,c,d in orbit:
            for s in states:
                for mid,gamma in E(c,d,s):
                    for t,beta in E(a,b,mid):out[s,t]+=gamma*beta
                if b==c:
                    for t,beta in E(a,d,s):out[s,t]-=beta
    return {key:value for key,value in out.items() if value}

@cache
def entries(b,x,pattern):
    z=sum(1<<j for j,a in enumerate(b) if a=="Z")
    if x&z or pattern&~z:raise ValueError("incompatible atom")
    rows=[]
    for s in states:
        if s&z!=pattern:continue
        t=s;phase=0
        for j,a in enumerate(b):
            if not x>>j&1:continue
            if a=="Y":phase+=(3 if s>>j&1 else 1)
            t^=1<<j
        if t in indices:
            if phase%2:raise ValueError("imaginary atom in a real certificate")
            rows.append(((s,t),(-1 if phase&2 else 1)))
    return rows

def run(file):
    data=json.loads(gzip.decompress(Path(file).read_bytes()))
    global states,indices
    n,m=data["sector"]
    states=[s for s in range(4096) if (s&63).bit_count()==n and (s>>6).bit_count()==m]
    indices=set(states);twice_target.cache_clear();entries.cache_clear()
    bases=data["settings"];assert len(set(bases))==len(bases) and all(len(b)==12 and set(b)<=set("XYZ") for b in bases)
    ps=list(combinations_with_replacement(range(6),2))
    keys=[("h",*a) for a in ps]+[("v",*a,*b) for a,b in combinations_with_replacement(ps,2)]
    assert keys==[tuple(r["integral"]) for r in data["recipes"]]
    for g,r in zip(keys,data["recipes"]):
        den=r["den"];assert type(den) is int and den>0
        residual=defaultdict(int,{i:-c*den for i,c in twice_target(g).items()})
        seen=set()
        for k,x,pattern,num in r["terms"]:
            assert 0<=k<len(bases) and 0<=x<4096 and 0<=pattern<4096 and type(num) is int and num and (k,x,pattern) not in seen
            seen.add((k,x,pattern))
            for key,sign in entries(bases[k],x,pattern):
                residual[key]+=2*num*sign
        if any(residual.values()):raise ValueError(f"failed full matrix for {g}")
    print("Exact independent second-quantized replay:",len(keys),f"complete {len(states)} x {len(states)} complex integral matrices,",len(bases),"local bases.")
def score(recipe,bases,k,y):
    from fractions import Fraction
    if not (0<=k<len(bases) and 0<=y<4096):raise ValueError("invalid basis or 12-bit outcome")
    z=sum(1<<j for j,c in enumerate(bases[k]) if c=="Z")
    num=sum(n*(-1)**((x&y).bit_count()) for b,x,t,n in recipe["terms"] if b==k and y&z==t)
    return Fraction(num,recipe["den"])

if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--filling",type=int,choices=(1,2,4,5))
    parser.add_argument("--shot",nargs=3,metavar=("INTEGRAL","SETTING","OUTCOME"),help="Example: --filling 2 --shot v,0,3,2,4 0 0x45")
    parser.add_argument("--energy-shot",nargs=3,metavar=("COEFFICIENTS_JSON","SETTING","OUTCOME"),
                        help='JSON coefficients keyed like "h,0,1" or "v,0,3,2,4"; omitted values are zero')
    args=parser.parse_args()
    here=Path(__file__).resolve().parent
    schedule=json.loads((here/"settings.json").read_bytes())
    for filling in ((args.filling,) if args.filling else (1,2,4,5)):
        file=here/f"recipes-{filling}.json.gz"
        data=json.loads(gzip.decompress(file.read_bytes()))
        if data["sector"]!=[filling,filling] or data["settings"]!=schedule:raise ValueError("cross-file basis or filling mismatch")
        run(file)
        if args.shot:
            label,k,y=args.shot;typ,*ids=label.split(",");key=[typ,*map(int,ids)]
            recipe=next(r for r in data["recipes"] if r["integral"]==key)
            print(f"({filling},{filling}) contribution:",score(recipe,schedule,int(k),int(y,0)))
        if args.energy_shot:
            from fractions import Fraction
            path,k,y=args.energy_shot
            coeff=json.loads(Path(path).read_text(),parse_float=Fraction)
            available={",".join(map(str,r["integral"])):r for r in data["recipes"]}
            if not isinstance(coeff,dict) or set(coeff)-set(available):raise ValueError("unknown coefficient key")
            value=sum(Fraction(c)*score(available[g],schedule,int(k),int(y,0)) for g,c in coeff.items())
            print(f"({filling},{filling}) electronic energy contribution:",value)
