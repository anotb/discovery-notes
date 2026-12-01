"""Independent spin-resolved RDM certificate checker using signed, ordered occupation lists."""
from collections import defaultdict,Counter
from functools import cache
from itertools import combinations,combinations_with_replacement
from fractions import Fraction
import argparse,gzip,json
from pathlib import Path

STATES=[s for s in range(4096) if (s&63).bit_count()==(s>>6).bit_count()==2]
B=set(STATES)
def require(truth,msg):
    if not truth:raise ValueError(msg)
def fermion(s,I,J):
    occupied=[i for i in range(12) if s>>i&1];sign=1
    for m in J:
        if m not in occupied:return 0,0
        k=occupied.index(m);sign*=(-1)**k;occupied.pop(k)
    for m in reversed(I):
        if m in occupied:return 0,0
        k=sum(i<m for i in occupied);sign*=(-1)**k;occupied.insert(k,m)
    return sum(1<<i for i in occupied),sign
@cache
def measurement(b,x,t):
    z=sum(1<<i for i,c in enumerate(b) if c=="Z")
    require(0<=x<4096 and 0<=t<4096 and x&z==0 and t&~z==0,"invalid conditional parity")
    terms=[]
    for s in STATES:
        if (s&z)!=t or (s^x) not in B:continue
        phase=0
        for i,c in enumerate(b):
            if x>>i&1 and c=="Y":phase+=3 if (s>>i)&1 else 1
        terms.append(((s,s^x,phase%2),-1 if phase%4>=2 else 1))
    return terms
@cache
def coordinate(I,J,phase):
    # While D maps an input |s> into a signed |t>, D-dagger contributes
    # the transposed position with the same real sign.
    out=defaultdict(int)
    for s in STATES:
        t,sign=fermion(s,I,J)
        if not sign:continue
        require(t in B,"coordinate changes the promised spin sector")
        out[s,t,phase]+=(-sign if phase else sign)
        out[t,s,phase]+=sign
    return out
def score(record,settings,k,y):
    _,_,_,D,terms=record
    z=sum(1<<q for q,c in enumerate(settings[k]) if c=="Z")
    return Fraction(sum(c*(-1)**((x&y).bit_count()) for j,x,t,c in terms if j==k and y&z==t),D)

def ordered_key(I,J,phase):
    """Canonical key and sign for a possibly reversed ordering of fermion indices."""
    I=tuple(I);J=tuple(J);sign=1
    require(len(I)==len(J) and len(I) in (1,2) and all(0<=i<12 for i in I+J),"invalid orbital indices")
    if len(set(I))!=len(I) or len(set(J))!=len(J):return None,0
    if sum(i>=6 for i in I)!=sum(i>=6 for i in J):return None,0
    if I!=tuple(sorted(I)):I=I[::-1];sign=-sign
    if J!=tuple(sorted(J)):J=J[::-1];sign=-sign
    if I==J and phase:return None,0
    if I>J:
        I,J=J,I
        if phase:sign=-sign
    return (I,J,phase),sign

def trace_tests():
    """Check block traces and every spin-allowed one-body contraction as matrices."""
    for space,expected in ((list(combinations(range(6),2)),1),(list(combinations(range(6,12),2)),1),
                           ([(i,j) for i in range(6) for j in range(6,12)],4)):
        trace=defaultdict(int)
        for pair in space:
            for pos,n in coordinate(pair,pair,0).items():trace[pos]+=n
        require(all(trace[s,s,0]==2*expected for s in STATES),"block trace incorrect")
    for spin in (range(6),range(6,12)):
        for i,k in combinations_with_replacement(spin,2):
            for phase in ((0,1) if i!=k else (0,)):
                difference=defaultdict(int)
                for j in range(12):
                    key,sign=ordered_key((i,j),(k,j),phase)
                    if sign:
                        for pos,n in coordinate(*key).items():difference[pos]+=sign*n
                for pos,n in coordinate((i,),(k,),phase).items():difference[pos]-=3*n
                require(not any(difference.values()),"one-body contraction failed")
def check(file):
    data=json.loads(gzip.decompress(Path(file).read_bytes()));settings=data["settings"];recipes=data["recipes"]
    require(data["sector"]==[2,2] and len(set(settings))==len(settings) and all(len(b)==12 and set(b)<=set("XYZ") for b in settings),"settings or sector")
    spaces=[list(combinations(range(6),2)),list(combinations(range(6,12),2)),[(i,j) for i in range(6) for j in range(6,12)],[(i,) for i in range(6)],[(i,) for i in range(6,12)]]
    expected={(a,b,p) for group in spaces for a,b in combinations_with_replacement(group,2) for p in ((0,) if a==b else (0,1))}
    seen=set()
    for I,J,phase,D,terms in recipes:
        key=tuple(I),tuple(J),phase
        require(key in expected and key not in seen and type(D) is int and D>0,"invalid RDM coordinate")
        seen.add(key);actual=defaultdict(int)
        for idx,x,t,n in terms:
            require(type(idx) is int and 0<=idx<len(settings) and type(n) is int and n,"bad score row")
            for pos,sign in measurement(settings[idx],x,t):actual[pos]+=2*n*sign
        reference=coordinate(*key)
        for pos,weight in reference.items():actual[pos]-=D*weight
        require(not any(actual.values()),f"complex matrix mismatch for {key}")
    require(seen==expected and len(seen)==1818,"incomplete RDM")
    # Imaginary sign convention on a state with coefficient +i on |197>.
    # The unnormalized cross amplitude in the constructed Hermitian form is
    # +i/2 on |197><195| and -i/2 on |195><197|.
    c=coordinate((0,1),(0,2),1)
    require(c[195,197,1]==1 and c[197,195,1]==-1,"imaginary-sign control")
    c=coordinate((0,1),(3,5),1)
    require(c[195,232,1]==1 and c[232,195,1]==-1,"hidden imaginary coherence sign")
    small=json.loads((Path(__file__).resolve().parent.parent/"all-fillings/settings.json").read_bytes())
    for b in small:
        flip=[b[i] for i in range(12) if ((195^232)>>i)&1]
        require("Z" in flip or flip.count("Y")%2==0,"36-base control would see the hidden imaginary coherence")
    trace_tests()
    print(f"Verified {len(settings)} local bases on 225 determinants: 1,746 full complex two-body coordinate matrices and 72 one-body coordinate matrices.")
    return data
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("packet",type=Path,nargs="?",default=Path(__file__).with_name("rdm.json.gz"))
    p.add_argument("--shot",nargs=5,metavar=("I","J","REAL_OR_IMAG","SETTING","OUTCOME"),
        help="Example: --shot 0,1 3,5 imag 0 0x0; one-body indices are single integers")
    args=p.parse_args();data=check(args.packet)
    expected=json.loads(Path(__file__).with_name("settings.json").read_bytes())
    require(data["settings"]==expected,"basis list differs from settings.json")
    if args.shot:
        left,right,part,k,y=args.shot
        require(part in ("real","imag"),"part must be real or imag")
        key,sign=ordered_key(list(map(int,left.split(","))),list(map(int,right.split(","))),int(part=="imag"))
        k=int(k);y=int(y,0);require(0<=k<len(expected) and 0<=y<4096,"invalid setting or shot")
        if not sign:print(0)
        else:
            record=next(r for r in data["recipes"] if (tuple(r[0]),tuple(r[1]),r[2])==key)
            print(sign*score(record,expected,k,y))
