"""Check signed-cube functionals against the exact archived LiH matrix."""
from fractions import Fraction
from itertools import combinations
from math import lcm
from collections import defaultdict
from hashlib import sha256
import gzip
import struct
from pathlib import Path
import json
import numpy as np
HERE=Path(__file__).resolve().parent

def mask(w,letters):return sum(1<<i for i,a in enumerate(w) if a in letters)
class Hamiltonian:
    def __init__(self):
        words=(HERE.parents[2]/"inputs/LiHJW.txt").read_text(encoding="ascii").splitlines()
        coeff=json.loads(gzip.decompress((HERE.parent/"universal/coefficients.json.gz").read_bytes()))
        if len(words)!=len(coeff):raise ValueError("mismatched source files")
        raw=[a for pair in zip(words,coeff) for a in pair]
        if sha256(("\n".join(raw)+"\n").encode()).hexdigest()!="204345ef1549387b51675825541d565e740d210029f0ae105f84c5ce210138b7":raise ValueError("original Hamiltonian checksum")
        one=[sum(1<<i for i in c) for c in combinations(range(6),2)]
        self.states=sorted(a|(b<<6) for a in one for b in one);state_set=set(self.states)
        terms=defaultdict(list);scale=lcm(*(Fraction(c).denominator for c in raw[1::2]))
        for word,num in zip(raw[::2],raw[1::2]):
            x=mask(word,"XY");z=mask(word,"YZ");yn=(x&z).bit_count()
            if yn%2:raise ValueError("unexpected imaginary coefficient")
            w=int(Fraction(num)*scale)*(-1 if yn%4==2 else 1);terms[x].append((z,w))
        self.delta={}
        for x,terms_x in terms.items():
            self.delta[x]={b:sum(weight*(-1 if (b&z).bit_count()%2 else 1) for z,weight in terms_x)
                           for b in self.states if b^x in state_set}
    def witness(self,x,pairs):
        used=0
        for entry in pairs:
            d=abs(entry)
            assert d.bit_count()==2 and not d&used and (d&x) in (0,d)
            assert entry>0 or (d&x)==d
            assert d<64 or d&63==0
            used|=d
        H=self.delta[x]
        for state in H:
            if any((abs(d)&state).bit_count()!=1 for d in pairs):continue
            signed=[(state,1)]
            for d in pairs:signed+= [(b^abs(d),-w if d>0 else w) for b,w in signed]
            pairing=sum(H[b]*w for b,w in signed)
            if pairing:return state,pairing
        raise ValueError(("functional annihilates energy",x,pairs))
def palette():
    codes=np.arange(3**12,dtype=np.int32);yy=np.zeros_like(codes);zz=np.zeros_like(codes)
    for i in range(12):
        digit=codes%3;codes//=3;yy|=(digit==1).astype(np.int32)<<i;zz|=(digit==2).astype(np.int32)<<i
    parity=np.array([v.bit_count()%2 for v in range(4096)],dtype=np.uint8)
    return yy,zz,parity
def hit(x,ds,yy,zz,parity):
    good=((zz&x)==0)&(parity[yy&x]==0)
    for d in ds:
        e=abs(d)
        good&=((parity[yy&e]==int(d>0)) if x&e else (zz&e)!=0)
    return good

def require(v,msg):
    if not v:raise ValueError(msg)
def table():
    raw=gzip.decompress((HERE/"settings.bin.gz").read_bytes());m,n,b=struct.unpack_from("<3I",raw)
    rows=np.frombuffer(raw[12:],dtype=[("id","<u4"),("mask","<u8",(b,))])
    ids=rows["id"].copy();A=np.unpackbits(rows["mask"].copy().view(np.uint8).reshape(n,-1),axis=1,bitorder="little")[:,:m].T.copy()
    owners=np.frombuffer(gzip.decompress((HERE/"dominating.bin.gz").read_bytes()),dtype="<u4")
    require(len(ids)==len(set(map(int,ids)))==n and len(owners)==3**12 and owners.max()<n,"table dimensions")
    bank=[list(map(int,l.split())) for l in gzip.decompress((HERE/"functionals.txt.gz").read_bytes()).decode().splitlines()]
    require(len(bank)==m,"contrast count")
    H=Hamiltonian();yy,zz,parity=palette()
    for i,(x,*ds) in enumerate(bank):
        H.witness(x,ds)
        good=hit(x,ds,yy,zz,parity)
        require(np.array_equal(good[ids],A[i]),"wrong retained eligibility")
        require(np.all(A[i,owners[good]]),"unproved dominance")
    print("Verified",m,"nonzero exact H pairings and all",len(yy),"settings against",n,"retained hit patterns.",flush=True)
    return A,ids
def proof(packet,A,ids):
    target=packet["target"]
    directory=HERE/f"bound-{target}"
    root=packet["root"];which={int(x):i for i,x in enumerate(ids)}
    nodes=0;pricings=0
    def price(active,req,k,W):
        nonlocal pricings
        pricings+=1;total=sum(w for i,w in W)
        require(0<total<2**52 and len({i for i,w in W})==len(W),"invalid weight list")
        require(all(type(w)==int and w>0 and 0<=i<len(req) and req[i] for i,w in W),"invalid weight support")
        vals=np.zeros(len(active),dtype=np.int64)
        for i,w in W:vals+=w*A[i,active].astype(np.int64)
        cap=int(vals.max())
        return total>k*cap,active[vals>=total-(k-1)*cap]
    def visit(obj,active,req,k):
        nonlocal nodes
        nodes+=1
        for W in obj["prices"]:
            if not len(active):return
            ok,active=price(active,req,k,W)
            if ok:return
        if not len(active):return
        if "missing" in obj:
            r=obj["missing"];require(req[r] and not A[r,active].any(),"incorrect empty constraint");return
        r=obj["row"];require(req[r],"branch on satisfied contrast")
        options=active[A[r,active]!=0]
        if k==1:
            require(all(not A[req,j].all() for j in options),"feasible singleton overlooked");return
        children=obj["children"]
        require(set(map(int,ids[options]))=={a for a,c in children},"missing branch")
        for a,c in children:visit(c,active,req&(A[:,which[a]]==0),k-1)
    k=target-1;req=np.ones(A.shape[0],dtype=bool)
    done,active=price(np.arange(len(ids)),req,k,root["weights"]);require(not done,"unexpected immediate proof")
    r=root["row"];options=active[A[r,active]!=0]
    require(set(map(int,ids[options]))==set(root["basis_choices"]),"incomplete root enumeration")
    for j in options:
        obj=packet["branches"][str(ids[j])]
        visit(obj,active,req&(A[:,j]==0),k-1)
    print("Energy lower bound",target,"from",len(options),"root cases,",nodes,"nodes and",pricings,"integer pricings.")
if __name__=="__main__":
    if not __debug__:raise RuntimeError("Run without -O so that physical input checks remain active")
    proof(json.loads(gzip.decompress((HERE/"proof.json.gz").read_bytes())),*table())
