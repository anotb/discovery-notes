"""Verify the unrestricted water certificate, including the native prefix replay."""
import argparse
from array import array
from collections import Counter
import gzip
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from math import factorial
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tempfile

HERE=Path(__file__).resolve().parent
HASH="5032d95a7264f73a2ddb24c22f7a422a0fe76e08172c277c00a612d8e9a535f5"
RAW_TREE="55dc9ad24b5bcae0a8f197605d8480c9e77595e832c9551f9f1cb525e329b9d3"
LABELS=tuple(range(14))
BLOCKS=((0,1,4),(5,6),(7,8,11),(12,13))
BLOCK_ID={v:i for i,b in enumerate(BLOCKS) for v in b}

def require(test,reason):
    if not test:raise ValueError(reason)

def masks(word):
    return (sum(1<<i for i,c in enumerate(word) if c in "XY"),
            sum(1<<i for i,c in enumerate(word) if c in "YZ"))

def adjacent(words,perm):
    require(tuple(sorted(perm))==LABELS,"invalid ordering")
    terms=list(words);order=list(LABELS)
    for j,old in enumerate(perm):
        k=order.index(old)
        while k>j:
            a,b=1<<(k-1),1<<k;out=[]
            for x,z in terms:
                z^=((x&a)<<1)|((x&b)>>1)
                if bool(a&x)!=bool(b&x):x^=a|b
                if bool(a&z)!=bool(b&z):z^=a|b
                out.append((x,z))
            terms=out
            order[k],order[k-1]=order[k-1],order[k];k-=1
    return terms

def group(support):
    gens=[]
    for block in BLOCKS:
        for i,j in zip(block,block[1:]):
            g=list(LABELS);g[i],g[j]=g[j],g[i];gens.append(tuple(g))
    gens.append(tuple((i+7)%14 for i in LABELS))
    for g in gens:require(set(adjacent(support,g))==set(support),"source automorphism failed")
    elements={LABELS};queue=[LABELS]
    while queue:
        v=queue.pop()
        for g in gens:
            h=tuple(g[i] for i in v)
            if h not in elements:elements.add(h);queue.append(h)
    require(len(elements)==288,"wrong generated support subgroup")

def canonical(order):
    if order[0]>=7:order=tuple((v+7)%14 for v in order)
    seen=[0]*4;out=[]
    for v in order:
        k=BLOCK_ID.get(v)
        if k is not None:
            v=BLOCKS[k][seen[k]];seen[k]+=1
        out.append(v)
    return tuple(out)

def switch_rows(support):
    basis=(127,16256,1032)
    for x,z in support:
        require(all((b&x).bit_count()%2==0 for b in basis),"parity vector fails on an input word")
    pairs=list(combinations_with_replacement(range(3),2));choices=[]
    for code in range(64):
        rows=[]
        for i in LABELS:
            row=0
            for k,(j,l) in enumerate(pairs):
                if code>>k&1:
                    if basis[j]>>i&1:row^=basis[l]
                    if j!=l and basis[l]>>i&1:row^=basis[j]
            rows.append(row&~(1<<i))
        choices.append(rows)
    return choices

def switch(p,mask):
    before=0;changed=[0]*14
    for i in p:
        changed[i]=before^mask[i];before|=1<<i
    q=sorted(LABELS,key=lambda i:changed[i].bit_count());before=0
    for i in q:
        require(changed[i]==before,"saved parity switch does not define a total order")
        before|=1<<i
    return canonical(q)

def verify_cap(words,weights,cap):
    require(all(type(w) is int and w>0 for w in weights),"invalid dual weight")
    require(sum(weights)>321*cap,"terminal witness falls short of 322")
    if cap==1:
        require(len(words)==322 and all(w==1 for w in weights),"invalid unit witness")
        for i,(x,z) in enumerate(words):
            require(all((x&b)^(a&z) for a,b in words[:i]),"compatible pair in unit witness")
        return
    # Price every one of 3^14 full measurement settings by exact integer addition.
    # The base-three digit for each site is 0=X, 1=Y, 2=Z.
    require(cap>0 and sum(weights)<1<<64,"invalid weight capacity")
    prices=array("Q",[0])*(3**14)
    for (x,z),weight in zip(words,weights):
        base=0;free=[]
        for i in LABELS:
            a=(x>>i)&1;b=(z>>i)&1;factor=3**i
            if a or b:base+=(1 if a and b else 0 if a else 2)*factor
            else:free.append(factor)
        positions=[base]
        for factor in free:
            positions=positions+[v+factor for v in positions]+[v+2*factor for v in positions]
        for pos in positions:prices[pos]+=weight
    require(max(prices)<=cap,"a measurement setting exceeds the saved dual cap")

def auxiliary(directory,data_root,opened):
    source=data_root/"inputs/H2OJW.txt"
    lines=source.read_text(encoding="ascii").splitlines()
    require(sha256(("\n".join(lines)+"\n").encode("ascii")).hexdigest()==HASH,"wrong ordered support")
    require(len(lines)==len(set(lines))==1858 and lines.count("I"*14)==1,"wrong input cardinality")
    support=list(map(masks,sorted(lines)))
    group(support)
    source_words=[w for w in support if w!=(0,0)]
    require(Counter(x.bit_count() for x,z in support)=={0:106,2:672,4:1080},"wrong flip support")
    settings=json.loads((data_root/"water-order/settings.json").read_bytes())
    spatial=settings["spatial_order"];order=spatial+[i+7 for i in spatial]
    bases=settings["bases"]
    require(len(bases)==len(set(bases))==322 and all(len(s)==14 and set(s)<=set("XYZ") for s in bases),
            "invalid 322-setting construction")
    bases=list(map(masks,bases))
    for x,z in adjacent(source_words,order):
        require(any(not ((x&b)^(a&z)) for a,b in bases),"uncovered term in winning ordering")
    terms=json.loads(gzip.decompress((directory/"terminal.json.gz").read_bytes()))
    finals=[]
    for order,cap,record in terms:
        order=tuple(order)
        require(type(cap) is int and cap>=1 and canonical(order)==order,"bad terminal representative")
        if cap==1:indices=record;weights=[1]*len(record)
        else:indices=[j for j,w in record];weights=[w for j,w in record]
        require(len(indices)==len(set(indices)) and all(type(i) is int and 0<=i<len(source_words) for i in indices),
                "bad terminal indices")
        verify_cap(adjacent([source_words[i] for i in indices],order),weights,cap)
        finals.append(order)
    require(len(finals)==len(set(finals))==267,"terminal coverage")
    residual=[tuple(map(int,line.split())) for line in opened.read_text().splitlines()]
    require(len(residual)==len(set(residual))==9767 and all(canonical(p)==p for p in residual),"bad residual file")
    open_set=set(residual);bridges=gzip.decompress((directory/"transport.bin.gz").read_bytes())
    require(len(bridges)==3*len(residual),"wrong number of transport witnesses")
    choices=switch_rows(support);rescued=0;used=set()
    for p,(code,rep) in zip(sorted(residual),struct.iter_unpack("<BH",bridges)):
        require(code<64,"invalid parity switch")
        q=switch(p,choices[code])
        if rep==65535:
            require(q not in open_set,"transport target still open")
            rescued+=1
        else:
            require(rep<len(finals) and q==finals[rep],"wrong terminal target")
            used.add(rep)
    require(rescued==7751 and len(used)==len(finals),"incorrect parity coverage")
    unit=sum(r[1]==1 for r in terms)
    print(f"Verified {unit} terminal cliques and {len(finals)-unit} integer weight certificates.")
    print(f"Verified every transport from {len(residual):,} residual orderings and the 322-setting cover.")

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--replay",type=Path,help="Path to a precompiled copy of replay.cpp")
    ap.add_argument("--threads",type=int,default=2)
    args=ap.parse_args()
    require(1<=args.threads<=32,"invalid thread count")
    data=HERE.parent.parent
    with tempfile.TemporaryDirectory() as name:
        tmp=Path(name);exe=args.replay
        if exe is None:
            exe=tmp/("replay.exe" if sys.platform=="win32" else "replay")
            compiler=next((shutil.which(c) for c in ("c++","g++","clang++") if shutil.which(c)),None)
            if compiler:
                subprocess.run([compiler,"-std=c++17","-O3","-pthread",str(HERE/"replay.cpp"),"-o",str(exe)],check=True)
            elif shutil.which("cl"):
                subprocess.run(["cl","/nologo","/std:c++17","/O2","/EHsc",str(HERE/"replay.cpp"),f"/Fe:{exe}"],cwd=tmp,check=True)
            else:raise RuntimeError("Put a C++17 compiler on PATH or supply --replay PATH")
        raw=gzip.decompress((HERE/"transcript.bin.gz").read_bytes())
        require(sha256(raw).hexdigest()==RAW_TREE,"unexpected prefix transcript")
        transcript=tmp/"tree.bin";transcript.write_bytes(raw);residual=tmp/"open.txt"
        subprocess.run([str(exe.resolve()),str(data/"inputs/H2OJW.txt"),str(transcript),str(residual),str(args.threads)],check=True)
        auxiliary(HERE,data,residual)
    print(f"Global minimum over all {factorial(14):,} water orbital orderings = 322.")
if __name__=="__main__":main()
