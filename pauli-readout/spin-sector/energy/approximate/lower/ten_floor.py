"""Offline integer certificate for the smaller error floor over all ten-setting schedules."""
from fractions import Fraction
from hashlib import sha256
from math import lcm
from pathlib import Path
from zipfile import ZipFile
import gzip
import json
import runpy
import struct
import numpy as np
from verify import BASE_SHA, distance, require, verify_tree

HERE = Path(__file__).resolve().parent
THRESHOLD = Fraction(32164875763161067,50000000000000000000)
PACKET_SHA = "df938a7d534d323114ec9337ac46d997af5d43bafa2906397dec878e48aaaa6c"


def main():
    base = next(p/"optimal-lower" for p in HERE.parents if (p/"optimal-lower/certificate.zip").is_file())
    H = runpy.run_path(str(base/"verify.py"))["read_hamiltonian"]()
    coeff = json.loads(gzip.decompress((base.parent/"universal/coefficients.json.gz").read_bytes()))
    den = lcm(*(Fraction(v).denominator for v in coeff))
    ref = base/"certificate.zip"; packet = HERE/"ten-floor.zip"
    require(sha256(ref.read_bytes()).hexdigest()==BASE_SHA and
            sha256(packet.read_bytes()).hexdigest()==PACKET_SHA,"Wrong proof packet")
    with ZipFile(ref) as z:
        tests=json.loads(z.read("contrasts.json"));ranks=json.loads(z.read("orientation.json"))
        raw=z.read("settings.bin");m,n,b=struct.unpack_from("<III",raw)
        table=np.frombuffer(raw[12:],dtype=[("id","<u4"),("mask","<u8",(b,))])
        old=table["id"].copy();owners=np.frombuffer(z.read("dominating.bin"),dtype="<u4")
    with ZipFile(packet) as z:
        data=json.loads(z.read("certificate.json"))
    require(Fraction(data["threshold_hartree"])==THRESHOLD,"Wrong bias floor")
    indices=data["indices"];ids=np.array(data["retained"],dtype=np.int64)
    require(len(indices)==len(set(indices))==1043 and all(0<=i<m for i in indices),"Invalid tests")
    require(len(ids)==len(set(map(int,ids)))==1580 and set(map(int,ids))<=set(map(int,old)),
            "Invalid retained setting IDs")
    code=np.arange(3**12,dtype=np.int32);yy=np.zeros_like(code);zz=np.zeros_like(code)
    for i in range(12):
        a=code%3;code//=3;yy|=(a==1).astype(np.int32)<<i;zz|=(a==2).astype(np.int32)<<i
    parity=np.array([k.bit_count()%2 for k in range(4096)],dtype=np.uint8)
    phys_reduced=[];phys_old=[];needs=[]
    for j in indices:
        if j<len(tests):
            x,ds=tests[j];block=H[x]
            require(all(abs(d).bit_count()==2 and (x&abs(d)) in (0,abs(d)) and
                        (d>0 or (x&abs(d))==abs(d)) for d in ds),"Invalid exchange pairs")
            passed=False
            for s in block:
                if any((s&abs(d)).bit_count()!=1 for d in ds):continue
                terms=[(s,1)]
                for d in ds:terms += [(v^abs(d), w if d<0 else -w) for v,w in terms]
                if Fraction(abs(sum(w*block[v] for v,w in terms)),len(terms)*den)>=THRESHOLD:
                    passed=True;break
            require(passed,"Transition margin below threshold")
            row=((x&zz)==0)&(parity[yy&x]==0)
            for d in ds:
                e=abs(d);row &= ((parity[yy&e]==int(d>0)) if e&x else ((zz&e)!=0))
            need=1
        else:
            x,eligible,ds,need=ranks[j-len(tests)];require(not ds,"Unexpected spectator constraint")
            block=H[x];o=sorted({min(s&x,(s&x)^x) for s in block})
            spectator=min(s&~x for s in block)
            h=[Fraction(block[spectator|i],den) for i in o]
            require(len(o)==3 and all(block[spectator|i]==block[spectator|(i^x)] for i in o),
                    "Invalid three-coordinate block")
            def direction(y):
                v=[(-1)**((y&i).bit_count()%2) for i in o]
                return tuple(q*v[0] for q in v)
            all_y=[u for u in range(4096) if not u&~x and u.bit_count()%2==0]
            dirs=sorted(set(map(direction,all_y)));good=set(map(direction,eligible))
            require(len(dirs)==4 and set(eligible)=={u for u in all_y if direction(u) in good},
                    "Direction incidence mismatch")
            for k in range(16):
                selected=[d for i,d in enumerate(dirs) if k>>i&1]
                if sum(d in good for d in selected)<need:
                    require(distance(h,selected)>=THRESHOLD,"Orientation margin below threshold")
            row=((zz&x)==0)&np.isin(yy&x,eligible)
        require(np.all(row[old][owners[row]]),"Physical setting lacks a dominator")
        phys_old.append(row[old]);phys_reduced.append(row[ids]);needs.append(need)
    A=np.array(phys_reduced,dtype=np.uint8);C=np.array(phys_old,dtype=np.uint8)
    reduced=[int.from_bytes(v,"little") for v in np.packbits(A.T,axis=1,bitorder="little")]
    for bits in np.packbits(C.T,axis=1,bitorder="little"):
        v=int.from_bytes(bits,"little")
        require(any((r&v)==v for r in reduced),"A discarded pattern lacks a retained dominator")
    print("Validated the 1,043 required margins and coverage of all 531,441 settings.",flush=True)
    verify_tree(data,A,ids,np.array(needs,dtype=np.int64),slots=10,margin_text="0.64329751526322134")


if __name__=="__main__":main()
