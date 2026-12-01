"""Prove the 1.61 mHa lower bound for nine settings from the archived LiH Hamiltonian."""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import product
import json
from math import lcm
from pathlib import Path
import runpy
import struct
from zipfile import ZipFile
import numpy as np

HERE = Path(__file__).resolve().parent
BASE_SHA = "5ed6991dd16415e26241db53aac341747a6b1944e2040d6effe767cd2fb8ea9a"
CERTIFICATE_SHA = "3bcbf057808a05d4d09d78c0e43dc39efda701b06163dde7ed17c31b3e081434"
THRESHOLD = Fraction(161, 100000)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def distance(target, vectors):
    if not vectors:
        return max(map(abs, target))
    if len(vectors) == 1:
        u = [a*b for a,b in zip(target,vectors[0])]
        return (max(u) - min(u)) / 2
    if len(vectors) == 2:
        a,b = vectors
        normal = [a[(i+1)%3]*b[(i+2)%3] - a[(i+2)%3]*b[(i+1)%3] for i in range(3)]
        return abs(sum(u*v for u,v in zip(normal,target))) / sum(map(abs,normal))
    # Any three distinct vectors in {(1, ±1, ±1)} are independent.
    return Fraction(0)


def orientation(entries, denominator, yy, zz):
    flips = (39,2496)
    orients = [sorted({min(b&x, (b&x)^x) for b in entries[x]}) for x in flips]
    require([len(v) for v in orients] == [3,3], "Wrong orientation spaces")
    target = [[Fraction(entries[39][a|orients[1][0]],denominator) for a in orients[0]],
              [Fraction(entries[2496][orients[0][0]|b],denominator) for b in orients[1]]]
    for i, a in enumerate(orients[0]):
        for j, b in enumerate(orients[1]):
            for u,v in product((a,a^39),(b,b^2496)):
                require(entries[39][u|v] == denominator*target[0][i] and
                        entries[2496][u|v] == denominator*target[1][j], "Spectator changes target")
    costs, pattern = [], []
    for k,x in enumerate(flips):
        char = {}
        for y in range(4096):
            if y&~x or y.bit_count()%2:
                continue
            d = [(-1)**((y&o).bit_count()%2) for o in orients[k]]
            char[y] = tuple(v*d[0] for v in d)
        directions = sorted(set(char.values()))
        require(directions == [(1,-1,-1),(1,-1,1),(1,1,-1),(1,1,1)], "Bad direction set")
        costs.append([distance(target[k], [v for i,v in enumerate(directions) if s>>i&1])
                      for s in range(16)])
        code = np.full(len(yy), 4, dtype=np.int8)
        for y,v in char.items():
            code[((zz&x)==0)&((yy&x)==y)] = directions.index(v)
        pattern.append(code)
    good = [(a,b) for a,b in product(range(16),repeat=2) if costs[0][a]+costs[1][b] < THRESHOLD]
    require(len(good) == 69, "Unexpected feasible orientation census")
    return good,pattern


def compare_settings(base, data):
    lower = runpy.run_path(str(base/"verify.py"))
    entries = lower["read_hamiltonian"]()
    coefficients = json.loads(gzip.decompress((base.parent/"universal/coefficients.json.gz").read_bytes()))
    den = lcm(*(Fraction(v).denominator for v in coefficients))
    archive = base/"certificate.zip"
    require(sha256(archive.read_bytes()).hexdigest() == BASE_SHA, "Wrong reference certificate")
    with ZipFile(archive) as z:
        tests = json.loads(z.read("contrasts.json"))
        raw = z.read("settings.bin")
        owners = np.frombuffer(z.read("dominating.bin"),dtype="<u4")
    m,n,blocks = struct.unpack_from("<III",raw)
    table = np.frombuffer(raw[12:],dtype=[("id","<u4"),("mask","<u8",(blocks,))])
    ids = table["id"].copy()
    require(len(owners) == 3**12 and len(ids)==len(set(map(int,ids)))==n and owners.max()<n,
            "Invalid reference dominance map")
    v = np.arange(3**12,dtype=np.int32)
    yy, zz = np.zeros_like(v), np.zeros_like(v)
    for i in range(12):
        digit = v%3; v //= 3
        yy |= (digit==1).astype(np.int32)<<i
        zz |= (digit==2).astype(np.int32)<<i
    parity = np.array([k.bit_count()%2 for k in range(4096)],dtype=np.int8)
    rows, needs = [], []
    def record(physical, need):
        reduced = physical[ids].astype(np.uint8)
        require(np.all(reduced[owners] >= physical),"Dominance fails on a physical basis")
        rows.append(reduced); needs.append(need)
    indices = data["contrast_indices"]
    require(len(indices)==len(set(indices))==851 and all(0<=i<len(tests) for i in indices),
            "Invalid contrast list")
    for ix in indices:
        x,ds = tests[ix]
        used = 0
        for d in ds:
            e = abs(d)
            require(e.bit_count()==2 and not (e&used) and (e<64 or not e&63)
                    and (x&e) in (0,e) and (d>0 or (x&e)==e), "Invalid exchange pair")
            used |= e
        block = entries[x]; found = False
        for state in block:
            if any((state&abs(d)).bit_count()!=1 for d in ds):
                continue
            terms = [(state,1)]
            for d in ds:
                terms += [(s^abs(d), w if d<0 else -w) for s,w in terms]
            pairing = abs(sum(block[s]*w for s,w in terms))
            if Fraction(pairing,den*len(terms)) >= THRESHOLD:
                found = True; break
        require(found,"Contrast margin smaller than claimed threshold")
        physical = ((zz&x)==0)&(parity[yy&x]==0)
        for d in ds:
            e = abs(d)
            physical &= ((parity[yy&e]==int(d>0)) if x&e else (zz&e)!=0)
        record(physical,1)
    good,(alpha,beta) = orientation(entries,den,yy,zz)
    for rule in data["direction_rules"]:
        d = rule["need"]
        require(type(d) is int and d>0,"Invalid direction demand")
        if rule["kind"] == "union":
            sa,sb = rule["masks"]
            require(all(max((a&~sa).bit_count(),(b&~sb).bit_count())>=d for a,b in good),
                    "Invalid union demand")
            a = np.array([int(i<4 and not sa>>i&1) for i in range(5)],np.uint8)
            b = np.array([int(i<4 and not sb>>i&1) for i in range(5)],np.uint8)
            physical = a[alpha]|b[beta]
        else:
            w = rule["weights"]
            require(rule["kind"]=="sum" and len(w)==8 and all(type(u) is int and 0<=u<64 for u in w),
                    "Invalid directional weights")
            require(all(sum(u for i,u in enumerate(w) if (a|(b<<4))>>i&1)>=d for a,b in good),
                    "Invalid summed direction demand")
            physical = np.array([*w[:4],0],np.uint8)[alpha] + np.array([*w[4:],0],np.uint8)[beta]
        record(physical,d)
    require(len(rows)==883,"Wrong requirement count")
    print("Checked 851 exact contrast margins, 69 feasible direction pairs, 32 integer direction "
          "requirements and dominance for all 531,441 settings.",flush=True)
    return np.array(rows),ids,np.array(needs,dtype=np.int64)


def verify_tree(data,A,ids,initial,slots=9,margin_text="1.61"):
    stats = Counter()
    def price(active, req, k, weights):
        require(len({i for i,w in weights})==len(weights) and
                all(type(i) is int and 0<=i<len(req) and req[i] and type(w) is int and w>0 for i,w in weights),
                "Invalid pricing weights")
        total = sum(int(req[i])*w for i,w in weights)
        require(0<total<2**48,"Unsafe pricing total")
        loads = np.zeros(len(active),dtype=np.int64)
        for i,w in weights:
            loads += A[i,active].astype(np.int64)*w
        cap = int(loads.max()); stats["prices"] += 1
        return total>k*cap,active[loads>=total-(k-1)*cap]
    def node(obj, active, req, k):
        stats["nodes"] += 1
        for weights in obj["prices"]:
            if not len(active):return
            solved,active = price(active,req,k,weights)
            if solved:return
        if not len(active):return
        if "missing" in obj:
            r=obj["missing"]; require(0<=r<len(req) and req[r] and not A[r,active].any(),"Invalid missing row")
            return
        r=obj["row"]; require(0<=r<len(req) and req[r],"Unnecessary branch")
        choices=active[A[r,active]!=0]
        if k==1:
            require(all(np.any(req>A[:,j]) for j in choices),"A singleton satisfies the requirements")
            return
        require(ids[choices].tolist()==[q for q,child in obj["children"]],"Incomplete branch")
        for j,(_,child) in zip(choices,obj["children"]):
            node(child,active,np.maximum(req-A[:,j],0),k-1)
            active=active[active!=j]
    root=data["root"]
    done,active=price(np.arange(len(ids)),initial,slots,root["weights"])
    require(not done and len(active),"Unexpected root closure")
    choices=active[A[root["row"],active]!=0]
    require(root["basis_choices"]==ids[choices].tolist() and
            set(data["branches"])=={str(i) for i in ids[choices]},"Incomplete root partition")
    for j in choices:
        node(data["branches"][str(ids[j])],active,np.maximum(initial-A[:,j],0),slots-1)
        active=active[active!=j]
    print(f"Excluded all {slots}-setting schedules below {margin_text} mHa: {len(choices)} root alternatives, "
          f"{stats['nodes']:,} proof nodes, {stats['prices']:,} integer pricings.")


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--reference",type=Path,help="Existing LiH energy/optimal-lower directory")
    args=ap.parse_args()
    base=args.reference
    if base is None:
        base=next((p/"optimal-lower" for p in HERE.parents if (p/"optimal-lower/certificate.zip").is_file()),None)
    require(base is not None,"Pass --reference PATH/TO/energy/optimal-lower")
    archive=HERE/"certificate.zip"
    require(sha256(archive.read_bytes()).hexdigest()==CERTIFICATE_SHA,"Wrong nine-setting proof")
    with ZipFile(archive) as z:
        data=json.loads(z.read("certificate.json"))
    require(Fraction(data["threshold_hartree"])==THRESHOLD,"Wrong bias threshold")
    verify_tree(data,*compare_settings(base,data))


if __name__=="__main__":main()
