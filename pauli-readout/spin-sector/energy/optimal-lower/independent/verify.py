"""Check Pauli transitions, orientation multiplicities, full setting domination and all ten-setting branches."""
import argparse
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
from itertools import combinations
import json
from math import lcm
from pathlib import Path
import struct
from zipfile import ZipFile

import numpy as np


BUNDLE = Path(__file__).resolve().parent.parent
SOURCE = "204345ef1549387b51675825541d565e740d210029f0ae105f84c5ce210138b7"


def bits(mask):
    while mask:
        first = mask & -mask
        yield first.bit_length() - 1
        mask ^= first


def read_source(path):
    if path:
        raw = path.read_bytes().replace(b"\r\n", b"\n")
    else:
        words = (BUNDLE.parents[2]/"inputs"/"LiHJW.txt").read_text().splitlines()
        values = json.loads(gzip.decompress((BUNDLE.parent/"universal"/"coefficients.json.gz").read_bytes()))
        raw = "".join(w+"\n"+c+"\n" for w,c in zip(words,values,strict=True)).encode("ascii")
    if hashlib.sha256(raw).hexdigest() != SOURCE:
        raise ValueError("Unexpected source Hamiltonian.")
    lines = raw.decode("ascii").splitlines()
    coefficients = list(map(Fraction,lines[1::2]))
    scale = lcm(*(v.denominator for v in coefficients))
    blocks = defaultdict(list)
    for w,c in zip(lines[::2],coefficients,strict=True):
        if len(w)!=12 or set(w)-set("IXYZ") or w.count("Y")%2:
            raise ValueError("Unexpected source word.")
        x = sum(1<<i for i,v in enumerate(w) if v in "XY")
        z = sum(1<<i for i,v in enumerate(w) if v in "YZ")
        blocks[x].append((z, int(scale*c)*((-1)**(w.count("Y")//2))))
    return blocks


def exact_rank(vectors):
    """Eliminate integer row vectors using exact rational pivots."""
    pivots = {}
    for vector in vectors:
        row = list(map(Fraction,vector))
        for k,base in sorted(pivots.items()):
            if row[k]:
                value = row[k]
                row = [a-value*b for a,b in zip(row,base,strict=True)]
        pivot = next((k for k,v in enumerate(row) if v),None)
        if pivot is not None:
            pivots[pivot] = [v/row[pivot] for v in row]
    return len(pivots)


def check_table(archive,blocks):
    contrasts = json.loads(archive.read("contrasts.json"))
    orientation = json.loads(archive.read("orientation.json"))
    table = archive.read("settings.bin")
    m,n,columns = struct.unpack_from("<III",table)
    assert len(contrasts)==1177 and len(orientation)==10 and m==1187 and n==1596 and columns==(m+63)//64
    rows = np.frombuffer(table[12:],dtype=[("id","<u4"),("mask","<u8",(columns,))])
    ids = rows["id"].astype(int)
    assert len(rows)==n and len(set(map(int,ids)))==n and np.all(ids < 3**12)
    A = np.unpackbits(rows["mask"].copy().view(np.uint8).reshape(n,-1),bitorder="little",axis=1)[:,:m].T.copy()
    owner = np.frombuffer(archive.read("dominating.bin"),dtype="<u4")
    assert len(owner)==3**12 and np.all(owner<n)
    axis = np.arange(3**12,dtype=np.int32)
    Y = np.zeros(len(axis),dtype=np.int32)
    Z = Y.copy()
    for i in range(12):
        digit = axis%3
        axis //= 3
        Y |= ((digit==1).astype(np.int32)<<i)
        Z |= ((digit==2).astype(np.int32)<<i)
    parity = np.array([c.bit_count()%2 for c in range(4096)],dtype=np.int8)
    states = {s for s in range(4096) if (s&63).bit_count()==(s>>6).bit_count()==2}

    def check_eligibility(i,good):
        assert np.array_equal(good[ids],A[i])
        assert np.all(A[i,owner[good]]), f"Unproved domination for requirement {i}"

    for i,(x,pairs) in enumerate(contrasts):
        used = 0
        good = ((Z&x)==0)&(parity[Y&x]==0)
        active = blocks[x]
        for signed in pairs:
            d=abs(signed)
            assert 0<d<4096 and d.bit_count()==2 and not (d&used)
            assert (d&63) in (0,d) and (d&x) in (0,d) and (signed>0 or d&x)
            used |= d
            # Alternating (positive d) or symmetric (negative d) sums on an
            # exchanged pair filter out source phases of the opposite parity.
            active = [(z,p) for z,p in active if (z&d).bit_count()%2==int(signed>0)]
            good &= (parity[Y&d]==int(signed>0)) if d&x else ((Z&d)!=0)
        for s in states:
            if s^x not in states or any((s&abs(d)).bit_count()!=1 for d in pairs):
                continue
            if sum((-p if (s&z).bit_count()%2 else p) for z,p in active):
                break
        else:
            raise ValueError("Source contrast vanishes.")
        check_eligibility(i,good)

    rhs = [1]*len(contrasts)
    for i,(x,eligible,spectator,demand) in enumerate(orientation,len(contrasts)):
        assert x in (39,2496) and not spectator and demand in (2,3)
        # Fix the spectators. The real transition vector is indexed by one
        # representative from each pair of complementary flipped occupations.
        outside = min(s & ~x for s in states if s^x in states)
        orientations = sorted(s&x for s in states if s & ~x==outside and s<(s^x) and s^x in states)
        assert len(orientations)==3 and len(set(orientations))==3
        target = [sum((-p if ((outside|q)&z).bit_count()%2 else p) for z,p in blocks[x]) for q in orientations]
        atoms = defaultdict(set)
        for y in range(4096):
            if y & ~x or y.bit_count()%2:
                continue
            vector = [(-1)**((q&y).bit_count()) for q in orientations]
            atoms[tuple(v*vector[0] for v in vector)].add(y)
        assert len(atoms)==4
        eligible = set(eligible)
        assert eligible <= set.union(*atoms.values()) and all(not (a&eligible) or a<=eligible for a in atoms.values())
        minimum = 5
        for k in range(5):
            for chosen in combinations(atoms,k):
                rank = exact_rank(chosen)
                if exact_rank([*chosen,target])==rank:
                    minimum = min(minimum,sum(bool(atoms[v]&eligible) for v in chosen))
        assert minimum==demand, "A smaller eligible set spans the actual Hamiltonian vector."
        good = ((Z&x)==0) & np.isin(Y&x,list(eligible))
        check_eligibility(i,good)
        rhs.append(demand)
    return A,ids,np.array(rhs,dtype=np.int64)

def check_multicover(A,ids,rhs,certificate):
    """Reconstruct every admissible branch, including repeated column choices."""
    m,n=A.shape
    nodes=0
    pricing_count=0

    @lru_cache(maxsize=512)
    def evaluate_weights(key):
        if len(key)!=len({i for i,_ in key}) or not all(
                type(i) is int and 0<=i<m and type(w) is int and w>0 for i,w in key):
            raise ValueError("Invalid integer pricing vector.")
        if sum(w for i,w in key)>2**55:
            raise ValueError("Pricing vector exceeds the checked integer range.")
        indices=np.array([i for i,_ in key],dtype=int)
        weights=np.array([w for _,w in key],dtype=np.int64)
        return weights@A[indices], indices, weights

    def admissible(weight_records,columns,residual,depth):
        nonlocal pricing_count
        pricing_count+=1
        values,ii,ww=evaluate_weights(tuple(map(tuple,weight_records)))
        values=values[columns]
        cap=int(max(values,default=0))
        required=int(ww@residual[ii])
        if required>depth*cap:
            return None
        return columns[values>=required-(depth-1)*cap]

    def check_node(record,available,residual,depth):
        nonlocal nodes
        nodes+=1
        assert depth>=1 and np.any(residual>0) and np.all(residual>=0)
        for weights in record["prices"]:
            if not len(available):
                return
            available=admissible(weights,available,residual,depth)
            if available is None or not len(available):
                return
        if "missing" in record:
            row=record["missing"]
            assert 0<=row<m and residual[row]>0 and not np.any(A[row,available])
            return
        row=record["row"]
        assert 0<=row<m and residual[row]>0
        choices=available[A[row,available]!=0]
        if depth==1:
            assert not any(np.all(A[:,j]>=residual) for j in choices)
            return
        children=record["children"]
        assert [int(ids[q]) for q in choices]==[cid for cid,_ in children]
        remaining=available
        for j,(_,child) in zip(choices,children,strict=True):
            next_residual=np.maximum(residual-A[:,j],0)
            assert next_residual.any()
            check_node(child,remaining,next_residual,depth-1)
            # A multiset with several eligible first choices belongs to its
            # earliest possible child. Repetition of choice j in that child
            # is allowed: dominance can map different settings to one column.
            remaining=remaining[remaining!=j]

    root=certificate["root"]
    choices=admissible(root["weights"],np.arange(n),rhs,10)
    assert choices is not None and 0<=root["row"]<m and rhs[root["row"]]>0
    branches=choices[A[root["row"],choices]!=0]
    assert ids[branches].tolist()==root["basis_choices"]
    proof=certificate["branches"]
    assert {str(k) for k in root["basis_choices"]}==set(proof)
    remaining=choices
    for j in branches:
        check_node(proof[str(ids[j])],remaining,np.maximum(rhs-A[:,j],0),9)
        remaining=remaining[remaining!=j]
    print(f"{len(branches)} root choices, {nodes} nodes and {pricing_count} exact integer pricings. "
          "Ten settings cannot reconstruct this Hamiltonian.")


def main():
    if not __debug__:
        raise SystemExit("Run regular Python with assertions enabled.")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,help="Optional original coefficient-bearing LiHJW.txt.")
    parser.add_argument("--certificate",type=Path,default=BUNDLE/"certificate.zip")
    args=parser.parse_args()
    with ZipFile(args.certificate) as archive:
        A,ids,rhs=check_table(archive,read_source(args.source))
        proof=json.loads(archive.read("proof.json"))
    print(f"{len(rhs)} source conditions, all {3**12} settings and {len(ids)} dominating columns accepted.")
    check_multicover(A,ids,rhs,proof)


if __name__ == "__main__":
    main()
