"""Independently enumerate label- and order-reversal classes of Bravyi LiH orbital orders."""
from collections import Counter, deque
from itertools import combinations,permutations
from math import factorial
from occupation import conjugate

# 0 and 1 denote the two independent sets of four interchangeable modes.
# 2,3 and 4,5 are the exceptional up/down spin pairs.
UP=bytes.maketrans(bytes(range(6)),bytes((1,0,4,5,2,3)))
PAIR=bytes.maketrans(bytes(range(6)),bytes((0,1,3,2,5,4)))
IDENTITY=tuple(range(12))


def canon_symbols(row):
    # Orient the regular spin classes so the first regular member gets label 0.
    if next(x for x in row if x<2):
        row=row.translate(UP)
    # Orient the simultaneous exceptional pair swap by its first exceptional member.
    if next(x for x in row if x>=2)&1:
        row=row.translate(PAIR)
    return row


def expected_keys():
    whole=set(range(12))
    # For each ordinary up/down position set, assign the four exceptional labels.
    # Spin is chosen by earliest regular site and pair orientation by earliest exceptional site.
    keys=set()
    stats=Counter()
    for aset in combinations(range(12),4):
        remaining=whole-set(aset)
        for bset in combinations(sorted(remaining),4):
            if aset[0]>bset[0]:continue
            special=sorted(remaining-set(bset))
            row=bytearray(12)
            for b in bset: row[b]=1
            for perm in permutations(range(2,6)):
                if perm[0]&1:continue
                for pos,value in zip(special,perm):row[pos]=value
                normal=bytes(row)
                backwards=canon_symbols(normal[::-1])
                stats["label_orbits"]+=1
                if normal==backwards:stats["self_reverse"]+=1
                if normal<=backwards:keys.add(normal)
    return keys,stats


def trans(*cycles):
    p=list(IDENTITY)
    for a,b in cycles:p[a],p[b]=p[b],p[a]
    return tuple(p)


def action_on_source(words):
    terms=set(words)
    generators=[trans((a,b)) for a,b in [(0,1),(1,2),(2,5),(6,7),(7,8),(8,11)]]
    generators+=[trans((3,4),(9,10)),trans(*[(i,i+6) for i in range(6)])]
    for p in generators:
        if {conjugate(w,p)[1] for w in terms}!=terms:
            raise ValueError("proposed stabilizer generator changes the support")
    rev=tuple(reversed(IDENTITY))
    xy=str.maketrans("XY","YX")
    for w in terms:
        if (w.count("X")+w.count("Y"))%2 or conjugate(w,rev)[1]!=w.translate(xy)[::-1]:
            raise ValueError("source term violates the reversal identity")
    group={IDENTITY}; pending=deque([IDENTITY])
    while pending:
        g=pending.pop()
        for h in generators:
            v=tuple(g[h[i]] for i in range(12))
            if v not in group:
                group.add(v);pending.append(v)
    perfect=[g for g in group if all(g[j]!=j and g[g[j]]==j for j in range(12))]
    fixed=len(perfect)*2**6*factorial(6)//len(group)
    return dict(generators=len(generators), verified_terms_per_generator=len(terms),
                group_order=len(group),fixed_point_free_involutions=len(perfect),
                fixed_no_spin_exchange=sum(g[0] in (0,1,2,5) for g in perfect),
                burnside_label_orbits=factorial(12)//len(group),burnside_self_reverse=fixed,
                burnside_orbits=(factorial(12)//len(group)+fixed)//2)
