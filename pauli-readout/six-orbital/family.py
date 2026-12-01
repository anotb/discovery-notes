"""Exact occupation-basis operator columns for unrestricted real spin-free one- and two-electron integrals."""
from collections import defaultdict
from itertools import combinations_with_replacement
import os
import numpy as np

FILL=int(os.environ.get("GENERIC_SPIN_FILL","2"))
STATES=[s for s in range(4096) if (s&63).bit_count()==(s>>6).bit_count()==FILL]
LOOK=set(STATES)
PAIRS=list(combinations_with_replacement(range(6),2))
PARAMETERS=[("h",p,q) for p,q in PAIRS]+[("v",p,q,r,s) for (p,q),(r,s) in combinations_with_replacement(PAIRS,2)]

def fermion(state,ops):
    sign=1
    for create,index in ops:
        bit=1<<index
        if bool(state&bit)==create:return None,0
        if (state&(bit-1)).bit_count()%2:sign=-sign
        state^=bit
    return state,sign

def actions(param):
    if param[0]=="h":
        p,q=param[1:]
        return [(2,((False,b+spin),(True,a+spin))) for a,b in {(p,q),(q,p)} for spin in (0,6)]
    p,q,r,s=param[1:]
    orbit={(a,b,c,d) for pair1,pair2 in [((p,q),(r,s)),((r,s),(p,q))]
           for a,b in (pair1,pair1[::-1]) for c,d in (pair2,pair2[::-1])}
    return [(1,((False,b+u),(False,d+v),(True,c+v),(True,a+u)))
            for a,b,c,d in orbit for u in (0,6) for v in (0,6)]

def blocks():
    # Columns are 2*H for a unit integral so that all entries are integers,
    # including the usual one-half in front of the two-electron sum.
    data=defaultdict(lambda:defaultdict(lambda:defaultdict(int)))
    for j,key in enumerate(PARAMETERS):
        raw=defaultdict(int)
        elements=actions(key)
        for s in STATES:
            for mult,ops in elements:
                t,sign=fermion(s,ops)
                if sign:raw[s,t]+=mult*sign
        assert all(t in LOOK and c==raw[t,s] for (s,t),c in list(raw.items()))
        for (s,t),c in raw.items():
            if c and s<=t:data[s^t][j][s]=c
    result={}
    for x,cols in sorted(data.items()):
        jj=sorted(cols)
        rows=[s for s in STATES if (s^x) in LOOK and s<=(s^x)]
        H=np.array([[cols[j].get(s,0) for j in jj] for s in rows],dtype=np.int64)
        result[x]=(rows,jj,H)
    return result
