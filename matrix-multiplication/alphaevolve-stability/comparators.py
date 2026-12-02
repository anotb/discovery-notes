"""Audit prior rational score, source programs and the construction's arithmetic cost."""
from collections import Counter
from fractions import Fraction
from math import isqrt, lcm
import ast
import json
import numpy as np
from formulas import construction, source, fetch, HERE, CACHE

def verify_chen():
    data=json.loads((CACHE/"chen.json").read_text())
    mats=[np.array([Fraction(x) for term in data[k] for row in term for x in row],
                   dtype=object).reshape(48,16) for k in ("u","v","w")]
    denominators=[lcm(*(v.denominator for v in m.flat)) for m in mats]
    A,B,C=[np.array([int(x*d) for x in m.flat],dtype=object).reshape(48,16)
           for m,d in zip(mats,denominators)]
    pairs=(A[:,:,None]*B[:,None,:]).reshape(48,256)
    tensor=(pairs.T@C).reshape(16,16,16)
    expected=np.zeros((16,16,16),dtype=object)
    for i,j,k in np.ndindex(4,4,4):
        expected[4*i+j,4*j+k,4*i+k]=denominators[0]*denominators[1]*denominators[2]
    assert np.array_equal(tensor,expected)
    lo=[]
    for U,V,W in (mats,mats[1:]+mats[:1],mats[2:]+mats[:2]):
        products=(U*U).sum(1)*(V*V).sum(1)
        sq=W*W*products[:,None]
        scale=2**44
        lower=np.array([isqrt((v.numerator*scale**2)//v.denominator) for v in sq.flat],dtype=object).reshape(48,16).sum(0)
        lo.append((max(lower)/scale,sum(lower)/(16*scale)))
    print("Chen26 (maximum, mean) by cyclic role:",lo)
    assert min(v for _,v in lo)>20

def upstream_cost(label,width):
    nodes={f"i{k}":row for k,row in enumerate(np.eye(width))}
    counts=Counter()
    def walk(expr):
        if isinstance(expr,ast.Name):return nodes[expr.id]
        if isinstance(expr,ast.Constant):return expr.value
        if isinstance(expr,ast.UnaryOp) and isinstance(expr.op,ast.USub):return -walk(expr.operand)
        assert isinstance(expr,ast.BinOp)
        a,b=walk(expr.left),walk(expr.right)
        counts[type(expr.op).__name__]+=1
        if isinstance(expr.op,ast.Add):return a+b
        if isinstance(expr.op,ast.Sub):return a-b
        if isinstance(expr.op,ast.Mult) and (np.isscalar(a) or np.isscalar(b)):return a*b
        if isinstance(expr.op,ast.Div) and np.isscalar(b):return a/b
        raise ValueError(expr)
    fn=CACHE/f"4x4x4_48_accurate_{label}.slp"
    for line in fn.read_text().splitlines():
        if line.strip():
            name,rhs=line.strip().rstrip(";").split(":=")
            nodes[name]=walk(ast.parse(rhs,mode="eval").body)
    rows=np.vstack([nodes[f"o{i}"] for i in range(16 if label=="P" else 48)])
    return counts,rows

def main():
    fetch();verify_chen();dps=source("accurate");counts=Counter()
    for label,width,mat in zip("LRP",(16,16,48),dps):
        c,array=upstream_cost(label,width)
        target=mat.reshape(48,16)
        assert np.array_equal(array,target.T if label=="P" else target)
        counts.update(c)
    cost=sum(counts.values());assert cost==284
    # R,S each have two signs per row and column, hence one addition per output entry.
    routing=json.loads((HERE/"schedule.json").read_text())
    for key in ("R","S"):
        m=np.array(routing[key]);assert np.all(np.isin(m,[-1,0,1]))
        assert np.all(abs(m).sum(0)==2) and np.all(abs(m).sum(1)==2)
        assert np.array_equal(m @ m.T,2*np.eye(4,dtype=int))
    # Four 4x4 butterfly transformations and scaling of the output by 1/4.
    print("Parent SLP:",counts,"total",cost,"transformed SLP upper bound",cost+4*16+16)
    root,states,_,_=construction()
    for tag,mats in [("DPS26",dps),("outer",root),("inner",states[0])]:
        rowmats=[m.reshape(48,16) for m in mats];rowmats[2]=rowmats[2].T
        adds=sum(int(np.count_nonzero(m))-len(m) for m in rowmats)
        scales=sum(int(np.count_nonzero((m!=0)&(np.abs(m)!=1))) for m in rowmats)
        print(tag,adds,"unshared additions;",scales,"unshared nontrivial coefficients")
if __name__=="__main__":main()
