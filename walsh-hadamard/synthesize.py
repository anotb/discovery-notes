"""Retopologize small exact Walsh transforms from shared projective linear forms."""

from collections import defaultdict
from itertools import combinations,product
from math import gcd
from pathlib import Path
from functools import reduce
import argparse,json,random,re,time

from pysat.card import CardEnc,EncType
from pysat.formula import CNF,IDPool
from pysat.solvers import Solver

DIR=Path(__file__).resolve().parent
H=[tuple((-1)**((i&j).bit_count()%2) for i in range(8)) for j in range(8)]
X=[tuple(int(i==j) for i in range(8)) for j in range(8)]


def norm(v):
    g=reduce(gcd,v,0)
    if not g:return None
    # Only powers-of-two rescaling is free.
    g=g&-g
    if next(x for x in v if x)<0:g=-g
    return tuple(x//g for x in v)


def read(file):
    data={f'x{i}':(vec,0) for i,vec in enumerate(X)}
    prog=[]
    for line in (DIR/file).read_text().splitlines():
        clean=line.split('#')[0].strip()
        if not clean:continue
        name,formula=map(str.strip,clean.split('='))
        ts=re.findall(r'([+-]?)(?:(\d+)\*)?([a-z]+\d*)',formula.replace(' ',''))
        terms=[((-1 if a=='-' else 1)*int(b or 1),c) for a,b,c in ts]
        v=tuple(sum(m*data[k][0][i] for m,k in terms) for i in range(8))
        d=max(data[k][1] for m,k in terms)+int(len(terms)==2)
        data[name]=v,d
        prog.append((name,terms))
    assert [data['y'+str(j)][0] for j in range(8)]==H
    return prog,data


def transpose(prog):
    uses=defaultdict(list)
    for j in range(8):uses[f'y{j}'].append((0,X[j]))
    forms=set()
    def accum(name):
        arr=uses[name]
        while len(arr)>1:
            arr.sort()
            a,u=arr.pop(0);b,v=arr.pop(0)
            w=tuple(x+y for x,y in zip(u,v))
            forms.add(norm(w))
            arr.append((1+max(a,b),w))
        return arr[0]
    for name,ts in reversed(prog):
        d,v=accum(name)
        for m,n in ts:uses[n].append((d,tuple(m*x for x in v)))
    outs=[accum(f'x{i}') for i in range(8)]
    assert [v for d,v in outs]==H
    return forms,max(d for d,v in outs)


def symmetry(rng):
    indep=rng.choice([(a,b,c) for a,b,c in product(range(1,8),repeat=3) if a!=b and c not in (a,b,a^b)])
    shift,mask=rng.randrange(8),rng.randrange(8)
    idx=[shift^reduce(int.__xor__,[a for j,a in enumerate(indep) if (i>>j)&1],0) for i in range(8)]
    return lambda v:norm([v[idx[i]]*(-1)**((mask&i).bit_count()%2) for i in range(8)])


def variants():
    out=[]
    for fn in ['reference/h8-19-depth6.txt','reference/h8-20-depth6.txt','reference/h8-22-depth4.txt']:
        prog,data=read(fn)
        forms={norm(v) for v,d in data.values()}
        tr,td=transpose(prog)
        print(fn,'adders',sum(len(t)==2 for _,t in prog),'depth',max(data['y'+str(j)][1] for j in range(8)),
              'transpose depth',td,flush=True)
        out.extend([forms,tr])
    return out


def recipes(forms):
    idx={f:i for i,f in enumerate(forms)}
    opts=defaultdict(list)
    for i,j in combinations(range(len(forms)),2):
        vi,vj=forms[i],forms[j]
        for a,b in [(1,1),(1,-1),(2,1),(2,-1),(1,2),(1,-2),(4,1),(4,-1),(1,4),(1,-4)]:
            vec=tuple(a*x+b*y for x,y in zip(vi,vj))
            q=idx.get(norm(vec))
            if q is None or q in (i,j) or q<8:continue
            r=next(s//t for s,t in zip(vec,forms[q]) if t)
            opts[q].append((i,j,a,b,r))
    return opts


def solve(forms,k,depth,budget,fixed=()):
    nodes=X+H+sorted(forms-set(X+H))
    opt=recipes(nodes)
    ids=IDPool()
    def picked(i):return ids.id(('used',i))
    def time_le(i,t):return ids.id(('time',i,t))
    f=CNF()
    for i in range(16):f.append([picked(i)])
    for v in fixed:f.append([picked(nodes.index(v))])
    # Unary times permit short acyclicity and depth checks for each dependency.
    for i in range(len(nodes)):
        if i<8:continue
        f.append([time_le(i,depth)])
        f.append([-time_le(i,0)])
        for t in range(depth):f.append([-time_le(i,t),time_le(i,t+1)])
        choices=[]
        for j,(p,q,a,b,r) in enumerate(opt[i]):
            z=ids.id(('recipe',i,j));choices.append(z)
            f.extend([[-z,picked(operand)] for operand in (i,p,q)])
            for operand in (p,q):
                if operand<8:continue
                for t in range(1,depth+1):
                    f.append([-z,-time_le(i,t),time_le(operand,t-1)])
        f.append([-picked(i)]+choices)
    f.extend(CardEnc.atmost([picked(i) for i in range(16,len(nodes))],bound=k-8,vpool=ids,encoding=EncType.seqcounter))
    with Solver(name='cadical195',bootstrap_with=f) as sat:
        sat.conf_budget(budget)
        status=sat.solve_limited()
        if status is not True:return status,None
        model=set(x for x in sat.get_model() if x>0)
    used=set()
    order=[]
    def add(i):
        if i<8 or i in used:return
        used.add(i)
        j=next(j for j in range(len(opt[i])) if ids.id(('recipe',i,j)) in model)
        p,q,a,b,r=opt[i][j]
        add(p);add(q)
        order.append((i,p,q,a,b,r))
    for i in range(8,16):add(i)
    values={i:X[i] for i in range(8)}
    dep={i:0 for i in range(8)}
    for i,p,q,a,b,r in order:
        vi=[a*x+b*y for x,y in zip(values[p],values[q])]
        assert all(x%r==0 for x in vi)
        values[i]=tuple(x//r for x in vi)
        dep[i]=1+max(dep[p],dep[q])
    assert all(values[8+i]==H[i] for i in range(8))
    out={'adders':len(order),'depth':max(dep.values()),'gates':order}
    assert out['adders']<=k and out['depth']<=depth
    return True,out


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--trials',type=int,default=6)
    p.add_argument('--images',type=int,default=4)
    p.add_argument('--budget',type=int,default=12000)
    p.add_argument('--depth',type=int,default=5)
    p.add_argument('--gates',type=int,default=19)
    p.add_argument('--seed',type=int,default=42)
    p.add_argument('--fixed',type=int,default=0)
    opt=p.parse_args()
    families=variants()
    for cycle in range(opt.trials):
        rng=random.Random(opt.seed+cycle)
        base=set.union(*[v-set([None]) for v in families])|set(X+H)
        for _ in range(opt.images):
            sym=symmetry(rng)
            base.update(sym(v) for v in rng.choice(families) if v is not None)
        start=time.monotonic()
        forced=rng.sample(sorted(families[0]-set(X+H)),opt.fixed) if opt.fixed else ()
        ok,cert=solve(base,opt.gates,opt.depth,opt.budget,forced)
        print(cycle,len(base),opt.gates,opt.depth,ok,round(time.monotonic()-start,2),flush=True)
        if cert is not None:
            (DIR/f"found-{cert['adders']}-{cert['depth']}.json").write_text(json.dumps(cert,indent=2))
            break
