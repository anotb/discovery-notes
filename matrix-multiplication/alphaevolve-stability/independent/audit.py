"""Independent entry-by-entry audit of the recursive 48-product schedule."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
import json
from math import isqrt
from pathlib import Path

N=4
SIZE=N*N


def sparse_file(path):
    records=(l.split() for l in path.read_text().splitlines() if l.strip() and not l.startswith("#"))
    rows,columns,kind=next(records)
    assert kind=="R"
    out=[[Q(0)]*int(columns) for _ in range(int(rows))]
    for i,j,v in records:
        if i=="0":
            assert j=="0" and Q(v)==0
            break
        assert not out[int(i)-1][int(j)-1]
        out[int(i)-1][int(j)-1]=Q(v)
    return out


def read_source(path):
    a,b,w=(sparse_file(path/f"4x4x4_48_accurate_{k}.sms") for k in "LRP")
    assert len(a)==len(b)==48 and len(w)==16
    return list(zip(a,b,zip(*w)))


def rebase(terms,left,right):
    for a,b,c in terms:
        # L measures the inner product with left.T @ A; R with B @ right.T.
        aa=[sum(left[i][u]*a[4*u+j] for u in range(4)) for i,j in product(range(4),repeat=2)]
        bb=[sum(b[4*i+v]*right[v][j] for v in range(4)) for i,j in product(range(4),repeat=2)]
        cc=[sum(left[i][u]*c[4*u+v]*right[v][j] for u,v in product(range(4),repeat=2))/4
            for i,j in product(range(4),repeat=2)]
        yield aa,bb,cc


def shift_cols(row,s):
    return [row[4*i+(j-s)%4] for i,j in product(range(4),repeat=2)]


def check_tensor(terms):
    tensor=defaultdict(Q)
    for a,b,c in terms:
        nonzero=[[(i,x) for i,x in enumerate(row) if x] for row in (a,b,c)]
        for (i,x),(j,y),(k,z) in product(*nonzero):
            tensor[i,j,k]+=x*y*z
    for i,j,k in product(range(SIZE),repeat=3):
        target=(i%N==j//N and k==N*(i//N)+j%N)
        assert tensor[i,j,k]==target, (i,j,k,tensor[i,j,k],target)


def exact_root(x):
    p=isqrt(x.numerator); q=isqrt(x.denominator)
    assert p*p==x.numerator and q*q==x.denominator
    return Q(p,q)


def weights(terms):
    """Return each term's sqrt(2) coefficient in every output's growth bound."""
    return [[abs(z)*exact_root(sum(x*x for x in a)*sum(x*x for x in b)/2) for z in c] for a,b,c in terms]


def dims(terms):
    lin=sum(sum(x!=0 for x in a)-1+sum(y!=0 for y in b)-1 for a,b,c in terms)
    post=sum(sum(c[k]!=0 for a,b,c in terms)-1 for k in range(SIZE))
    return int(lin+post)


def check(folder):
    cfg=json.loads((folder/'schedule.json').read_text())
    initial=cfg['child_column_shifts']; step=cfg['state_shift']
    inputs = folder / "inputs" if (folder / "inputs").is_dir() else folder
    if not (inputs / "4x4x4_48_accurate_L.sms").exists():
        import sys
        sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
        from fetch import CACHE, fetch
        fetch()
        inputs = CACHE
    terms = read_source(inputs)
    base=list(rebase(terms,cfg['R'],cfg['R']))
    leaf=list(rebase(terms,cfg['S'],cfg['R']))
    assert len(base)==len(initial)==len(step)==48
    assert set(initial)==set(step)==set(range(4))
    # s means shifting input B's columns and the output coefficient in concert.
    children=[[(a,shift_cols(b,s),shift_cols(c,s)) for a,b,c in leaf] for s in range(4)]
    for formula in [terms,base,*children]:
        check_tensor(formula)
    parent=weights(base)
    edge=[weights(child) for child in children]

    # For any root output and child state k, the sum of weights is identical.
    for out,k in product(range(SIZE),range(4)):
        assert sum(parent[r][out] for r in range(48) if initial[r]==k)==4

    # In units of sqrt(2) all transition matrices have column sum 14.
    # A uniform row vector is therefore a common left eigenvector.
    matrices=[]
    for out in range(SIZE):
        M=[[sum(edge[s][r][out] for r in range(48) if (s+step[r])%4==k)
            for k in range(4)] for s in range(4)]
        assert [sum(row) for row in zip(*M)]==[14]*4
        matrices.append(M)

    # Direct two-level check over 256 output coordinates and all 2,304 products.
    for i,j in product(range(SIZE),repeat=2):
        assert 2*sum(parent[r][i]*sum(v[j] for v in edge[initial[r]]) for r in range(48))==448

    # Independent uniform-repetition control. The largest output should now grow as 512.
    assert max(sum(v[j] for v in parent) for j in range(SIZE))**2*2==512
    print("All 24,576 coefficient equations pass for the source and five transformed schemes.")
    print("All 256 two-level output factors equal 448. Uniform root repetition gives 512.")
    print("Every internal output matrix has column sums 14 in units of sqrt(2).")
    print("At depth d the flattened coefficient growth factor is 16*sqrt(2)*(14*sqrt(2))**(d-1).")
    print("Unshared additions (excludes constant scaling): source",dims(terms),"root",dims(base),"child",dims(leaf))


if __name__=="__main__":
    from sys import flags
    if flags.optimize:
        raise RuntimeError("Re-run without -O to enable all verification checks.")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path,help="Folder containing the three accurate PLinOpt SMS files and schedule.json.")
    check(parser.parse_args().source)
