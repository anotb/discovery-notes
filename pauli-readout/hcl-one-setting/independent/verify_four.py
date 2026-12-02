"""Independent exact check using tensor actions of the original Pauli words."""
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from itertools import combinations
from math import prod
import argparse
import hashlib
import json

SOURCE_HASH = "4838fec26d461f8fb082d4b031480f6ac65c84d75c88799cb8b46061cfb26b2c"
N = 10


def restrict(source):
    contents = source.read_bytes()
    assert hashlib.sha256(contents).hexdigest() == SOURCE_HASH
    lines = contents.decode("ascii").splitlines()
    words, coefficients = lines[::2], [Decimal(s) for s in lines[1::2]]
    assert len(words) == len(coefficients) == 4427
    scale = 10 ** max(-x.as_tuple().exponent for x in coefficients)
    matrix = [[0] * N**2 for _ in range(N**2)]
    # Left-to-right printed spin blocks. Flipping a physical spin except at the
    # two holes creates another hole, which survives the sector only if balanced.
    basis = [tuple(int(k != a and k != N+b) for k in range(2*N))
             for a in range(N) for b in range(N)]
    inverse = {word: i for i, word in enumerate(basis)}
    for word, c in zip(words, coefficients):
        amp = Fraction(c) * scale
        assert amp.denominator == 1
        flip = [i for i, p in enumerate(word) if p in "XY"]
        diag = [i for i, p in enumerate(word) if p in "ZY"]
        ys = word.count("Y")
        assert ys % 2 == 0
        phase = (-1)**(ys//2) * int(amp)
        for col, state in enumerate(basis):
            target = list(state)
            for i in flip:
                target[i] ^= 1
            row = inverse.get(tuple(target))
            if row is not None:
                matrix[row][col] += phase * (-1)**sum(state[i] for i in diag)
    return matrix, scale


def tensor_replay(matrix):
    # D[a]=|a><a| is the chance that the Z measurement reads a hole at a.
    # F[a,c]=|a><c|+|c><a| for a<c is the product of X[a] and X[c].
    # A diagonal pair is evaluated using only D. Products of factors are
    # available in ZZ, ZX, XZ or XX respectively. Generate one coefficient
    # per unordered pair in each block, then expand the whole 100x100 operator.
    rebuilt = [[0] * N**2 for _ in range(N**2)]
    counts = dict(ZZ=0, ZX=0, XZ=0, XX=0)
    for a in range(N):
        for c in range(a,N):
            for b in range(N):
                for d in range(b,N):
                    value = matrix[N*a+b][N*c+d]
                    counts[("Z" if a==c else "X")+("Z" if b==d else "X")] += bool(value)
                    for i,j in {(a,c),(c,a)}:
                        for k,l in {(b,d),(d,b)}:
                            rebuilt[N*i+k][N*j+l] += value
    mismatch = [(abs(rebuilt[i][j]-matrix[i][j]),i,j) for i in range(N**2)
                for j in range(N**2) if rebuilt[i][j] != matrix[i][j]]
    return counts, mismatch


def logical_terms(matrix, p, q, r, s):
    # Tr(P H), four times each incompatible logical Pauli coefficient.
    ids = [N*a+b for a in (p,q) for b in (r,s)]
    blocks = [[matrix[i][j] for j in ids] for i in ids]
    x = [[0,1],[1,0]]
    z = [[1,0],[0,-1]]
    return {an+bn: sum(aa[i//2][j//2]*bb[i%2][j%2]*blocks[i][j]
                        for i in range(4) for j in range(4))
            for an,aa in (("X",x),("Z",z)) for bn,bb in (("X",x),("Z",z))}


def verify_tilted_effects():
    # Eigenvectors of A=(4X+3Z)/5 in the columns of [[2,-1],[1,2]]/sqrt(5).
    # All 1,024 outcomes restricted to the ten one-hole basis states.
    vectors = []
    outcomes = []
    amplitudes = ((2,1),(-1,2))
    for code in range(1<<N):
        bits = [(code>>j)&1 for j in range(N)]
        outcomes.append([1-2*b for b in bits])
        vectors.append([prod(amplitudes[bits[j]][int(j!=a)] for j in range(N)) for a in range(N)])
    denom = 5**N * 48
    for a in range(N):
        for c in range(a,N):
            numerators = [8*(5*u[a]+3) if a==c else 3*(5*u[a]+3)*(5*u[c]+3)
                          for u in outcomes]
            # D_a for a=c, and |a><c|+|c><a| otherwise. Symmetry covers the
            # lower half of each factor. Tensoring these checks is exact.
            for i in range(N):
                for j in range(i,N):
                    entry = sum(w*v[i]*v[j] for w,v in zip(numerators,vectors))
                    assert entry == (denom if (i,j)==(a,c) else 0)
    return dict(axis="(4X+3Z)/5", one_block_outcomes=1<<N,
                tested_local_symmetric_observables=N*(N+1)//2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("source", type=Path)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    mat, scale = restrict(args.source)
    assert all(mat[i][j]==mat[j][i] for i in range(100) for j in range(100))
    counts, bad = tensor_replay(mat)
    pairings = list(combinations(range(N), 2))
    best = max((min(abs(x) for x in v.values()), a, b, v) for a in pairings for b in pairings
               for v in (logical_terms(mat,*a,*b),))
    receipt = dict(tilted_POVM=verify_tilted_effects(), nonzero_scores=counts, unequal_elements=len(bad),
                   largest_residual=str(Fraction(max(bad,default=(0,))[0],scale)),
                   witness=[*best[1],*best[2]], logical_coefficients={
                    k:str(Fraction(v,4*scale)) for k,v in best[3].items()})
    print(json.dumps(receipt,indent=2))
    assert not bad and best[0]>0
    if args.output:
        args.output.write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main()
