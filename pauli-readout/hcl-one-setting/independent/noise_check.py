"""Independent numerical HCl audit. First fit a determinant, then load ground-state data."""
import argparse
import os
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["OMP_NUM_THREADS"] = "2"
from functools import cache
from itertools import combinations
import json
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import eigh, lstsq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from four_pauli import extract_scores, project_source

DEFAULT_LARGER = HERE.parent.parent / "larger"
n = 10
labels = [(i,) for i in range(n)] + list(combinations(range(n), 2))
bit = (np.arange(2**n)[:, None] >> np.arange(n)) % 2
holes = [[1 if i != j else 0 for j in range(n)] for i in range(n)]


def amplitudes(angle):
    if angle == 0:
        return (bit[:, None, :] == holes).all(axis=2).astype(float)
    t = np.deg2rad(angle) / 2
    occupied = np.where(bit, np.cos(t), np.sin(t))
    empty = np.where(bit, -np.sin(t), np.cos(t))
    return occupied.prod(axis=1)[:, None] * empty / occupied


def dual(A, ref):
    prob = A**2 @ ref
    design = np.array([A[:, p[0]] * A[:, p[-1]] for p in labels])
    whitened = design / np.sqrt(prob)
    # Minimum Euclidean norm after whitening. QR, without normal equations.
    refit = lstsq(whitened, np.eye(len(labels)), lapack_driver="gelsy")[0]
    scores = refit / np.sqrt(prob)[:, None]
    assert np.max(np.abs(design @ scores - np.eye(len(labels)))) < 2e-9
    return scores


def var(p, x):
    assert abs(p.sum() - 1) < 2e-10
    return float(np.sum(p * (x - (p*x).sum())**2))


def canonical(b):
    y = 1 - 2 * bit
    f = np.zeros((len(y), len(labels)))
    for k, label in enumerate(labels):
        if len(label) == 1 and b == 0:
            f[:,k] = (y[:,label[0]] + 1) / 2
        if len(label) == 2 and b == 90:
            f[:,k] = y[:,label[0]] * y[:,label[1]]
    return f


def literal(v, source, certificate):
    schedules = json.loads(certificate.read_bytes())["bases"]
    groups = [[] for _ in schedules]
    lines = source.read_text(encoding="ascii").split()
    for word, coef in zip(lines[::2], lines[1::2]):
        letters = [(i,a) for i,a in enumerate(word) if a != "I"]
        if not letters:
            continue  # A scalar has zero covariance with every observable.
        group = next(i for i,b in enumerate(schedules) if all(b[k]==a for k,a in letters))
        f = sum(1<<i for i,a in letters if a in "XY")
        z = sum(1<<i for i,a in letters if a in "YZ")
        groups[group].append((f,z,(-1)**(word.count("Y")//2)*float(coef)))
    states = [(1<<20)-1 - (1<<i) - (1<<(j+n)) for i in range(n) for j in range(n)]
    index = dict(zip(states, range(n*n)))
    @cache
    def bare(f,z):
        return sum(float(v[k]*v[index[p^f]])*(-1)**((p&z).bit_count())
                   for k,p in enumerate(states) if p^f in index)
    variance = []
    for g in groups:
        mu = sum(c*bare(f,z) for f,z,c in g)
        moment = sum(c*c for f,z,c in g) # Physical Pauli words square to identity.
        for (f,z,c),(h,w,d) in combinations(g,2):
            assert ((z&h).bit_count() + (w&f).bit_count()) % 2 == 0
            moment += 2*c*d*(-1)**((z&h).bit_count())*bare(f^h,z^w)
        assert moment-mu*mu > -1e-9
        variance.append(max(0, moment-mu*mu))
    return np.sqrt(variance).sum()**2, len(groups)*np.sum(variance)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--larger", type=Path, default=DEFAULT_LARGER, help="Source and certificate directory")
    parser.add_argument("--output", type=Path, help="Optional JSON receipt")
    args = parser.parse_args()
    larger = args.larger
    source, certificate = larger/"inputs/HClJW.txt", larger/"certificates/HClJW.json"
    matrix, unit = project_source(source)
    scores = extract_scores(matrix)
    h = np.array([[a/unit for a in row] for row in matrix])
    hu, hd = np.unravel_index(h.diagonal().argmin(), (n,n))
    assert (hu,hd) == (6,9)
    ref = np.eye(n)[[hu,hd]] * 0.95 + 0.05/n
    coefficients = np.zeros((len(labels),len(labels)))
    for rows in scores.values():
        for up, down, value in rows:
            coefficients[labels.index(up),labels.index(down)] = value / unit
    shift = h[n*hu+hd,n*hu+hd]
    coefficients[:n,:n] -= shift
    training = {}
    for angle in range(10,81,5):
        a = amplitudes(angle)
        xs = dual(a,ref[0]) @ coefficients @ dual(a,ref[1]).T
        training[angle] = var(np.outer(a[:,hu]**2, a[:,hd]**2), xs)
    angle = min(training, key=training.get)
    assert angle == 15
    # The ground vector is first computed after parameter selection above.
    e, w = eigh(h, driver="evr")
    g = w[:,0].reshape(n,n)
    a = amplitudes(angle)
    p = (a @ g @ a.T)**2
    xs = dual(a,ref[0]) @ coefficients @ dual(a,ref[1]).T
    assert abs(shift+(p*xs).sum()-e[0]) < 1e-8
    tilted = var(p,xs)
    v = []
    for u in [0,90]:
        for d in [0,90]:
            p = (amplitudes(u) @ g @ amplitudes(d).T)**2
            xs = canonical(u) @ coefficients @ canonical(d).T
            v.append(var(p,xs))
    strict, equal = literal(g.ravel(), source, certificate)
    result = dict(reference_holes=[int(hu),int(hd)], angle=angle,
                  fit_variance=training[angle], ground=float(e[0]), gap=float(e[1]-e[0]),
                  tilted=tilted, four_oracle=float(np.sqrt(v).sum()**2),
                  groups863_oracle=float(strict), groups863_equal=float(equal))
    report = json.dumps(result, indent=2) + "\n"
    print(report, end="")
    if args.output:
        args.output.write_text(report, encoding="utf-8")


if __name__ == "__main__":
    main()
