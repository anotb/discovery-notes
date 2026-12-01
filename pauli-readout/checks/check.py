"""Check a local Pauli cover and its matching half-integer bound. Python standard library only."""
import argparse
from collections import Counter
import hashlib
import itertools
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
# SHA-256 of unmodified Bravyi et al. file, then ordered labels with one LF per label.
PIN = {
    "LiHJW": ("f31e5a83b8f2f1ed0583bc58c16b132eecc8f10cb18a865d2582befce8888b2d",
              "3f8297cca8a8c23bdf0aa27645233f60ec2bdd5140e0681d5682292bf448546b"),
    "BeH2JW": ("36016230856531a8ce901b6b13953b27031b0631cc2798ff47a568bb43acddf2",
               "7e742c5d66378874cf77fe79f3fe156ff48e26273cb58d0031852029fe489ae0"),
    "H2OJW": ("6b2fb26912eca561e89492478575d2ff789c7b7a5a087823609585b79dc4aaa6",
              "5032d95a7264f73a2ddb24c22f7a422a0fe76e08172c277c00a612d8e9a535f5"),
}


def require(value, message):
    if not value:
        raise ValueError(message)


def unique_keys(entries):
    out = {}
    for key, value in entries:
        require(key not in out, f"duplicate JSON key {key}")
        out[key] = value
    return out


def load(root, name, original_dir=None):
    words = (root/"inputs"/f"{name}.txt").read_text(encoding="ascii").splitlines()
    canonical = ("\n".join(words)+"\n").encode("ascii")
    require(hashlib.sha256(canonical).hexdigest()==PIN[name][1], f"{name} support checksum mismatch")
    n = len(words[0])
    require(len(words)==len(set(words)) and "I"*n in words and
            all(len(w)==n and set(w)<=set("IXYZ") for w in words), "malformed Hamiltonian support")
    if original_dir:
        original = (original_dir/name[:-2]/f"{name}.txt").read_bytes()
        require(hashlib.sha256(original).hexdigest()==PIN[name][0], f"{name} raw source checksum mismatch")
        require(original.decode("ascii").splitlines()[::2]==words, "original Pauli labels differ")
    certificate = json.loads((root/"certificates"/f"{name}.json").read_text(encoding="utf8"),
                             object_pairs_hook=unique_keys)
    return words, certificate


def bit_masks(word):
    x = y = z = 0
    for i, symbol in enumerate(word):
        if symbol=="X":
            x |= 1<<i
        elif symbol=="Y":
            y |= 1<<i
        elif symbol=="Z":
            z |= 1<<i
    return x,y,z


def conflict(a,b):
    x,y,z = a
    X,Y,Z = b
    return (x & (Y|Z)) | (y & (X|Z)) | (z & (X|Y))


def half_bound(weights):
    require(all(type(v) is int and v in (1,2) for v in weights.values()), "expected positive weights 1 or 2")
    full = [bit_masks(w) for w, weight in weights.items() if weight==2]
    half = [bit_masks(w) for w, weight in weights.items() if weight==1]
    for i, a in enumerate(full):
        require(all(conflict(a,b) for b in itertools.chain(full[i+1:],half)),
                "a unit-weight term shares a basis with another weighted term")
    adjacent = [set() for _ in half]
    for i,j in itertools.combinations(range(len(half)),2):
        if not conflict(half[i],half[j]):
            require(not adjacent[i].intersection(adjacent[j]), "three half-weight terms share a basis")
            adjacent[i].add(j)
            adjacent[j].add(i)
    return (2*len(full)+len(half)+1)//2


def verify(words, cert):
    n = len(words[0])
    bases = cert["bases"]
    require(type(bases) is list and len(set(bases))==len(bases) and
            all(isinstance(b,str) and len(b)==n and set(b)<=set("XYZ") for b in bases), "invalid full Pauli settings")
    axes = [bit_masks(b) for b in bases]
    for w in words:
        mask = bit_masks(w)
        require(any(not conflict(mask,b) for b in axes), f"uncovered Hamiltonian term {w}")
    weights = cert["weights"]
    require(type(weights) is dict and set(weights)<=set(words) and bool(weights), "invalid weighted support")
    require(type(cert["dual_cap"]) is int and cert["dual_cap"]==2, "expected denominator 2")
    lower = half_bound(weights)
    require(type(cert["lower"]) is int and lower==cert["lower"], "lower bound mismatch")
    require(type(cert["upper"]) is int and len(bases)==cert["upper"], "upper bound mismatch")
    require(lower==len(bases), "the bounds do not meet")
    counts=Counter(weights.values())
    return dict(terms=len(words),qubits=n,unit_weight_terms=counts[2],half_weight_terms=counts[1],optimum=lower)


def must_fail(test, reason):
    try:
        test()
    except ValueError as exc:
        require(reason in str(exc), f"unexpected control failure: {exc}")
    else:
        raise RuntimeError("corrupted certificate accepted")


def negative_controls(words, cert):
    damaged = dict(cert, bases=cert["bases"][1:], upper=cert["upper"]-1)
    must_fail(lambda: verify(words,damaged), "uncovered")
    changed = dict(cert["weights"])
    full = next(w for w in changed if changed[w]==2)
    changed.pop(full)
    changed["I"*len(words[0])] = 2
    must_fail(lambda: half_bound(changed), "unit-weight")
    must_fail(lambda: half_bound({"XII":1,"IXI":1,"IIX":1}), "three half-weight")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names",nargs="*",metavar="NAME",help="LiHJW, BeH2JW, H2OJW; default checks all three")
    parser.add_argument("--root",type=Path,default=ROOT)
    parser.add_argument("--original-dir",type=Path,help="extracted TaperingPaperHamiltonians directory")
    parser.add_argument("--self-test",action="store_true",help="also reject three planted bad proofs for every row")
    args=parser.parse_args()
    for name in args.names or PIN:
        if name not in PIN:
            parser.error(f"unknown input {name}; supported inputs: {', '.join(PIN)}")
        words,cert=load(args.root,name,args.original_dir)
        report=verify(words,cert)
        if args.self_test:
            negative_controls(words,cert)
            report["rejected_bad_proofs"]=3
        print(name, json.dumps(report))


if __name__=="__main__":
    main()
