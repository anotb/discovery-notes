"""Recover exact expectation values from local outcomes and verify the full sector matrix."""
import argparse
from collections import defaultdict
from fractions import Fraction
import hashlib
import json
from math import lcm
from pathlib import Path


def tabulate(proof):
    bases = proof["settings"]
    d = 1 << len(bases[0])
    scores = [[0] * d for _ in bases]
    z_positions = [sum(1 << i for i, c in enumerate(b) if c == "Z") for b in bases]
    for k, flip, pattern, num in proof["score_terms"]:
        if not 0 <= k < len(bases) or not 0 <= flip < d or flip & z_positions[k] or pattern & ~z_positions[k]:
            raise ValueError("Invalid outcome term.")
        free = (d-1) ^ z_positions[k]
        remaining = free
        while True:
            outcome = remaining | pattern
            scores[k][outcome] += (-1 if (flip & outcome).bit_count() % 2 else 1) * int(num)
            if remaining == 0:
                break
            remaining = (remaining-1) & free
    return scores


def walsh(data):
    a = data[:]
    gap = 1
    while gap < len(a):
        for start in range(0, len(a), 2*gap):
            for i in range(start, start+gap):
                a[i], a[i+gap] = a[i]+a[i+gap], a[i]-a[i+gap]
        gap *= 2
    return a


def apply(word, scale, states, lookup, entries):
    # On |s>, Y|s> = i (-1)^s |s xor 1>.
    flip = sum(1 << i for i, c in enumerate(word) if c in "XY")
    phase = sum(1 << i for i, c in enumerate(word) if c in "ZY")
    count = word.count("Y")
    imaginary = count % 2
    if count % 4 >= 2:
        scale = -scale
    for s in states:
        t = s ^ flip
        if t in lookup:
            entries[t, s, imaginary] += -scale if (phase & s).bit_count() % 2 else scale


def verify(proof, raw=None):
    source = []
    if raw is not None:
        raw = raw.replace(b"\r\n", b"\n")
        if hashlib.sha256(raw).hexdigest() != proof["source_lf_sha256"]:
            raise ValueError("Source coefficient-file digest differs.")
        words = raw.decode("ascii").splitlines()
        source = list(zip(words[::2], map(Fraction, words[1::2]), strict=True))
    bases = proof["settings"]
    if any(len(b) != 12 or set(b)-set("XYZ") for b in bases):
        raise ValueError("Expected 12 axes in each local setting.")
    if proof["spin_blocks"] != [list(range(6)), list(range(6,12))] or proof["electrons_per_block"] != [2,2]:
        raise ValueError("Unexpected occupations.")
    states = [s for s in range(4096) if (s & 63).bit_count() == (s >> 6).bit_count() == 2]
    lookup = set(states)
    D = int(proof["common_denominator"])
    if D <= 0:
        raise ValueError("Expected positive common denominator.")
    scores = tabulate(proof)
    terms = defaultdict(int)
    for basis, values in zip(bases, scores, strict=True):
        for support, weight in enumerate(walsh(values)):
            if weight:
                word = "".join(c if support & (1 << i) else "I" for i,c in enumerate(basis))
                terms[word] += weight
    A = defaultdict(int)
    for word, weight in terms.items():
        if weight:
            apply(word, weight, states, lookup, A)
    # The inverse 12-bit Walsh transform introduces factor 4096.
    divisor = 4096*D
    exact = lcm(divisor, *(q.denominator for _,q in source))
    B = defaultdict(int)
    for word, q in source:
        if len(word) != 12 or set(word) - set("IXYZ"):
            raise ValueError("Invalid source word.")
        apply(word, int(q*exact), states, lookup, B)
    digest = hashlib.sha256()
    for state in states:
        for target in states:
            for imaginary in (0,1):
                key = target,state,imaginary
                if source and A[key]*(exact//divisor) != B[key]:
                    raise ValueError(f"Matrix reconstruction failed at {key}")
                digest.update((str(Fraction(A[key],divisor))+"\n").encode("ascii"))
    if digest.hexdigest() != proof["sector_matrix_sha256"]:
        raise ValueError("The reconstructed sector matrix digest differs.")
    print(f"{len(bases)} settings, {len(states)} basis states, "
          f"{len(states)**2} complex entries verified exactly.")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificate",type=Path,default=Path(__file__).resolve().with_name("scores-11.json"))
    parser.add_argument("hamiltonian",type=Path,nargs="?",help="Optional original coefficient-bearing LiHJW.txt")
    parser.add_argument("--score",nargs=2,type=int,metavar=("SETTING","OUTCOME"),help="Print the exact score for one setting and outcome (zero based).")
    args=parser.parse_args()
    witness=json.loads(args.certificate.read_bytes())
    verify(witness,args.hamiltonian.read_bytes() if args.hamiltonian else None)
    if args.score:
        k,y=args.score
        if not 0 <= k < len(witness["settings"]) or not 0 <= y < 4096:
            raise SystemExit("Setting or outcome out of range.")
        print(Fraction(tabulate(witness)[k][y], int(witness["common_denominator"])))
