"""Verify a lower bound for arbitrary real scores of local Pauli measurement outcomes."""
import argparse
import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path


def sector(state):
    return 0 <= state < 4096 and (state & 63).bit_count() == (state >> 6).bit_count() == 2


def read_blocks(path, checksum):
    source = path.read_bytes().replace(b"\r\n", b"\n")
    if hashlib.sha256(source).hexdigest() != checksum:
        raise ValueError("Unexpected LiH coefficient file.")
    blocks = defaultdict(list)
    lines = source.decode("ascii").splitlines()
    for word, coefficient in zip(lines[::2], lines[1::2], strict=True):
        if len(word) != 12 or set(word)-set("IXYZ"):
            raise ValueError("Unexpected Pauli word.")
        x = sum(1<<i for i,c in enumerate(word) if c in "XY")
        z = sum(1<<i for i,c in enumerate(word) if c in "YZ")
        powers = word.count("Y")
        if powers % 2 == 0:
            blocks[x].append((z, (-1)**(powers//2) * Fraction(coefficient)))
    return blocks


def positions(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def validate_contrast(blocks, x, state, swaps):
    if not 0 <= x < 4096 or not sector(state) or not sector(state^x):
        raise ValueError("Invalid sector transition.")
    used = 0
    states = [(state,1)]
    for pair in swaps:
        if not 0 < pair < 4096 or pair.bit_count() != 2 or pair & used:
            raise ValueError("Expected disjoint pairs.")
        if (x & pair) not in (0,pair) or (pair & 63) not in (0,pair):
            raise ValueError("The two sites must share their spin and flip status.")
        if (state & pair).bit_count() != 1:
            raise ValueError("Each pair must contain exactly one occupied site.")
        used |= pair
        states += [(s^pair,-sign) for s,sign in states]
    # Evaluate the alternating sum on the original source without a measurement model.
    value = 0
    for s, sign in states:
        if not sector(s) or not sector(s^x):
            raise ValueError("A contrast includes an out-of-sector entry.")
        for z, c in blocks[x]:
            value += sign * (-c if (s&z).bit_count()%2 else c)
    if not value:
        raise ValueError("The source Hamiltonian's measured contrast is zero.")


def capacity(rules):
    # Bit i represents one possible 12-bit Y mask. For each choice of transverse
    # axes T, participating rules depend on the colors only through Y intersect T.
    # Repeated assignments outside T cannot change the maximum.
    all_colors = (1<<4096)-1
    has_y = [sum(1<<v for v in range(4096) if v>>i&1) for i in range(12)]
    compiled = []
    for x, state, swaps, weight in rules:
        odd = 0
        for i in positions(x):
            odd ^= has_y[i]
        colors = all_colors ^ odd
        spectators = []
        for pair in swaps:
            if pair & x:
                i,j = tuple(positions(pair))
                colors &= has_y[i] ^ has_y[j]
            else:
                spectators.append(pair)
        compiled.append((x,spectators,colors,weight))
    best = 0
    levels = sum(row[3] for row in rules).bit_length()
    for transverse in range(4096):
        sums = [0]*levels
        for x, spectators, colors, weight in compiled:
            if x & ~transverse or any((p & ~transverse)==0 for p in spectators):
                continue
            for k in positions(weight):
                carry = colors
                while carry:
                    overlap = sums[k] & carry
                    sums[k] ^= carry
                    carry = overlap
                    k += 1
        remaining = all_colors
        highest = 0
        for k in reversed(range(levels)):
            if remaining & sums[k]:
                remaining &= sums[k]
                highest |= 1<<k
        best = max(best,highest)
    return best


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hamiltonian",type=Path)
    args = parser.parse_args()
    proof = json.loads(Path(__file__).with_name("lower.json").read_bytes())
    blocks = read_blocks(args.hamiltonian,proof["source_lf_sha256"])
    rules = proof["contrasts"]
    for x,s,pairs,weight in rules:
        if type(weight) is not int or weight <= 0: raise ValueError("Invalid weight.")
        validate_contrast(blocks,x,s,pairs)
    c = capacity(rules)
    total = sum(row[3] for row in rules)
    if c != proof["capacity"] or total != proof["total"] or total <= 7*c:
        raise ValueError("The exact weighted bound did not verify.")
    print(f"{len(rules)} nonzero contrasts, total weight {total}, maximum per setting {c}; "
          f"at least {(total+c-1)//c} local Pauli settings.")


if __name__ == "__main__":
    main()
