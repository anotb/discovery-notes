"""Reconstruct every source observable from local measurements in a spin sector."""
import argparse
import gzip
import json
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from pathlib import Path


def subsets(mask):
    current = mask
    while True:
        yield current
        if not current:
            break
        current = (current - 1) & mask


def pauli_masks(word):
    return tuple(sum(1 << j for j, letter in enumerate(word) if letter in allowed)
                 for allowed in ("XY", "YZ"))


def pauli_word(x, z, n):
    return "".join("IXZY"[((x >> i) & 1) + 2 * ((z >> i) & 1)] for i in range(n))


def projection(n, count):
    """Sign of each matrix element between basis states in the given sector."""
    half = n // 2
    states = [s for s in range(1 << half) if s.bit_count() == count]
    sector = {u | (d << half) for u in states for d in states}

    @lru_cache(None)
    def tables(x):
        initial = sorted(b for b in sector if b ^ x in sector)
        # Bit j describes the sign of the transition out of initial state j.
        rows = [sum(1 << j for j,b in enumerate(initial) if b >> i & 1) for i in range(n)]
        return rows, (1 << len(initial)) - 1

    @lru_cache(None)
    def signature(x, z):
        diagonal, all_bits = tables(x)
        if not all_bits:
            return None, 0
        negatives = 0
        mask = z
        while mask:
            bit = mask & -mask
            negatives ^= diagonal[bit.bit_length() - 1]
            mask ^= bit
        y_count = (x & z).bit_count()
        if y_count // 2 % 2:
            negatives ^= all_bits
        sign = -1 if negatives & 1 else 1
        if sign == -1:
            negatives ^= all_bits
        return (x, y_count % 2, negatives), sign
    return signature


def build_map(words, settings, electrons):
    n = len(words[0])
    if n % 2 or any(len(s) != n or set(s) - set("XYZ") for s in settings):
        raise ValueError("invalid measurement setting")
    if len(set(settings)) != len(settings):
        raise ValueError("duplicate setting")
    signature = projection(n, electrons)
    targets = {}
    flip_masks = set()
    for source in words:
        x,z = pauli_masks(source)
        key, sign = signature(x,z)
        if key is None:
            raise ValueError(f"unexpected zero projected word {source}")
        targets[source] = key,sign
        flip_masks.add(x)
    needed = {key for key,_ in targets.values()}
    identity = "I" * n
    found = {signature(0,0)[0]: (0,-1,identity,1)}
    for j,setting in enumerate(settings):
        y_sites = sum(1<<i for i,a in enumerate(setting) if a == "Y")
        z_sites = sum(1<<i for i,a in enumerate(setting) if a == "Z")
        for x in flip_masks:
            if x & z_sites:
                continue
            for diagonal in subsets(z_sites):
                z = (x & y_sites) | diagonal
                key, sign = signature(x,z)
                if key not in needed:
                    continue
                weight = (x | z).bit_count()
                if key in found and found[key][0] <= weight:
                    continue
                found[key] = weight, j, pauli_word(x,z,n), sign
    missing = needed - found.keys()
    if missing:
        raise ValueError(f"schedule misses {len(missing)} projected classes")
    recipe = []
    for source,(key,sign) in targets.items():
        _,j,measured,other_sign = found[key]
        recipe.append([source,j,measured,sign*other_sign])
    return recipe


def check_map(words, settings, recipe, electrons):
    # Independently evaluate the proposed operator equality on each in-sector
    # input. A Pauli maps each basis state to precisely one other basis state.
    n = len(words[0])
    mid = n // 2
    half = (1 << mid) - 1
    states = {s for s in range(1<<n)
              if (s & half).bit_count() == electrons and (s >> mid).bit_count() == electrons}
    if [row[0] for row in recipe] != list(words):
        raise ValueError("source words do not match the recipe")
    entries = 0
    for source,j,measured,sign in recipe:
        if sign not in (-1,1):
            raise ValueError("invalid sign")
        if j == -1:
            if measured != "I"*n:
                raise ValueError("nonidentity measurement marked constant")
        elif not (0 <= j < len(settings) and all(a=="I" or a==b for a,b in zip(measured,settings[j],strict=True))):
            raise ValueError("unmeasurable word")
        x,z = pauli_masks(source)
        xp,zp = pauli_masks(measured)
        if x != xp:
            raise ValueError("different transitions")
        for b in states:
            if b ^ x not in states:
                continue
            exponent = (source.count("Y") - measured.count("Y") + 2*((b & (z^zp)).bit_count())) % 4
            if exponent != (0 if sign == 1 else 2):
                raise ValueError("projected matrix elements differ")
            entries += 1
    return entries


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("support",type=Path,help="coefficient-free Pauli words, one per line")
    p.add_argument("schedule",type=Path)
    p.add_argument("--recipe",type=Path,help="write gzip JSON with each signed readout rule")
    args=p.parse_args()
    words=args.support.read_text(encoding="ascii").splitlines()
    data=json.loads(args.schedule.read_bytes())
    expected={"LiHJW.txt": "3f8297cca8a8c23bdf0aa27645233f60ec2bdd5140e0681d5682292bf448546b",
              "H2OJW.txt": "5032d95a7264f73a2ddb24c22f7a422a0fe76e08172c277c00a612d8e9a535f5"}
    digest=sha256(("\n".join(words)+"\n").encode("ascii")).hexdigest()
    if digest != expected[data["source"]]:
        raise ValueError("unexpected source support")
    settings=data["settings"]
    electrons=data["electrons_per_spin"]
    recipe=build_map(words,settings,electrons)
    entries=check_map(words,settings,recipe,electrons)
    damaged = [row.copy() for row in recipe]
    damaged[-1][-1] *= -1
    try:
        check_map(words,settings,damaged,electrons)
    except ValueError:
        pass
    else:
        raise AssertionError("incorrect sign was accepted")
    print(f"{len(settings)} settings recover {len(words)-1} nonconstant words. Checked {entries:,} matrix elements.")
    if args.recipe:
        args.recipe.write_bytes(gzip.compress(json.dumps(recipe,separators=(",",":")).encode(),mtime=0))


if __name__ == "__main__":
    main()
