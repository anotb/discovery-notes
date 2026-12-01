"""Exact recovery tests for the even quadratic character, with an unknown sign at zero."""
from functools import lru_cache
from itertools import combinations, product
from math import isqrt
from random import Random


@lru_cache(None)
def reference(p):
    if p < 5 or p % 4 != 1 or any(p % d == 0 for d in range(2, isqrt(p) + 1)):
        raise ValueError("Expected a prime congruent to one modulo four")
    squares = {i*i % p for i in range(1, p)}
    return tuple(0 if i == 0 else (1 if i in squares else -1) for i in range(p))


def mask_of(negative):
    return sum(1 << i for i in negative)


def correlation(word, p):
    all_bits = (1 << p)-1
    return tuple(p - 2*(word ^ (((word << shift) & all_bits) | (word >> (p-shift)))).bit_count()
                 for shift in range(p))


def reverse(word, p):
    return mask_of((-i) % p for i in range(p) if (word >> i) & 1)


def decode(c, radius, signed_sum=None):
    c = tuple(c)
    p = len(c)
    chi = reference(p)
    if radius < 0 or 4*radius*radius >= p:
        raise ValueError("Radius outside the theorem")
    if c[0] != p or any(c[i] != c[-i] for i in range(p)) or sum(c) < 0:
        raise ValueError("Malformed correlation")
    magnetization = isqrt(sum(c))
    if magnetization**2 != sum(c) or (signed_sum is not None and abs(signed_sum) != magnetization):
        raise ValueError("Invalid total row sum")
    residual = [v+1 for v in c]   # subtract p*delta - 1 and the radius correction
    residual[0] -= p + 1 + 4*radius
    measured = [sum(chi[(x-y) % p]*val for y, val in enumerate(residual)) for x in range(p)]
    negative_reference = mask_of(i for i in range(1,p) if chi[i] < 0)
    recovered = set()
    if signed_sum is not None:
        shifts = [2*signed_sum]
    elif 4*radius*radius + 2*magnetization < p:
        shifts = [0]
    else:
        shifts = [-2*magnetization, 2*magnetization]
    for shift in shifts:
        h = [2*((v+shift+p)//(2*p)) for v in measured]
        if abs(h[0]) != 2:
            continue
        flip_counts = [-h[i] // (2*chi[i]) for i in range(1,(p+1)//2)]
        if any(k not in (0,1,2) for k in flip_counts) or sum(flip_counts) > radius:
            continue
        base = negative_reference | int(h[0] < 0)
        single_pairs = []
        for i, count in enumerate(flip_counts,1):
            if count == 2:
                base ^= (1 << i) | (1 << (p-i))
            elif count == 1:
                single_pairs.append((1 << i, 1 << (p-i)))
        for selected in product(*single_pairs):
            word = base ^ sum(selected)
            if signed_sum is not None and p - 2*word.bit_count() != signed_sum:
                continue
            if correlation(word,p) == c:
                recovered.add(word)
    return recovered


def exhaustive(p, radius):
    chi = reference(p)
    base = mask_of(i for i in range(1,p) if chi[i] < 0)
    groups = {}
    words = 0
    for k in range(radius+1):
        for edits in combinations(range(1,p),k):
            for zero in (0,1):
                word = (base | zero) ^ mask_of(edits)
                c = correlation(word,p)
                words += 1
                representative = min(word, reverse(word,p))
                if c in groups:
                    assert groups[c] == representative
                else:
                    groups[c] = representative
    for c, word in list(groups.items())[::max(1,len(groups)//32)]:
        assert decode(c,radius) == {word, reverse(word,p)}
    return {"p":p, "radius":radius, "words":words, "different_correlations":len(groups)}


if __name__ == "__main__":
    c = (5, 1, -3, -3, 1)
    assert correlation(12,5) == c == correlation(14,5)
    assert decode(c,1) == {12,14,28}
    assert decode(c,1,1) == {12} and decode(c,1,-1) == {14,28}
    for p, radius in [(13,1),(29,2),(53,3)]:
        assert 4*radius**2 + 4*radius + 2 < p
        print(exhaustive(p,radius))
    rng = Random(601)
    p = 601
    chi = reference(p)
    base = mask_of(i for i in range(1,p) if chi[i] < 0)
    for radius in (6,11,12):
        word = base ^ mask_of(rng.sample(range(1,p),radius)) ^ rng.randrange(2)
        c = correlation(word,p)
        assert decode(c,radius,p-2*word.bit_count()) == {word, reverse(word,p)}
        results = decode(c,radius)
        assert {word, reverse(word,p)} <= results and len(results) <= 4
        print({"p":p,"radius":radius,"sum":p-2*word.bit_count(),"candidates":len(results)})
    polarized = base ^ mask_of(rng.sample([i for i in range(1,p) if chi[i] < 0],12))
    signed_sum = p-2*polarized.bit_count()
    assert 4*12**2 < p <= 4*12**2 + 2*abs(signed_sum)
    c = correlation(polarized,p)
    assert decode(c,12,signed_sum) == {polarized, reverse(polarized,p)}
    candidates = decode(c,12)
    assert {polarized, reverse(polarized,p)} <= candidates and len(candidates) <= 4
    print({"p":p, "radius":12, "sum":signed_sum, "two-offset test":len(candidates)})
