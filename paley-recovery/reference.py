"""Recover a sparsely edited Paley word from exact cyclic autocorrelation.

Uses only the Python standard library. Index 0 is the known reference center.
Return both sign words consistent with the radius promise, or an empty list.
"""

from itertools import product
from math import isqrt
from numbers import Integral


def legendre_reference(p):
    if p < 3 or p % 4 != 3 or any(p % d == 0 for d in range(3, isqrt(p) + 1, 2)):
        raise ValueError("p must be a prime congruent to 3 modulo 4")
    squares = {i * i % p for i in range(1, p)}
    return [0] + [1 if i in squares else -1 for i in range(1, p)]


def word_to_bits(word):
    return sum(1 << i for i, value in enumerate(word) if value < 0)


def bits_to_word(bits, p):
    return tuple(-1 if (bits >> i) & 1 else 1 for i in range(p))


def autocorrelation(word):
    """Return C[k] = sum_i word[i] * word[(i+k) mod p] using exact arithmetic."""
    if len(word) == 0 or any(x not in (-1, 1) for x in word):
        raise ValueError("an input sign word must consist entirely of +1 and -1")
    p = len(word)
    b = word_to_bits(word)
    mask = (1 << p) - 1
    return [p - 2 * (b ^ (((b << k) & mask) | (b >> (p - k)))).bit_count()
            for k in range(p)]


def recover(observations, radius):
    """Return every exact matching sign word with at most radius noncentral flips.

    A malformed autocorrelation returns no matches. Unsupported prime or radius
    parameters raise ValueError. The supplied sample ordering fixes the center
    and orientation of the Legendre reference.
    """
    p = len(observations)
    chi = legendre_reference(p)
    if not isinstance(radius, Integral) or isinstance(radius, bool):
        raise ValueError("radius must be an integer R ≥ 0 satisfying 4R² < p")
    radius = int(radius)
    if radius < 0 or 4 * radius**2 >= p:
        raise ValueError("radius must be an integer R ≥ 0 satisfying 4R² < p")
    if any(not isinstance(z, Integral) or isinstance(z, bool) for z in observations):
        return []
    c = [int(z) for z in observations]
    if (c[0] != p or c[1:] != c[:0:-1] or
            any(abs(z) > p or (p - z) % 4 for z in c)):
        return []

    # Subtract the character autocorrelation and the radius-dependent diagonal.
    contrast = [-4 * radius] + [z + 1 for z in c[1:]]
    root_only = word_to_bits(chi)
    singles = []
    total_flips = 0
    for x in range(1, p // 2 + 1):
        v = sum(chi[(y - x) % p] * z for y, z in enumerate(contrast))
        multiplicity = chi[x] * ((v + p) // (2 * p))
        if multiplicity not in (0, 1, 2):
            return []
        total_flips += multiplicity
        if multiplicity == 1:
            singles.append(x)
        elif multiplicity == 2:
            root_only ^= (1 << x) | (1 << (p - x))
    if total_flips > radius:
        return []

    # Each singly affected antipodal pair has two possible orientations.
    # A full exact correlation check makes this a reference implementation.
    result = []
    full_mask = (1 << p) - 1
    for choices in product((0, 1), repeat=len(singles)):
        candidate = root_only
        for x, reflected in zip(singles, choices):
            candidate ^= 1 << (p - x if reflected else x)
        for central_bit in (0, 1):
            b = candidate ^ central_bit
            if all(p - 2 * (b ^ (((b << k) & full_mask) | (b >> (p - k)))).bit_count() == c[k]
                   for k in range(1, p // 2 + 1)):
                result.append(bits_to_word(b, p))
    return result


if __name__ == "__main__":
    p = 43
    reference = legendre_reference(p)
    original = reference.copy()
    original[0] = 1
    for x in (4, 9, 37):
        original[x] *= -1
    for row in recover(autocorrelation(original), 3):
        print("Central sign", row[0], "changed sites",
              [i for i in range(1, p) if row[i] != reference[i]])
