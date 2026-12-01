"""Small exhaustive tests, targeted stress tests and input-validation checks."""

from collections import Counter
from itertools import combinations, product
from math import comb, isqrt
from random import Random

from reference import autocorrelation, bits_to_word, legendre_reference, recover, word_to_bits


def signed_reversal(row):
    return (-row[0],) + tuple(-value for value in reversed(row[1:]))


def test():
    for p in (7, 11, 19, 23, 43):
        chi = legendre_reference(p)
        r = isqrt((p - 1) // 4)
        base = word_to_bits(chi)
        counts = Counter()
        for m in range(r + 1):
            for S in combinations(range(1, p), m):
                mask = sum(1 << x for x in S)
                for central_bit in (0, 1):
                    word = bits_to_word(base ^ mask ^ central_bit, p)
                    profile = autocorrelation(word)
                    counts[tuple(profile[1:p // 2 + 1])] += 1
                    if p <= 23:
                        assert set(recover(profile, r)) == {word, signed_reversal(word)}
        expected = 2 * sum(comb(p - 1, m) for m in range(r + 1))
        assert 2 * len(counts) == expected and set(counts.values()) == {2}
        print(f"p={p} R={r}: {expected} words, {len(counts)} distinct profiles")

    p = 599
    r = 12
    rng = Random(2396)
    for case in range(24):
        chi = legendre_reference(p)
        original = chi.copy()
        original[0] = 1 if case % 2 else -1
        sites = rng.sample(range(1, p), r if case < 12 else case - 12)
        if case < 4:
            sites = set(sites[:6]) | {p - v for v in sites[:6]}
        for x in sites:
            original[x] *= -1
        c = autocorrelation(original)
        assert set(recover(c, r)) == {tuple(original), signed_reversal(original)}
    print("p=599 R=12: all 24 deterministic reconstructions match")

    small = legendre_reference(7)
    small[0] = 1
    good = autocorrelation(small)
    invalid = good.copy()
    invalid[-1] += 4
    assert not recover(invalid, 1)
    for p_bad, r_bad in ((15, 1), (7, -1), (7, 2), (7, True)):
        try:
            recover([p_bad] * p_bad, r_bad)
        except ValueError:
            continue
        raise AssertionError("invalid parameter accepted")
    print("Invalid inputs rejected")


if __name__ == "__main__":
    test()
