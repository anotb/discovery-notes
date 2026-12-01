"""Independent reconstruction using python-flint and the half-trace in GF(2^299)."""

from flint import nmod_poly


def polynomial(a):
    return nmod_poly(list(a), 2)


def inverse(value, modulus):
    gcd, coeff, _ = value.xgcd(modulus)
    assert list(gcd) == [1]
    return coeff % modulus


def profiles(p):
    # Construct the two sign changes before normalizing by negating the row.
    chi = [0] + [1 if pow(i, (p - 1) // 2, p) == 1 else -1 for i in range(1, p)]
    one = chi.copy()
    one[0] = -1
    one[1] = -1
    yield [i for i, v in enumerate(one) if v == 1]
    for t in range(2, p):
        if chi[t] < 0 or t > pow(t, -1, p):
            continue
        two = chi.copy()
        two[0], two[1], two[t] = 1, -1, -1
        yield [i for i, v in enumerate(two) if v == 1]


def main():
    if not __debug__:
        raise RuntimeError('Run without -O so that all verification assertions are active.')
    p, degree = 599, 299
    cyclotomic = polynomial([1] * p)
    f, g = [v for v, e in cyclotomic.factor()[1] if e == 1]
    assert f.degree() == g.degree() == degree
    x = polynomial([0, 1])
    inverse_x = inverse(x, g)
    inverse_f = inverse(f, g)
    n_profiles = n_candidates = n_consistent = n_matches = 0

    for b in profiles(p):
        n_profiles += 1
        assert len(b) == 298
        counts = [0] * p
        for i in b:
            for j in b:
                counts[(i - j) % p] += 1
        target = [567] + [416 - v for v in counts[1:]]
        e = [target[2 * i % p] % 2 for i in range(p)]
        square = [0] * p
        ones = [i for i, value in enumerate(e) if value]
        for i in ones:
            for j in ones:
                square[(i + j) % p] += 1
        ef = polynomial(e) % f
        assert ef != 0
        sf = polynomial((a - b) // 2 % 2 for a, b in zip(target, square)) % f
        z = sf * inverse(ef * ef % f, f) % f

        # Divide the quadratic by E², then solve y²+y=z for y=C/E.
        term = ht = z
        for _ in range((degree - 1) // 2):
            term = (term * term) % f
            term = (term * term) % f
            ht += term
        if (ht * ht + ht) % f != z:
            continue
        n_consistent += 1
        for root in (ht, ht + polynomial([1])):
            cf = ef * root % f
            cg = cf.compose_mod(inverse_x, g)
            c = cf + f * (((cg - cf) * inverse_f) % g)
            if int(c(1)):
                c += cyclotomic  # The 290-element row has even augmentation.
            first = [int(c[j]) for j in range(p)]
            second = [a ^ b for a, b in zip(first, e)]
            assert first[1:] == first[:0:-1] and second[1:] == second[:0:-1]
            n_candidates += 1
            n_matches += (sum(first), sum(second)) == (290, 277)

    assert (n_profiles, n_consistent, n_candidates, n_matches) == (150, 76, 152, 0)
    print('Half-trace check: 150 profiles, 76 consistent systems, 152 candidates of even first-row parity, zero weight matches.')


if __name__ == '__main__':
    main()
