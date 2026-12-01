"""Independent 24-orbit integer quotient and finite-field Galois certificates."""

import json
from pathlib import Path


def face(x, y):
    return 2 * x + y


def transform(s, horizontal, vertical):
    return sum(
        1 << face(2 - x if horizontal else x, 1 - y if vertical else y)
        for x in range(3)
        for y in range(2)
        if s >> face(x, y) & 1
    )


def quotient():
    """Act on amplitudes constant on rectangular reflection orbits."""
    orbits = sorted(
        {
            tuple(
                sorted(
                    {transform(s, i, j) for i in (False, True) for j in (False, True)}
                )
            )
            for s in range(64)
        }
    )
    assert len(orbits) == 24 and sum(map(len, orbits)) == 64
    which = {s: i for i, orb in enumerate(orbits) for s in orb}
    pairs = [(face(x, y), face(x + 1, y)) for x in range(2) for y in range(2)]
    pairs += [(face(x, 0), face(x, 1)) for x in range(3)]
    q = []
    for i, orb in enumerate(orbits):
        rows = []
        for s in orb:
            both = sum((s >> a & 1) * (s >> b & 1) for a, b in pairs)
            boundary = 4 * s.bit_count() - 2 * both
            r = [0] * 24
            r[i] = 7 * (17 - 2 * boundary)
            for k in range(6):
                r[which[s ^ (1 << k)]] += 5
            rows.append(r)
        assert all(v == rows[0] for v in rows)
        q.append(rows[0])
    return q, orbits


def charpoly(M):
    """Use traces of the first n matrix powers and the exact Newton identities."""
    n = len(M)
    rows = [[(k, v) for k, v in enumerate(row) if v] for row in M]
    power = [[int(i == j) for j in range(n)] for i in range(n)]
    coeff = [1]
    traces = [0]
    for k in range(1, n + 1):
        power = [
            [sum(z * power[i][col] for i, z in row) for col in range(n)] for row in rows
        ]
        traces.append(sum(power[i][i] for i in range(n)))
        total = sum(coeff[k - j] * traces[j] for j in range(1, k + 1))
        assert total % k == 0
        coeff.append(-total // k)
    return coeff[::-1]


def trim(a, p):
    a = [u % p for u in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def rem(a, b, p):
    a = trim(a, p)
    z = pow(b[-1], -1, p)
    while len(a) >= len(b):
        off = len(a) - len(b)
        lead = a[-1] * z % p
        for i, v in enumerate(b):
            a[off + i] = (a[off + i] - lead * v) % p
        a = trim(a, p)
    return a


def gcd(a, b, p):
    while b:
        a, b = b, rem(a, b, p)
    return trim([v * pow(a[-1], -1, p) for v in a], p)


def multiply(a, b, m, p):
    v = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            v[i + j] += x * y
    return rem(v, m, p)


def power(a, e, m, p):
    out = [1]
    while e:
        if e & 1:
            out = multiply(out, a, m, p)
        a = multiply(a, a, m, p)
        e >>= 1
    return out


def irreducible(m, p, factors):
    """Rabin test, given the distinct prime divisors of the polynomial degree."""
    deg = len(m) - 1
    x = [0, 1]
    cur = x
    for i in range(1, deg + 1):
        cur = power(cur, p, m, p)
        if i in [deg // v for v in factors]:
            a = cur + [0] * max(0, 2 - len(cur))
            a[1] -= 1
            if gcd(m, trim(a, p), p) != [1]:
                return False
    return cur == x


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    M, orbits = quotient()
    f = charpoly(M)
    assert irreducible(trim(f, 31), 31, (2, 3))
    fp = trim(f, 233)
    lin = [82, 1]
    assert rem(fp, lin, 233) == []
    # monic synthetic division by x+82:
    q = [0] * (len(fp) - 1)
    q[-1] = fp[-1]
    for i in range(len(fp) - 2, 0, -1):
        q[i - 1] = (fp[i] - 82 * q[i]) % 233
    assert (
        (82 * q[0] - fp[0]) % 233 == 0
        and gcd(q, lin, 233) == [1]
        and irreducible(q, 233, (23,))
    )
    report = {
        "dimension": len(M),
        "orbit_sizes": [len(o) for o in orbits],
        "trace": -f[-2],
        "characteristic_coefficients_constant_first": f,
        "mod31_degrees": [24],
        "mod233_degrees": [1, 23],
        "mod233_linear_root": 151,
        "mod233_squarefree": True,
    }
    path = Path(__file__).with_name("quotient.json")
    assert report == json.loads(path.read_text()), (
        "Recomputed certificate differs from quotient.json"
    )
    print(
        "orbit quotient:",
        len(orbits),
        "dimension, trace",
        -f[-2],
        "; mod 31 irreducible; mod 233 squarefree factors 1+23, root 151.",
    )
