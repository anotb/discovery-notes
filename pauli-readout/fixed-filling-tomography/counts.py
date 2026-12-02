"""Compute upper and lower setting counts with exact integer arithmetic."""

from math import comb


def coefficients(k, u):
    # Choose the shared sites, then which of the others occur in the row.
    r = u - k
    return comb(u, 2 * r) * comb(2 * r, r)


def lower(m, k, u):
    r = u - k
    ell = k - r
    if not 1 <= r <= k or m < max(u, 2 * k - 1):
        return 1
    upper = coefficients(k, u)
    if ell == 0:
        return upper
    # Count orientations and at least the nullity of the shared-site marginals.
    dimension = (
        comb(m, 2 * r)
        * comb(2 * r, r)
        * (comb(m - 2 * r, ell) - comb(m - 2 * r, ell - 1))
    )
    rank_per_basis = comb(m, u) - comb(m, ell - 1)
    if rank_per_basis == 0:
        return 1
    return -(-dimension // rank_per_basis)


def sufficient_size(k):
    options = [(coefficients(k, u), u) for u in range(k, 2 * k + 1)]
    best = max(a for a, _ in options)
    # For ell=0 the disjoint-flips lower bound already attains a_u.
    m = min(
        u if u == 2 * k else u + best * (2 * k - u) - 1 for a, u in options if a == best
    )
    return best, m


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    for k in range(1, 9):
        count, m = sufficient_size(k)
        assert max(lower(m, k, u) for u in range(k, 2 * k + 1)) == count
        print(
            f"k={k}: {count} settings suffice for any size and are necessary by m={m}."
        )
    for m, expected in [(6, 20), (7, 21), (8, 23)]:
        assert max(lower(m, 3, u) for u in range(3, 7)) == expected
