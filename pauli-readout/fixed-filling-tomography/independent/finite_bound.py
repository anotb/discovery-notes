"""Finite lower bounds on the number of settings for fixed-occupation tomography."""

import argparse
from math import comb


def choose(n, k):
    return 0 if k < 0 else comb(n, k)


def bound(m, k, r):
    u, ell = k + r, k - r
    a = comb(u, 2*r) * comb(2*r, r)
    dim = comb(m, 2*r) * comb(2*r, r) * (
        comb(m-2*r, ell) - choose(m-2*r, ell-1)
    )
    rank = comb(m, u) - choose(m, ell-1)
    assert dim*(m-u+1) == comb(m, u)*a*(m-u+1-ell)
    return u, a, dim, rank, (dim+rank-1)//rank


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("m", nargs="?", type=int, default=7)
    parser.add_argument("k", nargs="?", type=int, default=3)
    args = parser.parse_args()
    if not 1 <= args.k <= args.m//2:
        parser.error("Use 1 <= k <= m/2, exchanging particles and holes if needed.")
    assert bound(7,3,2) == (5, 30, 420, 20, 21)
    assert bound(34,3,2)[-1] == 30
    print("union size, entries per union, input dimension, rank cap per setting, lower bound")
    for r in range(args.k + 1):
        print(*bound(args.m, args.k, r))
