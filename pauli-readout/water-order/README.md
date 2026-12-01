# Exact water readout minimum over shared spatial orders

The 14-qubit Jordan–Wigner water Hamiltonian from Bravyi et al. needs **356** local Pauli settings in its original order. The exact minimum across the **5,040 orders that apply the same spatial permutation to both seven-mode spin blocks is 322**. That saves 34 settings on the same 1,857 nonidentity Pauli terms. The certificate covers this shared-permutation family within the 14! possible fermionic mode orders. It counts settings that assign one of X, Y or Z to each qubit. [Original-order certificate](../certificates/H2OJW.json) · [Source Hamiltonian archive](https://arxiv.org/src/1701.08213v1/anc/TaperingPaperHamiltonians.rar)

One optimal construction uses new-to-old mode order `(0, 1, 5, 3, 2, 4, 6, 7, 8, 12, 10, 9, 11, 13)`. The file lists all 322 settings. [Construction](settings.json)

## Why 321 settings cannot suffice

Applying adjacent fermionic swaps transforms the Pauli support into each new order. The support is invariant under the simultaneous orbital swaps `(0 1)`, `(0 4)`, and `(5 6)`. Reversing both spin blocks acts as wire reversal and local X/Y exchanges, which preserve compatibility. These symmetries leave 210 representatives, each covering 24 of the 5,040 orders.

For 208 representatives, the certificate gives 322 pairwise incompatible Pauli terms. One setting covers at most one of those terms. For each of the other two representatives, it gives nonnegative integer term weights totaling **321,333,316**. A compatible subset can cover weight at most **1,000,000**. Therefore 321 settings can cover at most 321,000,000 of the required weight. At least 322 settings are needed. [Lower certificates](lower-certificate.json.gz)

## Verify

From the root of the Pauli readout package, run with Python 3.10 or newer and assertions enabled. The checker uses the standard library.

```text
python water-order/verify.py
```

The checker rebuilds the symmetry classes from all 5,040 permutations, verifies each clique and integer packing, and checks both the 356- and 322-setting covers. To additionally check the original numerical file, pass `--original PATH/TO/TaperingPaperHamiltonians/H2O/H2OJW.txt`. The raw file SHA-256 is `6b2fb26912eca561e89492478575d2ff789c7b7a5a087823609585b79dc4aaa6`. The checker also pins the included coefficient-free support and, with `--original`, compares it against the full list of nonzero terms in the raw file. [Included support](../inputs/H2OJW.txt)
