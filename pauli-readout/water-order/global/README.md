# Water needs at least 322 local Pauli settings in every Jordan–Wigner ordering

The minimum for the archived 14-mode water Hamiltonian is **322** over **all 87,178,291,200 permutations** of the fermionic modes. The original ordering needs 356. A common reordering of the two spin blocks attains 322, and the lower bound also covers arbitrary interleavings, independent choices within each block, and every other ordering. The 34-setting reduction is 9.55% of the original count. It concerns the number of distinct local measurement bases used to cover all 1,857 nonconstant words. [Original Hamiltonian](https://arxiv.org/abs/1701.08213) · [Original-order certificate](../../certificates/H2OJW.json) · [322-setting construction](../settings.json)

## Replay

From this directory, run with Python 3.10 or later and a C++17 compiler on PATH.

```sh
python verify.py --threads 3
```

The Python launcher builds the C++ checker in a temporary directory. On Windows, use a Visual Studio Developer Command Prompt or specify a precompiled checker with `--replay PATH`. Three cores of a Ryzen 9 9950X3D replayed the prefix proof in 112 seconds using MSVC with AVX2. Terminal verification took another 2.3 seconds. The three compressed certificates total 341,277 bytes. The proof uses integer operations throughout. [Launcher and terminal verifier](verify.py) · [Prefix checker](replay.cpp)

## Upper bound

In new-position-to-old-label convention, one optimal order is `0,1,5,3,2,4,6,7,8,12,10,9,11,13`. A measurement setting specifies X, Y or Z on each qubit. A Pauli term can be measured in a setting when all its nonidentity axes agree with that setting. The verifier conjugates every source word by adjacent fermionic swaps and checks that the 322 supplied settings cover all nonconstant terms. [Winning settings](../settings.json) · [Ordered source support](../../inputs/H2OJW.txt)

## Lower bound from prefixes shared by many orderings

Two words that prescribe different nonidentity axes on one site cannot share any setting. A set of 322 pairwise conflicting terms therefore requires 322 settings. The certificate usually identifies these terms while part of the orbital order is still unspecified.

**Source symmetry.** Independent permutations within each of `{0,1,4}`, `{5,6}`, `{7,8,11}` and `{12,13}` preserve the source support under fermionic permutation. Global spin exchange, adding seven modulo fourteen to every label, preserves it too. The verifier explicitly applies the generating swaps to all 1,858 source words, including identity, and checks group closure of order 288. Physical fermionic permutations biject the Pauli words up to phase. Coefficients may move between words. Support equality suffices for term coverage because all coefficients are nonzero. Represent each order by one whose first label is in the first spin block and whose labels within each of the four interchangeable sets appear in increasing order.

**Permanent conflicts.** Write a Pauli word as binary masks `(x,z)`. At each site, labels X, Z and Y correspond to `(1,0)`, `(0,1)` and `(1,1)`. An orbital exchange acts on its two qubits as SWAP times controlled-Z. Retaining original labels, a full orbital permutation thus changes the masks to `(x, z XOR Γx)`, where Γ records the pairs whose order is inverted. A common site permutation then puts all words in their physical output positions.

Fix a prefix and complete it for the moment with the unused labels in increasing order. For two baseline words `(x,z)` and `(y,w)`, the coordinate-wise mismatch is `r = (x AND w) XOR (y AND z)`. Every remaining choice of suffix changes only inversions between two suffix sites. Toggling the inversion on sites `i,j` changes mismatch bits at both endpoints by the same bit `x_i y_j XOR y_i x_j`. Three sufficient reasons therefore make a baseline conflict permanent:

1. A mismatch is present on a fixed prefix site.
2. The total number of mismatches is odd, since a suffix inversion changes zero or two bits.
3. Every nonzero pair `(x_i,y_i)` on the suffix has the same value. Then all the determinants vanish, and any existing mismatch persists.

Whenever the verifier finds 322 terms satisfying a sufficient reason for every pair, that entire prefix cylinder is certified. Otherwise the transcript can branch on the next mode. A branch's multiplicity is the number of still-unused actual labels in the selected interchangeable set, doubled at the first site for spin exchange. A certified depth-`d` prefix also covers every permutation of its `14−d` remaining modes. The checker reconstructs the entire disjoint tree and checks the labeled multiplicities.

Across 3,563,452 tree nodes, **2,647,765 certified prefixes cover 87,175,478,304 labeled orderings**. The remaining 9,767 canonical full orders each represent 288 labeled orders. Every branch ends in a checked certificate or an explicitly listed residual. [Compressed tree](transcript.bin.gz)

## How the residual orders close

**Equivalent orderings from conserved parities.** Let the three columns of U indicate labels 0–6, labels 7–13, and the pair `{3,10}`. Every source flip mask has even parity on each of these sets, so `Uᵀx = 0` over the binary field. For any symmetric binary 3×3 matrix M, the symmetric matrix `B = UMUᵀ` therefore satisfies `Bx = 0`. Changing the inversion graph by the off-diagonal part of B changes each Z bit by `B_ii x_i`. This is a fixed local X/Y exchange on each site with `B_ii=1`, preserving all measurement compatibility. There are 64 matrices M to choose from. A proposed switch is accepted only if the resulting pairwise precedence relation agrees with a complete ordering. The verifier checks that condition and then applies the verified source symmetries.

The saved switches send **7,751** residual canonical orders to the previously certified complement. The remaining **2,016** reduce to **267** representatives. For 258 representatives the terminal certificate lists 322 pairwise conflicting source terms. For the other nine it assigns nonnegative integer weights to source terms. The verifier prices every one of the `3¹⁴ = 4,782,969` product-Pauli settings by integer summation. If a setting covers weight at most C and the total weight exceeds 321C, at least 322 settings are necessary. In two examples the ratio of total weight to C is only about 321.3333, so the final rounding to the next integer matters. [Transport witnesses](transport.bin.gz) · [Terminal cliques and weights](terminal.json.gz)

## Data and certificate formats

The original coefficient file is `TaperingPaperHamiltonians/H2O/H2OJW.txt`, SHA-256 `6b2fb26912eca561e89492478575d2ff789c7b7a5a087823609585b79dc4aaa6`. It has 1,858 distinct words, including one identity. The verifier pins the ordered, coefficient-free support with one ASCII word per LF-terminated line. Its SHA-256 is `5032d95a7264f73a2ddb24c22f7a422a0fe76e08172c277c00a612d8e9a535f5`. The terminal source IDs index the nonidentity words in ASCII lexicographic order, starting at zero. [Original archive](https://arxiv.org/src/1701.08213v1/anc/TaperingPaperHamiltonians.rar) · [Support data manifest](../../inputs/manifest.json)

| File | Compressed bytes | SHA-256 of compressed file |
| --- | ---: | --- |
| `transcript.bin.gz` | 308,178 | `cc4fe1d0bc805825fd735175cf053e03c1722fe86974ac18c0d4161cee3c9d03` |
| `transport.bin.gz` | 8,066 | `2cfe0caea36cdb9d54ceace3299b2c31c38ecde85167537b5483b1dfe94fc21d` |
| `terminal.json.gz` | 25,033 | `154e50adf3748c80dbc021246c97f1832e13a5e837893ff4a9cf5b379a12b13c` |

The decompressed tree starts with `WAT1` and the little-endian uint32 shard count 211. Each shard starts with a uint32 length followed by one byte per tree node, in depth-first order from its canonical three-label prefix. Byte zero branches over all allowed next labels. Byte 255 lists a full residual order. Other bytes specify a deterministic priority pass for reconstructing a proposed clique, as defined in the C++ checker. The checker includes a term only after it verifies permanent conflict with every earlier term, so the search heuristic supplies no unverified lower bound. SHA-256 of the 3,564,304-byte uncompressed tree is `55dc9ad24b5bcae0a8f197605d8480c9e77595e832c9551f9f1cb525e329b9d3`.

The transport stream has one three-byte record per lexicographically sorted residual order. The first byte selects M using its upper triangle in lexicographic pair order; the next two bytes give a little-endian terminal index, or 65535 for the prefix-certified complement. The terminal JSON rows hold an ordering, a capacity and a witness. Capacity one uses a list of 322 source indices. Higher capacities use pairs of source index and integer weight.

Two independent implementations check the same result. One rebuilds the prefix tree and counts its covered orders. The other computes fermionic signs in occupation space and checks the remaining orders and the winning settings. [Independent prefix and transport replay](independent-prefix/) · [Independent terminal and construction replay](independent-terminal/)

The theorem concerns this fixed orbital basis, molecular geometry, untapered Hamiltonian and term-coverage objective. Estimation variance and total state preparations depend on additional choices.
