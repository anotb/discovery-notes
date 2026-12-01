# The global minimum is 100 local Pauli settings over every orbital ordering of this LiH instance

For the archived 12-mode Jordan–Wigner Hamiltonian of lithium hydride, the minimum over **all 479,001,600 permutations of the fermionic modes** is **100 product-Pauli measurement settings**. The original ordering needs 131. One exchange of two spatial orbitals achieves 100, and even allowing the two spin blocks to interleave cannot improve that count. The comparison uses every nonconstant term in this particular untapered Hamiltonian. A setting chooses one of X, Y and Z independently on each of the 12 qubits. [Source Hamiltonian, Bravyi et al.](https://arxiv.org/abs/1701.08213) · [131-setting certificate in the original ordering](../../README.md) · [100-setting construction](../settings.json)

## Replay from a fresh clone

From this directory, run the following command with Python 3.10 or later. It uses the standard library and the files in the repository.

```sh
python verify.py
```

The checker verifies the input support, all generators of the reduction, every clique and the matching upper bound. It also substitutes a distinct compatible term into three valid 100-term witnesses and checks that the corrupted witnesses fail. A different verifier reconstructs the Jordan–Wigner parity strings and enumerates the orbits separately. [Python checker](verify.py) · [Independent verification](independent/) · [Compressed witnesses](cliques.bin.gz)

## Upper and lower bounds

The order `0,1,4,3,2,5,6,7,10,9,8,11` lists the original mode labels in new position order, with the leftmost Pauli letter numbered zero. In that ordering the 100 supplied settings cover all 630 nonidentity terms. Two Pauli words cannot share a setting if they prescribe different nonidentity axes on any qubit. For every representative ordering, the lower certificate exhibits **100 distinct words, each conflicting with every other word in that list**. At most one can be covered by a single setting. Across 104,520 representatives this gives 517,374,000 unordered pair checks. [Ordered Pauli support](../../inputs/LiHJW.txt) · [Winning settings](../settings.json)

## Why the ordering changes the Pauli words

An adjacent fermionic mode exchange acts as SWAP times controlled-Z on the occupation basis. Represent a Pauli word up to phase by binary masks `(x,z)`, with X encoded by `(1,0)`, Z by `(0,1)` and Y by `(1,1)`. Retain original mode labels temporarily and let Γ connect each pair whose relative order changes. Each reversed pair contributes one controlled-Z, which toggles each endpoint’s Z bit by the other endpoint’s X bit. The transformed masks in these coordinates are therefore `(x, z XOR Γx)` over the binary field. The last step permutes both masks into the new site order. That common relabeling preserves every pairwise conflict. At a fixed ordering, words `a,b` conflict precisely when `(x_a AND z_b) XOR (z_a AND x_b)` has at least one set bit. The verifier compares the mask formula with repeated adjacent fermionic swaps on all 631 words at three representative orderings.

## Why 104,520 representatives cover all 12! orders

1. **Relabelings of the source support.** Set A = {0,1,2,5} and B = {6,7,8,11}. Use the three adjacent transpositions within each listed set, the simultaneous swaps (3 4)(9 10), and global spin exchange `i ↦ i+6 modulo 12`. For each of these eight generators, the verifier applies the physical fermionic permutation to every source word, including identity, and checks equality with the entire original support. Composition then gives a subgroup of order `4! × 4! × 2 × 2 = 2,304`, also confirmed by explicit group closure. The elements can permute coefficients. Every coefficient in the archive is nonzero, and a fermionic permutation is a Clifford bijection on the Pauli words up to phase. Coverage thus depends only on which words occur. Relabeling an ordering by this group gives the same attainable setting counts.
2. **Reversing an ordering.** The inversion graphs for a list and its reverse are complementary on distinct pairs. Their difference on `z_i` is the parity of all `x_j` with `j ≠ i`. The 631 input words have X/Y weights 0, 2 or 4, so that parity equals `x_i`. Reversal consequently exchanges X and Y at every site, with the final common site permutation understood. Both operations preserve compatibility and carry each setting into another allowed setting.
3. **Enumeration and multiplicities.** Replace the labels in A by 0, those in B by 1, and the four labels 3,4,9,10 by 2,3,4,5 respectively. Lexicographic distinct multiset permutations give 831,600 strings. Keeping the least image under spin exchange and the simultaneous swaps gives 207,900 source-label orbits. Every such orbit has 2,304 fully labeled orders because a label permutation fixing a complete ordered list must fix every label. Reversal pairs 206,760 of these label orbits and fixes 1,140. There are therefore `206,760/2 + 1,140 = 104,520` final representatives. The total coverage is `103,380 × 4,608 + 1,140 × 2,304 = 479,001,600`. The checker reconstructs these counts while reading the witnesses.

## Certificate and data identity

The concatenated records in the gzip file follow the above representatives in lexicographic type-string order. Inside each representative the A labels appear in increasing order, as do the B labels. A tag byte 0 is followed by a 36-byte mask over the 288 source words with X/Y weight four. A tag byte 1 is followed by a 79-byte mask over all 630 nonidentity source words. Source order within each list is preserved. Bit zero is the low bit of the first byte. Exactly 100 bits are set. There are 104,449 records of the first type and 71 of the second. The submitted witnesses suffice to verify the claim independently of the greedy search that found them.

| File or payload | SHA-256 |
| --- | --- |
| Original `LiH/LiHJW.txt` archive member, words and coefficients | `f31e5a83b8f2f1ed0583bc58c16b132eecc8f10cb18a865d2582befce8888b2d` |
| Ordered words only, ASCII, LF ending each line | `3f8297cca8a8c23bdf0aa27645233f60ec2bdd5140e0681d5682292bf448546b` |
| Gzip certificate, 1,153,059 bytes | `fcd2d21a1646b04ff1b89ae6876f142a5a0e24974cc6d0c5dbef9aff8cee5e8c` |
| Uncompressed records, 3,870,293 bytes | `e9a7fa49f3d3f1f2180086f2fd9fa86750fdfe76303eaac0b30f9e31aaf5fa92` |

The ordered source has 631 distinct Pauli words, one of which is the identity. This measurement count concerns exact term coverage by product-Pauli settings for the specified Hamiltonian geometry and orbital basis. Optimizing state preparations or energy-estimation variance defines a different objective. [Original ancillary archive](https://arxiv.org/src/1701.08213v1/anc/TaperingPaperHamiltonians.rar) · [Input manifest](../../inputs/manifest.json)
