# Independent replay of the 100-setting LiH optimum

The archived 12-mode LiH Hamiltonian needs **at least 100 local Pauli settings under every Jordan–Wigner mode ordering**. One explicit ordering attains 100. This checker reads the frozen Pauli support, the published upper settings and the compressed clique witnesses. It independently checks the subgroup, counts the order classes in two ways, rebuilds the measurement conflicts, and verifies the upper cover. [Archived source](https://arxiv.org/abs/1701.08213) · [Upper settings](../../settings.json) · [Clique witnesses](../cliques.bin.gz)

With Python and NumPy installed, run this command from the present directory.

```sh
python replay.py --self-test
```

The complete run checked 104,520 representatives and 517,374,000 pairs in about five seconds on the tested Windows CPU. `python replay.py --smoke --self-test` samples 32 representatives while still checking the full group and order counts. The controls reject a changed bit count and a 100-term list containing compatible words. `python occupation.py` also checks 98,304 signed Pauli actions against adjacent fermionic swaps on four modes. The verifier uses Python and NumPy without a solver or compiled helper.

## How the search covers 12! orderings

With the original mode labels 0–11, the support stays invariant under permutations of {0,1,2,5}, independent permutations of {6,7,8,11}, the simultaneous swaps (3,4)(9,10), and the exchange of the two spin blocks. The checker conjugates every source word by eight generators using their action on occupation states. It enumerates the resulting 2,304-element subgroup. The grouping proof depends on the nonzero Pauli words. Physical permutation of the full Hamiltonian also carries each coefficient and its sign.

The label subgroup acts freely on the lists of distinct modes, giving 12!/2,304 = 207,900 classes. Reversing an ordering exchanges X and Y at each affected Pauli site and reverses the qubit labels, up to sign. This follows because the number of X/Y endpoints is even in every source term and a permutation preserves that count. Reversal therefore preserves the number of settings.

Among the 2,304 subgroup elements, 57 are products of six disjoint transpositions. These are the elements that can relate an ordering to its reversal. Each contributes 2⁶·6! ways to label and orient the reversal pairs. Dividing by 2,304 yields 1,140 self-reversing label classes. Burnside's count after reversal is (207,900 + 1,140)/2 = **104,520**. As an independent count, the checker enumerates the two sets of four regular positions, inserts the four exceptional labels, orients the exchanges and deduplicates reversals.

## What the witnesses prove

For each representative, the certificate selects 100 distinct terms. The checker first strips the Jordan–Wigner Z prefixes from every source term, then restores them in the proposed order. With binary Pauli coordinates (x,z), two terms conflict on at least one qubit when `(x1 & z2) ^ (z1 & x2)` is nonzero. Checking all 4,950 pairs proves that a local setting covers at most one selected term. The file uses 104,449 masks over the 288 terms with four X/Y endpoints and 71 masks over all 630 nonidentity terms.

For the upper bound, the checker applies the signed fermionic permutation to each of the 631 archived words in the supplied attaining order. It confirms that the 100 supplied full measurement settings cover every transformed word. This proves equality for the archived Hamiltonian and local Pauli measurements, allowing any permutation of its twelve fermionic modes.
