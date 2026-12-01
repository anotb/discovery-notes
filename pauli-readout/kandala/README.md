# Kandala IBM VQE local-basis case

This case extracts the exact LiH and BeH₂ qubit Hamiltonians disclosed in
Kandala et al.'s Supplementary Table S2 and independently solves the
qubit-wise-commuting local-basis set-cover problem for those terms.

| Molecule | Qubits | Pauli terms | Kandala/Gokhale TPB settings | Exact minimum local settings |
|---|---:|---:|---:|---:|
| LiH | 4 | 99 | 25 | **25** |
| BeH₂ | 6 | 164 | 44 | **41** |

The source table groups terms by tensor-product basis. The BeH₂ table has 46
formatted term boxes but 44 unique local-axis signatures: two signatures
(`ZZZZZZ` and `XZXXZX`) continue across separate boxes. Merging terms with an
identical basis gives the 44 TPB settings reported by the paper. LiH has 25
boxes and 25 unique signatures.

Kandala's methods describe applying local post-rotations to estimate each
Hamiltonian term and grouping terms that share the same post-rotations.
Gokhale et al. Table 2 cites Kandala and labels 25/44 as QWC partitions
“actually measured via ad hoc inspection.” Its separate 9/8 GC counts are
general-commuting partitions proposed by Gokhale's algorithms; they are not
local product-basis settings, and Gokhale's hardware experiment was on the
deuteron.

The observable is the electronic energy, a weighted sum of the disclosed
Pauli terms. Table S2 explicitly excludes scalar energy shifts from frozen-core
filling and nuclear repulsion; these identity offsets do not require hardware
measurements. These are the reduced, tapered Hamiltonians: LiH starts from 8
spin orbitals, treats the dressed inner Li 1s pair as filled, then uses parity
mapping and symmetry tapering to reach 4 qubits; BeH₂ starts from 10 spin
orbitals, freezes the dressed inner Be 1s pair, then tapers the 8 active
spin-orbitals to 6 qubits. Thus 99/164 are not counts for untapered full-space
fermionic Hamiltonians.

## Geometry scope

Supplementary Table S2 labels its lists only “at the bond distance.” Kandala's
main text explicitly gives the BeH₂ optimization example at `l = 1.7 Å`, but
does not attach numeric geometry metadata to each Table S2 list. Figure 3 shows
multi-distance potential-energy sweeps. This case certifies the exact disclosed
Table S2 support and does not claim a separately enumerated setting count at
every sweep point.

## Certificates and replay

[`case-data.json`](case-data.json) contains the original Pauli words and
coefficients, source TPB assignments, exact minimum covers, and lower-bound
certificates. The LiH LP dual and conflict-clique certificates both prove a
lower bound of 25. For BeH₂, the explicit conflict clique and rational LP dual
prove 40. A separate SAT reduction plus DRAT refutation proves that 40 settings
cannot cover all terms. The 40-term pairwise-incompatible clique forces one
setting per clique term; the reduction enumerates all 729 local bases, removes
only dominated choices, and encodes coverage of every remaining term. The
resulting 80-variable, 254-clause CNF and 55-addition DRAT proof are checked by
a standalone Python checker using only the standard library. The 41-setting
upper bound is the explicit cover in `case-data.json`.

From this directory, replay the checks with Python, NumPy and SciPy:

```powershell
python verify.py
```

The checker verifies the published basis assignment, the selected minimum
covers, rational lower-bound weights over all 3ⁿ local settings, and the
explicit incompatible-term cliques. Replay the independent BeH₂ infeasibility
certificate with:

```powershell
python verify_drat.py
```

`prove_beH2_no40.py` is optional proof-generation code and requires
PySAT/CaDiCaL. The checked-in CNF, DRAT trace, metadata hashes, and
`verify_drat.py` are sufficient for independent replay. The checker normalizes
CRLF to LF before hash verification so Windows checkouts work.

## Sources

- Kandala et al., [*Hardware-efficient variational quantum eigensolver for small molecules and quantum magnets*, Nature 549, 242–246 (2017)](https://doi.org/10.1038/nature23879); [arXiv:1704.05018 source](https://arxiv.org/src/1704.05018), Supplementary Table S2.
- Gokhale et al., [*Minimizing State Preparations in Variational Quantum Eigensolver by Partitioning into Commuting Families*, arXiv:1907.13623](https://arxiv.org/abs/1907.13623), Table 2.
