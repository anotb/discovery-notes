# Six exact local measurement counts for molecular Hamiltonians

The 12-qubit LiH Hamiltonian needs exactly **160 local Pauli measurement settings** in its parity encoding and **208** in its binary-tree encoding. Table I of Hamamura and Imamichi reports 165 and 211, respectively, using a largest-degree-first grouping heuristic. The six results below use the original parity and binary-tree Hamiltonian files supplied by Bravyi, Gambetta, Mezzacapo and Temme. [Grouping paper, Table I](https://arxiv.org/html/1909.09119#Sx2.T1) · [Hamiltonians and original data archive](https://arxiv.org/abs/1701.08213)

| Molecule | Encoding | Nonidentity terms | Published TPB grouping | Published maximum clique | Exact minimum settings |
|---|---|---:|---:|---:|---:|
| LiH | Parity | 630 | 165 | 160 | **160** |
| LiH | Binary tree (BK) | 630 | 211 | 208 | **208** |
| BeH₂ | Parity | 1,149 | 323 | 313 | **316** |
| BeH₂ | Binary tree (BK) | 1,149 | 341 | 335 | **335** |
| H₂O | Parity | 1,857 | 495 | 482 | **488** |
| H₂O | Binary tree (BK) | 1,857 | 515 | 508 | **508** |

One setting selects an X, Y or Z measurement on every qubit. Every Hamiltonian term must be readable in at least one setting. The identity term has a known expectation of one and needs no measurement; the source paper includes it in its ungrouped term count. These minima count distinct settings. The number of circuit shots required for an energy estimate also depends on coefficients, state, covariance, target precision and shot allocation. Entangled readout is a separate measurement model. [Published measurement model](https://doi.org/10.1038/s41534-020-0284-2)

## Why the counts are exact

Each certificate supplies full local settings covering every source term, and an integer-weighted list of terms that forces the stated lower bound. A setting has a capacity of one or two weight units. Two terms can share a setting exactly when their nonidentity letters agree at every shared position. Pairwise-compatible terms have a common setting, obtained by filling each wire with its specified letter.

The verifier rejects any compatible pair that exceeds capacity, and any compatible triple. Since weights are positive integers and capacity is at most two, these checks prove the capacity constraint for every possible setting. Dividing total weight by capacity gives a lower bound on the number of settings. For H₂O parity, the bound is `975/2 = 487.5`, so any cover needs **at least 488**. The supplied 488 settings attain it. For BeH₂ parity the weighted bound is 316 even though the paper’s maximum clique is 313. For the four other rows, the certificates themselves exhibit pairwise-incompatible cliques at the optimum. [Six certificates](certificates/)

## Checking the input convention

The comparison uses the original `*Parity.txt` and `*BinaryTree.txt` files directly. An independent reconstruction starts with the same archive’s `*JW.txt` table. Number the letters left to right from zero and process controls `j` in increasing order. For parity, apply `CNOT(j,j+1)`. For binary tree, apply `CNOT(j,j | (j+1))` when the target is in range. Here `|` is bitwise OR. Conjugating each signed Pauli by those gates reproduces every original support exactly; the largest signed coefficient discrepancy across the six files is `4.55 × 10⁻¹³`. This checks the orientation and the convention for non-power-of-two qubit counts. [Bravyi et al., equations 49–51](https://arxiv.org/html/1701.08213#S7) · [Input hashes and counts](instances.json)

## Replay

Download the original 365 KB RAR, then run the standard-library checker from this directory. It verifies the archive and per-file SHA-256 values. A negative test removes one setting from each certificate and checks that this leaves a term uncovered. [Source archive](https://arxiv.org/src/1701.08213v1/anc/TaperingPaperHamiltonians.rar) · [Checker](verify.py)

```sh
python verify.py /path/to/TaperingPaperHamiltonians.rar --negative-test
```

The archive reader uses `bsdtar`, a RAR-capable `tar`, or `7z`. You can also extract the archive first and pass the directory containing the five molecule folders.
