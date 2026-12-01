# Verify the three Jordan–Wigner optima

The certificate for each Hamiltonian has a list of measurement settings and a weight for selected terms. The settings cover every term in the original order, including the identity. The weights prove that every possible cover needs at least as many settings.

| Archived Hamiltonian | Weight 1 | Weight ½ | Lower bound | Settings in cover |
|---|---:|---:|---:|---:|
| LiH | 112 | 38 | 131 | 131 |
| BeH₂ | 138 | 128 | 202 | 202 |
| H₂O | 291 | 130 | 356 | 356 |

Two Pauli words can share a local measurement setting precisely when their nonidentity letters agree at every position where both have one. The checker verifies that each unit-weight word conflicts with every other positive-weight word. Among half-weight words, it connects compatible pairs and checks that the resulting graph has no triangle. Any three words covered by one setting would form a triangle. Consequently each setting covers at most one unit of weight. Summing the displayed weights gives the lower bounds. The certificate encodes the weights as 2 and 1 with denominator 2.

From the `pauli-readout` directory, this standard-library command verifies all three optima and tests that the checker rejects nine deliberately invalid proofs.

```sh
python checks/check.py --self-test
```

For a single row, append its stem, such as `LiHJW`. A second checker independently computes the integer weight covered by each possible basis using a NumPy array. It visits 531,441 settings for LiH and 4,782,969 each for BeH₂ and H₂O. It also checks the complete covers with direct letter comparison.

```sh
python checks/exhaustive.py
```

Both checkers pin the SHA-256 hash of the full ordered Pauli support from an independent download of the ancillary archive that Hamamura and Imamichi cite for their Table 1 Hamiltonians. All coefficients in these three archived files are nonzero. To verify the raw source bytes and compare every other line with the included support, extract the ancillary RAR and pass `--original-dir PATH/TO/TaperingPaperHamiltonians` to `check.py`. [Table 1 and Hamiltonian provenance](https://arxiv.org/html/1909.09119#Sx2.SSx5) · [Bravyi et al. archive](https://arxiv.org/abs/1701.08213)
