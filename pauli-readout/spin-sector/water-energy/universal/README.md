# Twenty-nine settings recover all 1,857 water observables

For the archived 14-mode Jordan–Wigner water Hamiltonian, the same **29 local measurement settings** recover the expectation of every one of its **1,857 nonidentity Pauli words** on any state with five spin-up and five spin-down electrons. Each word has its own exact rational formula. Changing the real coefficients attached to these words requires only new postprocessing of the same measurement records. [Original Hamiltonian](https://arxiv.org/abs/1701.08213) · [Ordered source words](../../../inputs/H2OJW.txt) · [Bases and per-word formulas](operators-29.json.gz)

For example, within this sector the expectation of `IIIIIIIIIXZYYX` uses three measured parities.

| Setting (zero-based) | Parity word | Coefficient |
|---:|---|---:|
| 1 | `IIIIIIIIIXIXXX` | −1 |
| 3 | `IIIIIIIIIYIYXX` | +1 |
| 13 | `IIIIIIIIIXIYXY` | +1 |

The three setting averages enter the formula separately. This use of several settings per word permits a different measurement count from a protocol requiring one signed Pauli representative per word. Twenty-nine is a sufficient count. The minimum under arbitrary cross-setting postprocessing remains open. [Fixed-energy estimator and measurement model](../README.md)

## Use and verify the formulas

From this directory, run

```sh
python verify.py
python verify.py --shot IIIIIIIIIXZYYX 1 0x0
```

The first command checks the entire packet with the Python standard library and no network access. The second also prints the contribution from one outcome. For this example, all positive measured eigenvalues in setting 1 give −1. [Verifier and scorer](verify.py)

The packet lists the 29 bases and one recipe `[D, terms]` for each archived word, including identity. A term `[k, mask, n]` contributes `n/D` in basis `k` if the outcome contains an even number of negative eigenvalues on the masked sites, and `−n/D` otherwise. The leftmost basis character is qubit zero and corresponds to the least significant outcome bit. Average the scores separately for each setting, then sum the setting averages. If a setting is sampled at random, divide its shot score by its selection probability before averaging.

## Scope of the check

The verifier applies the local Pauli matrices directly to all 441 occupation-basis states in the (5,5) sector, projects the outputs back into that sector and compares both directions of every off-diagonal transition. Signed integer arithmetic checks the real and imaginary parts of all 1,858 operator identities, each a full 441 × 441 matrix. Sparse entries omitted on both sides contribute zero. The verifier rejects a deliberately flipped coefficient sign and exhibits a discrepancy on the out-of-sector vacuum.

The formulas were constructed by grouping transitions by their flipped occupation bits. Across 290 such groups, rational solves gave exact formulas for all source columns and the additional source rank outside the measured span was zero. The 1,858 projected source words span 674 independent dimensions. The packet contains 61,803 signed parity contributions and occupies 298,082 compressed bytes. These are algebraic reconstruction guarantees. Statistical uncertainty depends on the state, choice of estimator and allocation of shots.
