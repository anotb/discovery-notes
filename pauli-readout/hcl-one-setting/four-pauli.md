# Four Pauli settings are necessary and sufficient for neutral HCl

For the archived 20-qubit hydrogen chloride Hamiltonian, four fixed local Pauli measurement settings recover the energy of every state with nine electrons of each spin. The settings use one axis for each ten-orbital spin block: **ZZ, ZX, XZ and XX**. Any three settings leave at least **23.124016545 millihartree** of worst-case energy error, even with exact outcome probabilities. The state can be mixed or entangled across the two blocks.

Hamamura and Imamichi’s Table I lists 906 tensor-product bases for reading the 4,427 original Jordan–Wigner terms, including identity. The four settings here recover their weighted sum using the known spin occupations. Arbitrarily changing the source coefficients can destroy the identities used below. [Hamiltonian source and basis](https://arxiv.org/abs/1701.08213) · [Published measurement comparison](https://arxiv.org/abs/1909.09119)

## What each shot measures

There is one vacant orbital in each block. Write $|i\rangle$ for the determinant with a hole at orbital $i$, in the computational basis of that block. The real symmetric matrices have basis

$$D_i=|i\rangle\langle i|,\qquad R_{ik}=|i\rangle\langle k|+|k\rangle\langle i|\quad(i<k).$$

In a Z setting, $(1+z_i)/2$ reads $D_i$. In an X setting, $x_i x_k$ reads $R_{ik}$. Indeed, flipping $i,k$ exchanges the two indicated hole positions. On any other hole position it leaves the one-hole sector. Products of these scores across spin blocks read the corresponding tensor products for arbitrary joint states.

The verifier constructs the 100-by-100 Hamiltonian directly from all archived decimal coefficients. It builds a second matrix from 100 terms of type $D\otimes D$, 170 of type $D\otimes R$, 170 of type $R\otimes D$, and 593 of type $R\otimes R$. All 10,000 entries match as integers with a common denominator. For example, every rectangle of distinct up and down hole positions obeys $H_{ij,kl}=H_{il,kj}$. Reality of the Hamiltonian alone would not imply this relation.

This structure holds for the usual nonrelativistic, spin-conserving Coulomb Hamiltonian in **real spatial orbitals, with the Jordan–Wigner modes ordered in contiguous spin blocks**. Same-spin terms act on just one hole block, and their total Hamiltonian there is real symmetric. Opposite-spin electron repulsion is a sum of products of real spin densities: orbital products $\phi_i(r)\phi_k(r)$ are symmetric in $i,k$, so the one-body operators in each factor can be written using $n_i$ and $a_i^\dagger a_k+a_k^\dagger a_i$. In a one-hole block these are real symmetric, including the occupation-order signs in their matrix elements. Consequently the four settings suffice at any orbital count when there is one hole per spin. The same statement holds with one particle instead of one hole in either block, using $(1-z_i)/2$ for a particle projector. Additional modes at other fillings generally require different scores.

## Why a third setting cannot replace the fourth

Restrict each hole to positions 0 and 1. Each spin block now supplies one logical qubit, with computational basis defined by the two possible hole positions. All other physical qubits are fixed. A Pauli measurement on this pair samples at most one logical axis. If either physical axis is Z the outcome operators are diagonal. If both are transverse, their only nonconstant surviving Pauli parity is their product. XX and YY give logical X, and XY and YX give logical Y up to a sign. Measuring the fixed spectators supplies only scalar factors.

Thus a physical setting on the twenty qubits supplies at most one two-body logical Pauli correlation. The exact coefficients $\mathrm{Tr}(P H_{\mathrm{restricted}})/4$ of four such correlations are

| Logical correlation | Coefficient (hartree) |
| --- | ---: |
| XX | 0.04510769739927236 |
| XZ | 0.023124016545187028 |
| ZX | 0.023124016545187028 |
| ZZ | 1.79945150754639917 |

For any schedule of three fixed local Pauli settings, choose an absent correlation $P$ from this table. The valid states $(I_4+P)/4$ and $(I_4-P)/4$ have identical joint outcome distributions for every setting in that schedule. Their expected energies differ by twice the absolute value in the table. Any estimator therefore has worst-case absolute error at least 0.023124016545187028 hartree, including estimators that use the entire joint distribution nonlinearly. The argument concerns Pauli axes. More general single-qubit measurement axes give access to other linear combinations.

## Replay and score a shot

From the experiment folder run the following with Python 3. The optional export records the exact coefficients as integers with a common denominator.

```sh
python four_pauli.py --write-scores scores.json
```

Each row in a setting's score list is an up-block label, a down-block label and an integer numerator. A singleton label calls for the indicated hole projector. A two-index label calls for the product of those X outcomes. Multiply the two factors by the numerator, sum the rows and divide by the recorded denominator. `outcome_score` implements this rule. The energy estimate is the sum of the four separate sample means, one from each setting. Copy counts, uncertainty and robustness to state leakage depend on the experiment.
