# Independent check of the 36-basis readout

The same 36 local X/Y/Z measurement settings recover all 252 real spatial-integral parameter directions in each of the 49 known spin fillings. This replay reconstructs the reference Hamiltonians from Slater determinants, and checks every projected matrix element with integer arithmetic after clearing each recipe's denominator. The 215,151,552 entries include the zero entries. Some parameter directions coincide or vanish in a particular sector.

The convention is six spin-up orbitals followed by six spin-down orbitals. Bit zero is the leftmost character of each Pauli string. In chemist notation, the two-body Hamiltonian is

$$
H_2=\tfrac12\sum_{pqrs,\sigma\tau}(pq|rs)\,
a^\dagger_{p\sigma}a^\dagger_{r\tau}a_{s\tau}a_{q\sigma}.
$$

The checker embeds the symmetric six-by-six one-body matrix into each determinant basis by deleting one occupied mode and inserting another. For two-body terms it deletes and inserts *unordered* pairs. Permutations of the occupied modes set the determinant signs. The pair matrix has a direct contribution $(ik|jl)$ and a negative exchange contribution $(il|jk)$, each conditional on the matching spins. This implements the one-half in the ordered sum. Two opposite-spin electrons in spatial orbital 0 contribute one unit of $(00|00)$; two same-spin electrons in orbitals 0 and 1 have direct and exchange diagonal coefficients +1 and −1. Both cases are explicit controls. A known nuclear or other constant energy is added classically.

## Outcome-level numerical controls

For each sector, a fixed-seed complex random state was measured in all 36 bases by rotating individual qubits and computing all 4,096 Born probabilities. Walsh sums of those probabilities give the conditional outcome scores. Their means agreed with the Slater–Condon reference for every integral direction within $1.1\times10^{-14}$. Two additional tests combined the integrals into complete Hamiltonians.

| Test | Largest absolute error over 49 sectors |
|---|---:|
| Six-site random hopping and density interaction, transformed to real orthonormal orbitals | $4.8\times10^{-14}$ in model energy units |
| Bravyi LiH integrals, Born-rule energy against reference | $1.8\times10^{-14}$ Ha |
| Bravyi LiH integral Hamiltonian against the separate archived Jordan–Wigner coefficient table, every matrix entry | $2.2\times10^{-14}$ Ha |

The lattice model uses a positive density interaction with entries $1/(1+|i-j|)$ in its site basis; it is a model control, not an ab initio molecular fit. The LiH comparison includes vacuum and full occupancy, and reconciles the scalar offset in the archived electronic Hamiltonian. Mathematical sufficiency follows from the exact integer checks. [Per-sector numerical results](results.json)

## Settings versus copies

The unmodified 36-setting outcome score for the exact LiH $(2,2)$ ground state gives $N\operatorname{Var}(\hat E)=47.1521$ Ha² under equal allocation of a large total of $N$ shots. Optimizing only the allocation for that state gives 31.8449 Ha². For comparison, an earlier LiH-specific estimator sharing coefficients across 131 literal bases gave 7.7630 Ha² under equal allocation. These are particular scores on one state. Changing the outcome scores, the state or the shot allocation changes the variance. [LiH shot benchmark](../../../spin-sector/shots/)

The result concerns the real spin-free one- and two-body **energy family**, rather than every complex, spin-resolved two-body density-matrix entry. The sector label selects the score functions; an unknown cross-sector mixture does not automatically inherit them. Thirty-six is an upper bound.

## Comparison with published readouts

Tilly et al. report **227** general-commuting groups at six spatial orbitals for their two-body RDM target. Their Appendix B uses joint measurement circuits for general commutation. McNulty, Majsak and Oszmaniec report **four** settings in their electronic-structure protocol, using fermionic Gaussian transformations and random Majorana operations before occupation readout. Neither count directly measures the cost of this single-qubit-only protocol for the same target. Neither is a basis for a numerical settings record claim here. [Tilly et al., Table I and Appendix B](https://doi.org/10.1103/PhysRevResearch.3.033230) · [McNulty et al.](https://doi.org/10.1038/s41534-025-00957-7)

## Replay

Run from this directory with Python and NumPy. The first command checks the complete archived certificate and both Hamiltonian controls. The second reproduces the LiH shot-variance test from full outcome probabilities.

```sh
python verify.py
python shot_example.py
```
