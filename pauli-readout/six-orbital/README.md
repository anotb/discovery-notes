# 25 local measurement settings for six-orbital electronic Hamiltonians

A single **36-setting schedule** covers every possible pair of spin occupations, including half filling and unequal populations. It uses the known spin counts when scoring the bit strings. [All 49 sectors and independent verification](all-fillings/)

For a richer target, **62 fixed local settings** recover the complete complex spin-resolved two-particle and one-particle reduced density matrices in the two-up, two-down sector, including imaginary coherences. [Settings, example and exact matrix checks](full-rdm/)

The same **25 product-Pauli bases** suffice to measure the expectation of **every real spin-independent electronic Hamiltonian on six spatial orbitals**, with arbitrary real one-electron integrals and arbitrary two-electron integrals satisfying the usual eightfold permutation symmetry, in any of the four spin sectors below. The score formulas differ by sector. A state can be pure or mixed and can have complex amplitudes. The result imposes no molecular point-group symmetry or integral threshold. [Measurement bases](settings.json)

| Electrons of each spin | Sector dimension | Independently verified integral-generator matrices |
|---:|---:|---:|
| 1 up, 1 down | 36 | 252 |
| 2 up, 2 down | 225 | 252 |
| 4 up, 4 down | 225 | 252 |
| 5 up, 5 down | 36 | 252 |

Only local X, Y and Z readouts are needed after state preparation. A single set of shot records can be rescored when any integrals change. The result concerns the real spin-free contractions needed for these energies. Complete complex, spin-resolved two-particle density matrices contain additional information. Twenty-five is an upper bound. The minimum number of settings and the variance for a particular state remain open.

## Integral convention

The twelve Jordan–Wigner modes are the six spin-up orbitals followed by the six spin-down orbitals, each indexed 0–5. Let E_pq be the sum over spin of a†_pσ a_qσ. In chemist notation the Hamiltonian used here is

> H = Σ_pq h_pq E_pq + ½ Σ_pqrs (pq|rs) [E_pq E_rs − δ_qr E_ps].

The input has 21 unique symmetric one-electron entries and 231 unique two-electron entries. A unit integral sets every member of its symmetry orbit to one. Within each unordered pair list the smaller orbital first, then list the two pairs in lexicographic order. Nuclear repulsion or another known scalar can be added to the measured electronic energy afterward.

The 252 input columns span 231 independent projected operators in the (2,2) sector. The earlier 11-setting LiH construction spans a 145-dimensional intersection with this generic family and misses 86 independent directions. For example, with only the unit integral (03|24) and its symmetry partners, the real off-diagonal matrix element between the occupation bitstrings represented by 197 and 216 is one. Their normalized plus and minus superpositions have exactly the same outcome distributions for the original 11 bases, yet their energies differ by two. The 25-setting schedule keeps those 11 and adds 14. [LiH construction](../spin-sector/energy/universal/README.md) · [Counterexample and molecular control](controls.py)

Complementing every occupation bit exchanges the one- and five-pair sectors and the two- and four-pair sectors. Conjugation by local X gates preserves all measurement axes up to signs. We generated and verified the four score tables separately. At half filling (3,3), this particular 25-setting schedule covers 187 of the 231 projected dimensions. A general half-filling measurement recipe remains open.

## Verify and score a shot

Run the following from this directory with Python 3.10 or newer. The certificate verifier and the molecular controls use only the standard library.

```sh
python verify.py
python controls.py
python verify.py --filling 2 --shot v,0,3,2,4 11 0
```

The first command independently builds every spatial integral generator using spin-summed excitation matrices E_pq. It compares all matrix elements with the rational measurement formula on each of the four sectors. The formulas were constructed separately by applying ordered products of fermionic ladder operators directly to occupation vectors. The 252 unit-integral identities imply the result for all real linear combinations.

Each sector packet contains its full generator formulas. For a term `[k,x,t,n]` with denominator `D`, measure basis `k` and encode the 12-bit outcome `y` with bit `j` equal to one for the negative eigenvalue at string position `j`. Let `z` select the sites measured in Z. Contribute zero unless `y & z == t`. Otherwise add `n/D` for even parity of `y & x`, or `−n/D` for odd parity. Average shot scores within each basis, then sum the 25 basis averages. For the energy, first multiply each integral's contribution by its coefficient. With a JSON dictionary such as `{"h,0,1":0.2,"v,0,3,2,4":1}`, `python verify.py --filling 2 --energy-shot integrals.json 0 0x45` performs that multiplication for a single shot. [One-pair packet](recipes-1.json.gz) · [Two-pair packet](recipes-2.json.gz) · [Four-pair packet](recipes-4.json.gz) · [Five-pair packet](recipes-5.json.gz)

The real-data control reads the extracted floating-point spatial integrals from the Bravyi et al. LiH archive and compares its full (2,2) matrix against the independently archived Jordan–Wigner Pauli coefficients. The maximum discrepancy is **1.34 × 10⁻¹⁴ hartree** or less. The exact integral-generator proofs themselves use integers. [Integral controls and raw matrix checksums](lih-integrals.json.gz) · [Original authors’ archive](https://arxiv.org/abs/1701.08213)

The optional rank calculation requires NumPy, SciPy and python-flint. Run `python span_rank.py --examples` for the original 11 bases and `python span_rank.py settings.json` for all 25. Set `GENERIC_SPIN_FILL=3` to check the half-filling result. Numerical pivoting proposes a submatrix; rational ranks, residuals and integer elimination determine the reported dimensions. [Rank calculation](span_rank.py) · [Direct integral generator](family.py)

## Related work

Smart and Mazziotti previously used particle-number and spin symmetry to reduce Pauli-basis tomography. Their Appendix D lists nine local settings for the full real and imaginary two-particle density matrix of a four-qubit H₂ example. Bonet-Monroig, Babbush and O'Brien give measurement schedules for fermionic reduced density matrices, including circuits that trade entangling gates for fewer settings. Zhao, Rubin and Miyake use randomized fermionic Gaussian circuits. Here the finite result is an explicit setting list and exact per-integral readout for the stated six-orbital energy family. These comparisons do not establish priority or a settings record for an identical target. [Smart and Mazziotti](https://arxiv.org/abs/2008.06027) · [Bonet-Monroig et al.](https://arxiv.org/abs/1908.05628) · [Zhao et al.](https://doi.org/10.1103/PhysRevLett.127.110504)
