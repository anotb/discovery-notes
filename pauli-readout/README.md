# How many measurement settings does a molecular Hamiltonian need?

For neutral hydrogen chloride in its known spin sector, one tilted axis on all 20 qubits suffices to read the energy. With axes restricted to X, Y and Z, four settings are necessary and sufficient. The construction also gives optimal product measurements for tomography on one-hole registers. [Hydrogen chloride, proof and shot statistics](hcl-one-setting/) · [Optimal setting counts for any fixed particle number](fixed-filling-tomography/)

For the 12-qubit lithium hydride Hamiltonian in Hamamura and Imamichi's Table I, the paper bounded the number of local Pauli measurement settings between 130 and 136. **The exact answer is 131.** The corresponding answers are **202 for beryllium hydride** and **356 for water** in the same paper's Jordan–Wigner encoding. The proof uses the authors' cited Hamiltonians, including every nonconstant term. These numbers apply to those files, geometries, encodings and unrestricted product-Pauli readouts. [Original comparison, Table I](https://www.nature.com/articles/s41534-020-0284-2) · [Bravyi et al. source data](https://arxiv.org/abs/1701.08213)

| Hamiltonian | Qubits | Nonconstant terms | Published lower–upper | Exact minimum |
| --- | ---: | ---: | ---: | ---: |
| LiH | 12 | 630 | 130–136 | **131** |
| BeH₂ | 14 | 1,149 | 200–215 | **202** |
| H₂O | 14 | 1,857 | 355–380 | **356** |

One setting chooses X, Y or Z on every qubit. The resulting data can estimate each Hamiltonian term whose nonidentity letters agree with those axes. The identity always has expectation one. An upper bound is therefore just a list of settings. A lower bound has to account for every possible setting.

**On states with two spin-up and two spin-down electrons, eleven local settings recover all 630 LiH terms in the original orbital order.** Each term can use a signed linear combination of measured parities. All 631 operator identities including the identity have an exact offline check. [Recipes, fixed-shot tests and state assumptions](spin-sector/)

A separate set of **36 local settings** handles every real, spin-independent one- and two-electron Hamiltonian on six spatial orbitals with the usual integral symmetries, for all 49 possible pairs of spin occupations. The physical settings stay fixed. Postprocessing depends on the known sector and integrals. A 25-setting construction also works in four specified balanced sectors. [Generic readout formulas and independent replay](six-orbital/all-fillings/) · [25-setting construction](six-orbital/)

For LiH, 112 selected terms have weight one and another 38 have weight one half. Every full-weight term conflicts with every other weighted term. Among the half-weight terms, no three can be measured in one setting. A setting can therefore cover weight at most one. The total weight is 112 + 38/2 = 131, and the published witness here covers every term in 131 settings. The other two certificates use the same argument. Their lower bounds exceed the paper's maximum pairwise-incompatible sets. [Three proofs and independent checkers](checks/)

## Two ways to reach 100 on LiH

![The actual measurement bases for lithium hydride. The original order requires 131 rows and the orbital swap requires 100. Each column is a qubit and its color gives the measured axis.](lih-settings.png)

* **Change the orbital order.** Exchanging two spatial orbitals in both spin blocks gives an equivalent Hamiltonian whose terms require exactly 100 local settings. No ordering of the 12 fermionic modes can reduce this to 99. The proof covers all **479,001,600** permutations through 104,520 symmetry representatives. [Permutation and global optimality proof](orbital-order/)
* **Keep the original orbital order and allow one readout connection.** If a circuit may apply a CNOT on one fixed pair of qubits before local measurements, positions 3 and 9 are the unique best pair. The optimum there is also 100 settings. In one optimal schedule 64 settings use ordinary local readout and 36 use the chosen link. All 66 choices of link are certified. [Fixed-pair optima, circuits and verification](one-gate/)

These comparisons count distinct circuit settings. Repetitions per setting, achievable energy uncertainty and experimental runtime are separate quantities. The original paper also explores more general measurements allowing multiple entangled pairs.

For the 14-qubit water Hamiltonian, changing the orbital order reduces 356 settings to **322**. The construction uses the same spatial order for both spin blocks. The lower bound covers all **87,178,291,200** orderings of the 14 modes, including arbitrary interleavings of the two spins. [322-setting schedule](water-order/settings.json) · [Proof over all orderings](water-order/global/)

On the neutral four-electron LiH ground state, the two orbital orders were also compared at a fixed budget of one million ideal shots. A policy trained on the Hartree–Fock state reduced energy variance by 2.60% after the swap. Uniform shots per setting with equal coefficient sharing instead raised variance by 7.80%. These are predictions from the exact statevector. [Shot allocation and reproducible variance calculation](variance/)

## Replay

From this directory, the first command verifies the three original covers and lower bounds without an optimizer or external dependencies. The optional second command checks the same certificates by explicitly scoring every possible setting using NumPy.

```sh
python checks/check.py --self-test
python checks/exhaustive.py
```

The optional search script removes terms already covered whenever a stronger term is covered, enumerates maximal sets of compatible terms, and solves a set-cover problem. Its fractional solution supplies candidate lower-bound weights. Correctness of the published bounds is established separately by the integer checkers. [Original support hashes](inputs/manifest.json) · [Schedules and lower witnesses](certificates/) · [Search code](find_cover.py)

```sh
uv run --script find_cover.py inputs/LiHJW.txt rebuilt.json
```

## The full five-molecule comparison

The entries below use the same 15 original Hamiltonian files as Table I. A single number is the proved optimum. An interval gives a proved lower bound and a verified schedule at the upper end. Ten optima are settled here. A change in encoding changes which terms can share a single-qubit Pauli setting.

| Molecule | Jordan–Wigner | Parity | Binary tree |
| --- | ---: | ---: | ---: |
| LiH | 131 | 160 | 208 |
| BeH₂ | 202 | 316 | 335 |
| H₂O | 356 | 488 | 508 |
| NH₃ | 995–1,006 | 1,027–1,045 | 1,044–1,054 |
| HCl | 844–863 | 1,047–1,066 | 1,413 |

For ammonia parity, the paper's exhibited incompatible set had 955 terms and its cover had 1,091 settings. The new witnesses narrow that range to 1,027–1,045. For HCl in the binary-tree encoding, the scheduler reaches the published 1,413 lower bound. [Six smaller parity and binary-tree cases](encodings/) · [Larger Jordan–Wigner cases](larger/) · [Larger parity and binary-tree cases](large-encodings/)

## Other published Hamiltonians

These datasets have different term lists and are checked separately.

* In Table S2 of Kandala et al.'s 2017 hardware experiment, LiH already used the minimum of 25 product settings. The BeH₂ observable list can be covered in 41, down from 44. [Bond-distance Hamiltonians and proof](kandala/)
* For the hydrogen benchmark archived by Gokhale et al., the 28-qubit superfast Bravyi–Kitaev encoding takes exactly 25 settings. The archived algorithm reported 27. [All five named encodings](hydrogen/)
* PennyLane's deposited water, LiH and borane reference datasets have 320, 154 and 816 nonconstant settings respectively. The exact optima for these files are 314, 144 and 800. The same 144-setting result holds at all 42 deposited LiH bond lengths. The supplied samples belong to the original bases. [Dataset checks and alternative readouts](pennylane/)
