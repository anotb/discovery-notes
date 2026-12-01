# Full complex six-orbital 2-RDM in 62 local Pauli settings

**62 fixed product-Pauli bases recover the full complex, spin-resolved two-particle reduced density matrix** of every state with exactly two spin-up and two spin-down electrons on six spatial orbitals. All other assumptions concern the encoding and ideal measurement. The state may be mixed, entangled across the spins, or break time-reversal symmetry. The same records also recover the full one-particle density matrix. [Settings](settings.json) · [Rational score recipes](rdm.json.gz)

## What is recovered

Use Jordan–Wigner modes 0–5 for spin up and 6–11 for spin down. For sorted pairs I=(i,j), J=(k,l), define

> Γ[I,J] = ⟨a†ᵢ a†ⱼ aₗ aₖ⟩,   γ[i,k] = ⟨a†ᵢ aₖ⟩.

The operators obey the canonical anticommutation relations. Reversing either pair flips the sign, exchanging I and J conjugates the matrix element, and a repeated orbital in either pair gives zero. The fixed spin occupations force entries between unequal spin-pair blocks to vanish. Three Hermitian blocks carry all potentially nonzero entries.

| Pair type | Matrix size | Trace | Real coordinates, counting the imaginary parts |
|---|---:|---:|---:|
| Up–up | 15 × 15 | 1 | 225 |
| Down–down | 15 × 15 | 1 | 225 |
| Up–down | 36 × 36 | 4 | 1,296 |

The packet reconstructs all **1,746** real-valued coordinate observables, including the real and imaginary parts of the off-diagonals. Their projected operator span has dimension **1,674**, allowing for linear dependencies such as the contractions. The pair-normalized trace is six. With unrestricted ordered indices the trace is twelve. The 1-RDM obeys γ[i,k] = Σⱼ Γ[(i,j),(k,j)] / 3. The verifier checks this contraction for every spin-allowed coordinate and independently checks 72 direct one-body recipes.

## Why the energy schedule cannot do this

The earlier 36-base schedule measures spin-independent energy contractions. On the same (2,2) sector the full 2-RDM has 864 real-symmetric and 810 imaginary-antisymmetric operator dimensions. The energy schedule misses 145 and 498 of those dimensions respectively. Among the 1,746 canonical coordinate observables, 884 individually lie outside its span. [Energy schedule](../all-fillings/README.md) · [Exact rank audit and list of missing coordinates](baseline.json.gz)

For example, prepare either (|195⟩ + i|232⟩)/√2 or (|195⟩ − i|232⟩)/√2. The integers denote occupation bitstrings, with the least significant bit being mode zero. The two states have identical outcome probabilities in all 36 energy settings, but Im Γ[(0,1),(3,5)] is +½ or −½ respectively. The new schedule recovers that entry as **one quarter of the sum** of the parities `XXIXIYIIIIII` in setting 49 and `XXIYIXIIIIII` in setting 50.

## Reproduce and score a shot

Run these commands from this directory with Python 3.10 or newer. The verifier uses only the standard library and no network access.

```sh
python verify.py
python verify.py --shot 0,1 3,5 imag 49 0x0
```

The second command returns 1/4 for the all-positive outcome. Use a single orbital index in each argument for a 1-RDM coordinate. The scorer handles reversed pair indices, conjugation and spin-forbidden entries. The verifier constructs every physical transition independently by inserting and removing modes in sorted occupation lists. It checks every entry of all 1,818 complete 225 × 225 complex operator matrices, both imaginary signs, the traces and the contractions. [Verifier and single-shot scorer](verify.py)

Each recipe is `[I,J,component,D,terms]`, with component 0 for real and 1 for imaginary. For a term `[k,x,t,n]`, take a shot in setting k. Let y be the measured 12-bit outcome, with a 1 for eigenvalue −1, and z the mask of positions measured in Z. If `y & z == t`, add `n/D` when `y & x` has even parity, or subtract it otherwise. Average separately within each setting and sum the setting averages. Settings are zero-based. The leftmost character is mode zero. The 34,184 signed contributions are stored in a 107,459-byte packet.

## Construction and comparison

Seven local settings on a six-mode, two-electron spin block span its complex one-body observables. The first 49 twelve-qubit settings are all 7 × 7 ways to measure those local bases on the two spin blocks. A mixed-spin pair observable factors into one even one-body operator on each block, so linear combinations of the joint outcomes recover its correlations on entangled states as well. Thirteen additional simultaneous local bases complete the two same-spin pair blocks. A rational solve produces all 62-setting recipes. They can be regenerated with NumPy, SciPy and python-flint using `python construct.py settings.json replay.json.gz`. [Exact reconstruction code](span.py)

Tilly et al. report **227 general-commuting groups** for six spatial orbitals in Appendix B, Table I. Their pipeline groups 4,983 Jordan–Wigner strings by largest-degree-first coloring and uses the symmetries in their Eqs. (5)–(7), including a spin-traced target and a time-reversal relation. Here every setting is a local Pauli product and the reconstruction relies on known (2,2) occupations. The two counts refer to different measurement protocols and state promises. No optimality, first-in-literature or finite-shot advantage is claimed. Smart and Mazziotti previously used fixed symmetries to reduce local measurement tomography. [Tilly et al.](https://doi.org/10.1103/PhysRevResearch.3.033230) · [Smart and Mazziotti](https://doi.org/10.1103/PhysRevA.103.012420)
