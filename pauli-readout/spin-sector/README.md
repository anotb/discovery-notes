# 630 lithium hydride observables from eleven readout settings

In its published 12-qubit ordering, the lithium hydride Hamiltonian has 630 nonconstant Pauli terms. Ordinary grouping needs 131 different settings to read them all. If the prepared state has two spin-up and two spin-down electrons, **14 local settings suffice to read every term as a single signed parity**. A parity is the product of the ±1 outcomes on a chosen subset of qubits. Thirteen settings cannot do this, even after trying every Pauli product with the same action on this sector. [14-setting proof](lih-optimum/) · [Archived 131-setting comparison](../)

**Eleven settings suffice when readings can be combined across settings.** The same eleven bases recover every one of the 630 nonconstant observables. Each possible bit string gets a score, and the sum of the per-setting mean scores gives the chosen observable's expectation for any pure or mixed state in the full 225-dimensional sector. The projected observables span 237 independent operators including identity. The verifier reconstructs each complete 225-by-225 complex matrix exactly. Any change to the Hamiltonian coefficients on these same words can be handled in postprocessing. [Per-observable recipes, instructions and offline verifier](energy/universal/) · [Energy scores](energy/)

**Eleven is optimal, even to recover the energy alone.** The lower bound allows an arbitrary real score for each possible bit string from each setting. Two independent implementations use the exact Hamiltonian coefficients, check all 531,441 product settings, and exclude every possible ten-setting schedule. Since the eleven-setting construction recovers each observable individually, the energy and all-observables problems have the same answer. [Proof that ten cannot suffice](energy/optimal-lower/) · [Independent verifier](energy/optimal-lower/independent/)

![The eleven local Pauli measurement settings and matched one-million-shot variance tests using eleven, twelve, fourteen and 131 settings.](lih-eleven.png)

## What changes the setting count?

| Allowed way to recover one source term | Lithium hydride, 2↑ 2↓ | Water, 5↑ 5↓ |
| --- | ---: | ---: |
| Read the original Pauli word directly | 131 | 356 |
| Also allow a quarter-turn of all X/Y axes at once | 66 | 178 |
| Allow separate quarter-turns for the two spin blocks | 34 | 92 |
| Allow any single Pauli word with the same action up to sign in the specified sector | **14** | **30–32** |

The entries use the original Jordan–Wigner orders from Bravyi et al. Each number given without a range is a proved minimum for that row. In the water range, 32 settings cover all 1,857 terms, and every possible schedule of 29 settings or fewer is excluded. With just the two spin parity strings available in addition to the quarter-turns, at least 33 settings are needed for water. The 32-setting solution also exploits the fixed electron counts on the unflipped sites. [Water proof](water-bounds/) · [Rotation comparisons](rotation-comparison/) · [Source Hamiltonians](https://arxiv.org/abs/1701.08213)

Smart and Mazziotti developed symmetry-projected measurement bases. Davis and Freericks showed how global Z rotations relate X/Y measurements and derived additional identities involving linear combinations. The quarter-turn rows above quantify particular substitutions in these archived Hamiltonians. They do not evaluate the full range of techniques in either paper. [Smart and Mazziotti](https://arxiv.org/abs/2008.06027) · [Davis and Freericks](https://www.mdpi.com/2073-8994/18/2/251)

## The same shot budget

At one million simulated shots on the neutral LiH ground state, a 14-setting estimator had **58.85% lower energy variance** than a 131-setting estimator using literal Pauli words and uniform shot allocation. Both split contributions across compatible measurements. Giving the 131-setting schedule the same access to equivalent Pauli words narrowed the reduction to **48.32%**. For water, a separately frozen 36-setting schedule gave reductions of **28.53%** and **25.02%** in those comparisons. The 32-setting water construction has its own certificate. Choosing a single representative for each term can raise variance, and leakage outside the prescribed spin sector can bias the answer. [Frozen estimators and ideal-shot calculations](shots/) · [Explicit leakage examples](scope/)

We also trained the scoring weights in the same way on the 11-, 12-, 14- and 131-setting LiH schedules, then evaluated each on the correlated ground state. With one million shots split uniformly, the respective energy variances were **1.203, 1.699, 1.012 and 0.745** in units of 10⁻⁶ Hartree². The 131-setting schedule gave the lowest variance in that test. The eleven-setting schedule requires fewer distinct instrument configurations. [Matched training, coefficients and checks](energy/variance/)

**A 32-setting schedule improved both numbers.** We chose the settings and fitted the weights on a classical training state, froze all twelve candidate schedules, then scored them on the exact neutral LiH ground state. The selected 32-setting schedule had **14.16% lower energy variance than the identically trained 131-setting reference** at one million uniformly allocated ideal shots. Root-mean-square error fell from 0.86337 to 0.79990 mHartree. None of the tested 16- or 24-setting candidates beat the reference under equal allocation. [All candidates, frozen scores and measurement instructions](energy/variance-design/)

For water, **29 settings recover all 1,857 nonconstant observables** in the five-up, five-down sector when readings from several settings can be combined. The source observables span 674 independent projected operators including identity. [Water reconstruction and per-observable formulas](water-energy/universal/)

## Replay

From this directory, the first two commands need only Python. They compare signed matrix elements on every allowed occupation state. Passing `--recipe out.json.gz` also writes a row for each source observable with its setting, measured Pauli product, and sign. In this simple recipe each term uses one representative. The shot-budget test uses the overlapping assignments in its own folder.

```sh
python replay.py ../inputs/LiHJW.txt LiH.json
python replay.py ../inputs/H2OJW.txt H2O.json
python energy/universal/verify.py --settings 11
python energy/optimal-lower/verify.py
python lih-optimum/verify.py --negative-test
python water-bounds/verify.py
python compare_rotations.py ../inputs/LiHJW.txt rotation-comparison/LiH-global-rotation.json
```

The lower-bound and rotation checkers use NumPy. The rotation checker validates the integer prices across every possible product basis. The fixed geometry, spin counts, orbital order and term lists define each problem. At 42 PennyLane LiH bond lengths the native, spin-interleaved data use 21 settings under the single-parity rule. [Native-order schedules and proof](pennylane/)
