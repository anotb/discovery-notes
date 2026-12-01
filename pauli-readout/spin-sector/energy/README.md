# Exact LiH energy readout in 11 local Pauli settings

The original 12-qubit Jordan–Wigner lithium-hydride Hamiltonian requires **exactly eleven local Pauli settings** to recover its energy for every state with two spin-up and two spin-down electrons. Eleven settings reconstruct every projected matrix entry from the published coefficients. A separate lower bound excludes ten settings even with arbitrary real scores assigned to all outcomes. [Original Hamiltonian paper](https://arxiv.org/abs/1701.08213) · [Eleven-setting scores](scores-11.json) · [Optimality proof and two checkers](optimal-lower/)

The obstruction also applies to nonlinear classical postprocessing of exact outcome frequencies from a fixed set of bases. The outcome operators span a real space containing the identity. If the projected energy operator lies outside that space, subtract its orthogonal projection onto the space to get a nonzero traceless operator D. The two states I/225 ± εD are valid for sufficiently small positive ε. They give identical outcome frequencies in all the chosen bases, yet their energies differ. Thus no function of those frequencies could return the correct energy for both.

The related 14-setting optimum applies when every source term must be recovered from one signed Pauli representative. Here each setting contributes a function of its measured 12-bit outcome. Adding those contributions across settings recovers the energy. The certificate bounds the number of distinct bases; shot requirements depend on the state, score variances and allocation. [Fourteen-setting result and its assumptions](../lih-optimum/README.md)

An independent construction also gives a separate formula for each of the 630 nonidentity source observables using the same eleven bases. This allows all the source coefficients to be changed after measurement. In a separate one-million-shot simulation with fitted outcome scores, the eleven-setting schedule had greater energy variance than the fourteen-setting schedule. [Individual observable formulas and independent matrix check](universal/README.md) · [Shot-noise comparison](variance/README.md)

## Use the measurement recipe

For each of the eleven strings in `settings`, measure each qubit along the stated X, Y or Z axis. Characters are indexed from zero on the left. Encode the measured outcome as an integer `y` with bit `i` set if qubit `i` returned eigenvalue −1. Average the scores of repeated outcomes separately for each setting, then **sum those eleven averages**.

Each row `[k, x, u, v]` in `score_terms` contributes to setting `k`. Let `z` be the mask of the positions measured along Z in that setting. If `(y & z) == u`, add `v / D` for even parity of `y & x`, or subtract it for odd parity. The common denominator is **D = 5,000,000,000,000,000,000,000**. Summing the applicable rows gives the score. For example, setting 0 with all eigenvalues +1 has score **−12648424968204764096377 / 5000000000000000000000**. [Executable scoring function](verify.py)

A second exact recipe uses twelve settings and a different outcome score. To use it, select its certificate with `--certificate scores-12.json`. [Twelve-setting scores](scores-12.json)

## Verify

From this directory, run the following with Python 3.10 or newer. The standard-library verifier tabulates all 45,056 setting/outcome scores, transforms each table to its Pauli expansion, and accumulates the exact complex matrix on all 225 sector basis states. The default check compares its 50,625 entries to the digest derived from the original Hamiltonian.

```sh
python verify.py
python verify.py --score 0 0
```

For an independent comparison against the raw coefficients, extract the original `TaperingPaperHamiltonians/LiH/LiHJW.txt` from the authors’ archive. Supply that file as the positional argument. The verifier checks the source digest, reads all 631 coefficients, and compares real and imaginary parts for every matrix entry using integer arithmetic. The source SHA-256 is `f31e5a83b8f2f1ed0583bc58c16b132eecc8f10cb18a865d2582befce8888b2d` as archived, or `204345ef1549387b51675825541d565e740d210029f0ae105f84c5ce210138b7` with LF line endings. [Authors’ coefficient archive](https://arxiv.org/src/1701.08213v1/anc/TaperingPaperHamiltonians.rar)

```sh
python verify.py /path/to/TaperingPaperHamiltonians/LiH/LiHJW.txt
```

## A shorter lower-bound proof

A shorter argument gives a lower bound of eight settings. Each of 117 tests takes a signed sum of entries of the sector matrix. Start with a transition from occupation string `s` to `s xor x`. Exchange the occupied and empty sites in one or more disjoint pairs within each spin block, doing the same to both ends of the transition. Add or subtract the resulting entries according to the parity of the number of exchanges. The checker verifies that each signed sum is nonzero for the original Hamiltonian. Any exact reconstruction must therefore have a setting contributing to every test. [Test states, exchange pairs and integer weights](lower.json)

Every real outcome function of one setting is a linear combination of measured Pauli parities. For a parity to contribute to the real part of a tested transition, it must flip exactly the sites in `x` and have an even number of Y factors there. An exchange of two flipped sites cancels their contribution unless one site uses X and the other uses Y. An exchange of two unflipped sites cancels it unless the setting measures Z on at least one of them. These conditions bound the total test weight any setting can contribute to, independent of the chosen scores.

The 117 tests have total weight **7,395,278**. The maximum any one of the 531,441 local Pauli settings can cover is **1,000,003**. Seven settings can cover at most 7,000,021. The standard-library checker evaluates the source contrasts and the setting weights with exact arithmetic. [Lower-bound checker](lower.py)

```sh
python lower.py /path/to/TaperingPaperHamiltonians/LiH/LiHJW.txt
```
