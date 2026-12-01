# At least ten local Pauli settings for the LiH energy

On the archived 12-mode LiH Hamiltonian, at least **ten** local Pauli settings are needed to reproduce its energy for every state of the two-up, two-down electron sector in the original orbital order. A setting may assign an arbitrary real score to each outcome of its twelve measurements. The upper certificate achieves eleven. Both statements use the Hamiltonian’s numerical coefficients. [Eleven-setting energy reconstruction](../README.md) · [Source Hamiltonian](https://arxiv.org/abs/1701.08213)

Run `python verify.py` with Python 3.10 or newer and NumPy. The checker reconstructs the exact archive from included Pauli words and decimal coefficients, checks its digest, evaluates each witness on the Hamiltonian, and prices all 531,441 local settings. The lower bound uses exact integer arithmetic. [Offline checker](verify.py) · [Simpler eight-setting lower bound](../lower.py)

## Necessary tests for an energy estimator

Every real score of a measurement outcome has a Fourier expansion in products of the individual qubit outcomes. Its observable therefore lies in the real span of all Pauli subwords of the setting. Suppose a real linear functional on sector observables takes a nonzero value on the Hamiltonian. At least one chosen setting must contain a subword on which that functional is nonzero.

To construct such a functional, fix a flip mask `x` and a valid occupation `b` for which `b XOR x` is also in the sector. Read the real part of the matrix entry at this transition. Pick disjoint pairs of occupied and unoccupied sites within each spin block, with the two sites either both inside `x` or both outside it. Swapping the occupations of a pair preserves the sector and the validity of the transition. Take the difference or sum under each of the selected swaps. The checker finds a starting occupation for which this signed sum of Hamiltonian entries is nonzero, using the original decimal coefficients as exact rationals.

For a setting to detect a resulting contrast, its axes must be X or Y throughout the flip mask. The number of its Y axes in that mask must be even because the functional reads real entries. For an internal pair, a difference requires an odd number of Y axes on the pair and a sum requires an even number. For an external difference, at least one of the two axes must be Z so that a spectator sign can change. The pairs are disjoint. The checker evaluates these conditions directly for every setting. [Functional definitions](functionals.txt.gz)

## The finite exclusion

The verifier checks that each physical setting's detected contrasts are a subset of those detected by its assigned retained setting. It also tests the exact incidence of every retained setting. A putative small cover can therefore use the retained settings. This reduction applies to the necessary contrast tests; passing every test alone does not supply an energy estimator. [Retained incidence rows](settings.bin.gz) · [Dominance mapping](dominating.bin.gz)

At any branch, assign nonnegative integer weights to the contrast tests still unmet. If the remaining tests have total weight W, every allowed setting detects weight at most C, and `k` slots remain, a branch closes when `W > kC`. A setting with weight less than `W − (k−1)C` can be discarded. The verifier then selects an unmet contrast and splits on every remaining setting that detects it. The 1,177 signed contrasts give 1,596 retained hit patterns. The 36 first-level cases close in 1,205 proof nodes and 1,323 exact integer pricing checks, excluding every nine-setting proposal. [Integer branch certificate](proof.json.gz)
