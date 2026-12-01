# Exactly eleven local Pauli settings recover the LiH energy

For the archived 12-mode Jordan–Wigner lithium hydride Hamiltonian in its original orbital order, **eleven local Pauli measurement settings are necessary and sufficient** to recover its energy for every state with two spin-up and two spin-down electrons. Each setting may assign any real number to each of its 4,096 joint outcomes. The eleven-setting construction reproduces all 50,625 complex entries of the Hamiltonian on this 225-dimensional sector. The lower certificate rules out all ten-setting choices for the actual archived coefficients. [Hamiltonian source](https://arxiv.org/abs/1701.08213) · [Winning outcome scores](../scores-11.json) · [Lower certificate](certificate.zip)

Ten settings can still give a uniformly accurate approximation. For one specific set of ten, the best possible worst-case error is exactly 1.38332068977519112 millihartree. Two states produce identical measurement probabilities and attain opposite errors. [Approximate scores and indistinguishable states](../approximate/)

## Replay both bounds

From this directory, run with Python 3.10 or later and NumPy:

```sh
python verify.py
```

The checker reconstructs the coefficient-bearing source from files in the repository and checks its SHA-256. The seven-second reference replay verified the upper-bound identity, 1,177 nonzero functionals on this Hamiltonian, 180 nonzero integer determinants, the incidence and dominance of all 531,441 allowed physical settings, and all 36 branches of the final exclusion. It uses integer arithmetic after reading the exact decimal coefficients. A second verifier reads the same compressed certificate. [Primary checker](verify.py) · [Independent checker and controls](independent/README.md)

## Why arbitrary scores still have to pass the tests

A setting specifies X, Y or Z on each of twelve qubits. Every real function of the twelve outcome signs has a Fourier expansion in products of those signs. As an observable, such a product is a Pauli word obtained by retaining some measured axes and replacing the others with identities. An estimator that combines setting expectations can therefore reproduce the energy for every sector state only if the projected Hamiltonian lies in the sum of the selected settings’ projected Pauli spans.

The proof fixes a flip mask `x` and reads the real matrix entry from occupation `b` to `b XOR x`, with both endpoints in the sector. It applies sums or differences under permutations that exchange an occupied and an unoccupied site within the same spin block. Each exchange uses two sites both inside the flip mask or both outside it. Different exchanges in a test use disjoint sites. The checker finds a starting occupation for which each saved test gives a nonzero value on the Hamiltonian. Consequently at least one chosen setting must have a subword detected by that test.

A setting capable of seeing the real transition must have X or Y on every flipped site and an even number of Y axes there. On an exchanged pair inside the flip mask, a difference requires odd Y parity and a sum requires even Y parity. On an exchanged spectator pair outside the mask, the proof uses a difference, requiring at least one Z axis so that the spectator sign can change. These rules give 1,177 ordinary requirements, each with demand one. [Earlier contrast-only exclusion](../lower-bound/README.md)

## Two transition blocks require three distinct directions each

The decisive requirements use the flip masks **39** and **2,496**, each flipping four modes of just one spin. Fix the occupations outside those four sites. Two of the four sites are occupied. The six choices form three pairs interchanged by the flip itself. Since the source is real and Hermitian, the transition and its reverse have equal real entries. One value per pair gives a vector in three dimensions.

At a fixed spectator occupation, every subword of one setting with this flip mask and a real matrix entry produces the same vector direction, up to sign. The Y axes are already fixed on the four flipped sites. Spectator Z factors change only the scalar. Over all settings there are exactly four such directions, represented by `(1,1,1)`, `(1,1,−1)`, `(1,−1,1)` and `(1,−1,−1)`.

For each flip mask, the checker forms the Hamiltonian vector at all 15 spectator occupations directly from its original coefficients. Its determinant with every pair of available directions is nonzero. These 180 exact determinants prove that every valid schedule contains at least three distinct directions for each block. It must also contain at least two settings outside each individual direction. This yields two requirements with demand three and eight with demand two. The calculation tests the energy coefficients themselves, so it applies directly to energy estimation.

## How the finite exclusion works

The verifier determines which of the resulting 1,187 requirements each of the `3¹² = 531,441` settings can count toward. For every physical setting, a supplied retained pattern meets every requirement that setting meets. The checker verifies this inclusion and checks the exact incidences of the 1,596 retained settings. Replacing each physical setting by its assigned retained setting gives a multiset. The lower proof permits repeated retained settings and credits each occurrence toward its remaining demands. Even this relaxation cannot meet the requirements in ten slots.

At a proof node let `dᵢ` denote the remaining demand of row `i`. The node supplies nonnegative integer weights `wᵢ`. The total required weight is `W = Σ dᵢwᵢ`. One allowed setting can supply at most `C = maxⱼ Σ Aᵢⱼwᵢ`, where `Aᵢⱼ` is its zero-or-one incidence. With `k` slots, the node closes if `W > kC`. A setting supplying less than `W − (k−1)C` can be discarded.

When pricing has not yet closed a node, the proof chooses a row with positive demand. Every solution must use at least one candidate on its list. Each child selects one such setting, reduces each of its positive hit demands by one, and excludes the earlier candidates on that list. The selected candidate itself remains available, permitting repeats. This partitions all remaining possibilities by their earliest selected candidate. The checker closes all 36 root alternatives in 3,249 proof nodes and 3,583 integer pricing checks.

## Data identity and scope

The immutable ZIP is **1,344,011 bytes**, SHA-256 `5ed6991dd16415e26241db53aac341747a6b1944e2040d6effe767cd2fb8ea9a`. Its five members contain the signed contrast definitions, orientation requirements, retained-setting incidence matrix, dominance assignment and integer proof tree. The archive-source SHA-256 after normalizing line endings to LF is `204345ef1549387b51675825541d565e740d210029f0ae105f84c5ce210138b7`. [Certificate](certificate.zip) · [Original ordered Pauli words](../../../inputs/LiHJW.txt) · [Exact coefficient strings](../universal/coefficients.json.gz)

The result optimizes distinct local Pauli bases for exact, state-independent reconstruction in the specified encoding and electron sector. An independent packet also gives formulas for recovering all 630 nonconstant source observables from the same eleven settings. Energy variance, shot allocation and leakage outside the sector have separate certificates and evaluations. [Individual observable formulas](../universal/README.md) · [Shot-variance study](../variance/README.md)
