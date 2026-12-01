# Nine local Pauli settings cannot reach 1.6 mHa uniform accuracy for LiH

For the archived 12-mode lithium hydride Hamiltonian, **every schedule of nine local Pauli settings has worst-case absolute energy bias of at least 1.61 millihartree (mHa)** on the two-up, two-down electron sector. An explicit ten-setting schedule has uniform error below 1.6 mHa. Together these bounds make **ten the exact minimum for a 1.6 mHa tolerance** in the original Jordan–Wigner orbital order. Each setting can assign an arbitrary real score to every joint outcome. [Ten-setting construction](../README.md) · [Archived Hamiltonian](https://arxiv.org/abs/1701.08213)

This quantity measures systematic bias over all sector states. It is the operator norm of the difference between the Hamiltonian and the reconstructed observable after projection. Sampling variance and the number of shots are separate quantities.

Allowing a nonlinear estimate from the ideal outcome probabilities gives the same minimax lower bound on the full set of sector states. In finite dimension, operator-norm distance to the span of the measurement effects has a dual witness of trace norm one that annihilates every effect. The span contains the identity, so the witness has trace zero. Twice its positive and negative parts are density matrices with identical measured probabilities. Their energies differ by twice the dual value. Thus any estimate based on those probabilities incurs at least that distance on one of the two states.

## Verify

With Python 3.10 or newer and NumPy, run from this directory.

```sh
python verify.py
python ten_floor.py
```

The first command checks the nine-setting lower bound. The second checks a separate bound on how well *any ten* settings can do, **at least 0.64329751526322134 mHa**. That second bound does not assert that the supplied ten settings minimize error over all ten-setting schedules. The readers use the repository's pinned numerical Hamiltonian and exact-readout reference packet. [Nine-setting certificate](certificate.zip) · [Ten-setting floor certificate](ten-floor.zip) · [Reference packet and archive provenance](../../optimal-lower/README.md)

## Why the errors from the two spin blocks can add

The proof first keeps 851 signed transition tests whose individual energy-error margins reach 1.61 mHa. If a setting misses a test, its contribution to that linear functional vanishes. The checker evaluates the test on the actual Hamiltonian and divides its absolute value by the sum of absolute coefficients in the functional. An uncovered test therefore certifies an operator-norm error at least as large as its margin.

Nine settings can pass all 851 individual tests. To resolve this, examine the two four-site flips with binary masks 39 and 2,496, one in each spin block. Place both electrons of each spin on its four flipped sites. The six occupations per spin form three complementary pairs. Pair an alpha orientation `i` with a beta orientation `j`. The four choices of complements form a square of sector states. Across the nine squares there are 36 states.

On each square, take the real part of the compressed error operator. Conjugate it by the diagonal sign that alternates with the parity of the two complement coordinates, and take half the difference from the original. This retains only the edges that change a single coordinate. Average with respect to the two independent complement exchanges. Each operation is contractive in operator norm. The resulting matrix is `uᵢⱼ X⊗I + vᵢⱼ I⊗X`, whose norm is `|uᵢⱼ| + |vᵢⱼ|`. The full error norm is therefore at least the largest of these nine sums.

The checker directly verifies that the Hamiltonian's alpha-flip vector is the same at every beta orientation and complement, and conversely for beta. For one measurement setting, the axes on the four flipped sites fix its real sign direction, up to sign, to one of `(1, ±1, ±1)`. Spectator-dependent outcome scores may change its amplitude. For each fixed beta orientation, the alpha measurement amplitudes still lie in the span of the alpha directions present in the schedule. Likewise each row of beta amplitudes lies in the available beta span.

Let `d_A` and `d_B` be the maximum-norm distances from the respective three-coordinate Hamiltonian targets to those two spans. Take unit one-norm functionals `a,b` annihilating the respective spans and attaining the distances. Weight square `(i,j)` by `|aᵢ| |bⱼ|`. For each column the resulting alpha-error average is at least `d_A`. For each row the beta-error average is at least `d_B`. The total average is at least **`d_A + d_B`**, and some square attains at least this value. When one distance vanishes, the single-spin argument on the other coordinate suffices.

All these distances are rational. For no directions, take the largest absolute target entry. For one sign direction, rephase the target by its signs and take half its range. For two directions with cross product `n`, take `|n·h| / ||n||₁`. Three distinct available directions span the full three-dimensional space.

## Finite lower certificate

Only **69 of the 256** possible pairs of direction subsets have additive distance below 1.61 mHa. The certificate supplies 32 necessary inequalities on the directions in any acceptable schedule. Some charge an integer weight for each direction supplied by each setting. Others count each setting at most once if it supplies an outside direction in either spin. The checker validates every demand against all 69 surviving patterns, including cases where a setting contributes on both spins. Together with the 851 individual tests this gives **883 requirements**.

For all **531,441** physical product-Pauli settings, the checker verifies that an assigned retained pattern meets or exceeds every one of its integer contributions. The lower problem may then use the 1,596 retained patterns and may repeat one. At each proof node nonnegative integer weights on remaining requirements bound how much any setting can supply. A branch closes if available slots times that maximum cannot supply the total remaining required weight. The verifier checks every possible setting on each branch, using disjoint sibling lists and subtracting the actual contribution of the selected setting. It closes all **36 root alternatives, 22,884 proof nodes and 25,303 integer pricings**. [Complete verifier](verify.py)

| Packet | Compressed bytes | SHA-256 |
| --- | ---: | --- |
| Nine-setting, 1.61 mHa lower bound | 7,404,632 | `3bcbf057808a05d4d09d78c0e43dc39efda701b06163dde7ed17c31b3e081434` |
| Ten-setting, 0.64329751526322134 mHa lower bound | 2,494,776 | `df938a7d534d323114ec9337ac46d997af5d43bafa2906397dec878e48aaaa6c` |

The proofs apply to the specific stoichiometry, electron-number sector, orbital ordering, Hamiltonian coefficients and local Pauli measurement family given above.
