# Why 13 settings cannot cover this LiH instance

**Fourteen local Pauli settings are necessary and sufficient** to recover every one of the 630 nonidentity observables in the original 12-qubit Jordan–Wigner LiH Hamiltonian under the following rules. The state lies in the sector with two spin-up and two spin-down electrons. Each observable may be replaced by any *single* Pauli string whose matrix, restricted to the sector, is equal up to sign. A setting measures X, Y or Z on each wire. This count therefore permits any coefficients on the original observables when all their individual expectations are wanted. [Bundled source words](../../inputs/LiHJW.txt) · [Original Hamiltonians by Bravyi, Gambetta, Mezzacapo and Temme](https://arxiv.org/abs/1701.08213)

## Replay

With Python and NumPy installed, run the offline checker from this directory. It reads the pinned list of source words, checks every nonidentity observable against the certified classes, and verifies the upper and lower bounds. The supplied certificate is 32 KB. The two negative controls remove an entire branch and erase a leaf’s lower bound. Both damaged proofs must be rejected. [Checker](verify.py) · [Certificate](certificate.json.gz)

```sh
python verify.py --negative-test
```

For an additional check of the published energy expression, pass `/path/to/TaperingPaperHamiltonians.rar` or its extracted coefficient-bearing `LiHJW.txt` as a positional argument. This checks that the source words agree in order and that all 285 classes survive addition of the original signed decimal coefficients using exact rational arithmetic. Direct RAR input requires `bsdtar`, RAR-capable `tar`, or `7z`. The original `LiHJW.txt` SHA-256 is `f31e5a83b8f2f1ed0583bc58c16b132eecc8f10cb18a865d2582befce8888b2d`. [Original source archive](https://arxiv.org/src/1701.08213v1/anc/TaperingPaperHamiltonians.rar)

The checker enumerates the 225 occupation states in the sector. For a Pauli with flip mask `x` and phase mask `z`, it enumerates the states `v` for which both `v` and `v XOR x` lie in the sector. The corresponding matrix element is `i^popcount(x AND z)` times `(-1)^popcount(v AND z)`. Two nonzero restricted matrices equal up to sign must have the same flip mask. Testing all 4,096 possible phase masks for each required flip mask therefore finds every allowed substitute.

This leaves **285** nonconstant projected classes. All **531,441** complete settings produce **49,037** distinct nonempty coverage patterns. Of those, **1,226** are maximal under set inclusion. The verifier checks the coverage of each supplied maximal setting, verifies that every observed pattern is contained in one of them, and verifies that no listed maximal setting dominates another. Replacing a setting by a superset preserves coverage at unit cost. The 14 upper-witness settings cover every required class.

## The lower-bound certificate

The proof assumes a budget of 13 settings. At any node, put nonnegative integer weights on the still-uncovered classes. Let `W` be their total weight and `C` the largest weight covered by any one available setting. If `q` settings remain and `W > qC`, the branch is impossible. An available setting of weight `s` can also be ruled out as the next choice whenever `W − s > (q−1)C`. The verifier computes each of these inequalities from the actual residual coverage masks using integers.

At a branch, one uncovered class is selected. Every solution must choose one of the remaining settings that covers it. The checker requires the children to list **all** such settings, once each. With a fixed order on the children, earlier alternatives can be excluded from later branches: every putative cover belongs to its earliest chosen child. Strictly contained residual settings can be replaced by supersets, and identical residual settings use their lowest indexed representative.

The root has 19 children. The certificate contains **89 nodes including that root**, comprising 10 branch nodes and 79 leaves ruled out by integer bounds. It uses 17 weight-based setting eliminations. Hence no cover with at most 13 settings exists. The proof and the upper witness both depend on the specified sector and the single-Pauli substitution rule.
