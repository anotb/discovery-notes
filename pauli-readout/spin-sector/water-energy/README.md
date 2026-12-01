# Exact water readout in 29 local Pauli settings

These same 29 settings recover every one of the 1,857 nonconstant source observables. The offline checker verifies each full projected operator. [Per-observable formulas and verifier](universal/)

**Twenty-nine settings suffice** to recover the energy of the original 14-qubit Jordan–Wigner water Hamiltonian for any state with five spin-up and five spin-down electrons. Each setting contributes a function of its measurement outcome. The sum of the 29 expected scores equals the Hamiltonian expectation. The certificate checks all 194,481 complex entries of the projected Hamiltonian exactly. [Outcome-score certificate](scores-29.json.gz) · [Original Hamiltonian](https://arxiv.org/abs/1701.08213)

The earlier 30–32 bound concerns individual signed Pauli substitution. The construction here uses linear combinations of outcome parities to recover the energy with the archived coefficients. The 36-setting variance benchmark uses its own frozen schedule and score assignment. [Signed-substitution bounds](../water-bounds/README.md) · [36-setting variance benchmark](../shots/README.md)

## Use the scores

Measure along the axes in each string in `settings`, with qubits numbered from zero left to right. Encode the outcome as an integer `y`, setting its bit `i` when qubit `i` returns eigenvalue −1. For setting `k`, let `z` be the mask of positions measured along Z.

Each row `[k, x, p, c]` contributes when `(y & z) == p`. Add the rational number `c` if `y & x` has even parity and subtract it if the parity is odd. Sum the applicable rows, average the resulting scores over repetitions of the same setting, and add the 29 setting averages.

## Verify offline

From this directory, run with Python 3.10 or later and assertions enabled.

    python verify.py
    python verify.py --score 0 0

The default check pins the included Pauli support, expands the 29 score tables by Walsh transforms, and compares the complete projected matrix with its pinned digest. The digest was computed from the archived source coefficients. To replay the entry-by-entry comparison against those coefficients, pass the extracted original file.

    python verify.py /path/to/TaperingPaperHamiltonians/H2O/H2OJW.txt

The archived file SHA-256 is `6b2fb26912eca561e89492478575d2ff789c7b7a5a087823609585b79dc4aaa6`. The projected-matrix SHA-256 is `cc521e3d0020a0610db35923dfa30f63ad8b0830058201df32d0de912de70ac9`. The matrix digest lists the reduced rational real and imaginary parts in that order, one per line, over ascending occupation-basis input and output indices. [Included support](../../inputs/H2OJW.txt) · [Authors’ coefficient archive](https://arxiv.org/src/1701.08213v1/anc/TaperingPaperHamiltonians.rar)
