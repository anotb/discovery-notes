# Eleven settings recover all 630 LiH Pauli observables

The same eleven local Pauli measurement bases recover the expectation of **every one of the 630 nonidentity Pauli words** in the archived LiH Hamiltonian for every state supported on two spin-up and two spin-down electrons. The packet gives one formula per word, plus the identity. The same shot records can therefore be reused when any or all 631 real coefficients change. The certificate covers this archived operator family on a 225-dimensional sector. [Source Hamiltonian](https://arxiv.org/abs/1701.08213) · [Ordered source words](../../../inputs/LiHJW.txt) · [Eleven bases and all operator formulas](operators-11.json.gz)

For example, within this sector the expectation of `IIXZZXXXIIII` equals the expectation of `IIXIIXXXIIII` minus the expectations of `ZIXIIXXXIIII` and `IZXIIXXXIIII`. The recipe measures the first and third parities in setting 8 and the second in setting 9, counting from zero. All three parities can be scored from the same shot records used for the other 629 observables.

The 14-setting optimum in the related experiment required one signed Pauli representative per source word. Here a word may use a linear combination of parities from several settings. Eleven settings are necessary and sufficient in the original orbital order. [Fourteen-setting problem](../../lih-optimum/README.md) · [Proof excluding ten settings](../optimal-lower/)

## Reproduce and use the estimator

From this directory, run

```sh
python verify.py
python verify.py --settings 12
python verify.py --shot IIXZZXXXIIII 8 0b000000000001
python verify.py --shot energy 0 0x004
```

The verifier uses only the Python standard library. It applies the actual single-qubit Pauli matrices to each of 225 occupation-basis vectors, projects the output, and compares both real and imaginary parts using integer arithmetic. Every one of the 631 complete matrices must agree. It independently checks the archived energy against the original decimal coefficients, verifies the LF-normalized archive checksum, rejects a planted sign error, and tests the energy estimator on the out-of-sector vacuum. The eleven-setting estimator differs from the physical vacuum energy by −5.08589125 hartree, illustrating the role of the sector promise. [Verifier and scorer](verify.py) · [Original coefficients](coefficients.json.gz)

Each universal packet contains the ordered basis strings and a `recipes` array in source-word order. Each recipe is `[D, terms]`, where a term is `[k, mask, n]`. In basis `k`, add `n/D` if the shot has an even number of negative eigenvalues on the sites in `mask`, and subtract it if the count is odd. Position zero is the leftmost character and the least significant bit of the outcome integer. Average the shot scores within each setting, then add the per-setting averages. If the setting is chosen at random with probability `p[k]`, divide its shot score by `p[k]` before averaging.

| Basis count | Signed parity contributions across 631 operator formulas | Nonzero parity coefficients for archived energy |
|---:|---:|---:|
| 11 | 5,747 | 809 |
| 12 | 3,508 | 640 |

The 12-setting packet provides an alternative with shorter postprocessing formulas. The two independently reconstructed numerical estimators are also included. They are unbiased on the promised sector; their finite-shot variance depends on the state and on the number of shots allocated to each basis. [Twelve-setting operator formulas](operators-12.json.gz) · [Eleven-setting energy coefficients](energy-11.json.gz) · [Twelve-setting energy coefficients](energy-12.json.gz)

To construct the formulas, we grouped matrix entries by the subset of occupation bits flipped by a Pauli product. Within each of the 84 source flip blocks we enumerated directly measurable real parity products and solved for each source column over the rational numbers. Floating-point pivot selection proposed a basis; exact rational rank, the full operator identities and the standalone replay certify the answer.
