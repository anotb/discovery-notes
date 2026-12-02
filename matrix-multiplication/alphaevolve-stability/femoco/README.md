# Orbital overlaps in a published FeMoco calculation

The 76-orbital FeMoco factorization of 113 electrons gives a concrete matrix product to test: the dot product of every pair of orbital vectors in the authors’ X2 table. We computed the whole overlap matrix for all twelve Li factor files in the BLISS-THC archive. These are eleven different ranks and two variants at rank 290. They are related calculations on one molecule. [Factorization data](https://doi.org/10.5281/zenodo.14712662)

Against Google’s released AlphaEvolve formula, our four-state recursion gave a smaller maximum entry error on **all twelve matrices**. The ratio of Google’s error to ours ranged from 1.76 to 2.29, with a median of 2.15. The comparison uses the published complex coefficients for AlphaEvolve and real dyadic coefficients for our formula. All inputs were rounded to binary32 first.

| Comparison | Files where the four-state formula had lower maximum error | Files where it had lower Frobenius error |
| --- | ---: | ---: |
| Google AlphaEvolve | 12 / 12 | 12 / 12 |
| Dumas, Pernet and Sedoglavic, July 2026 | 12 / 12 | 1 / 12 |
| Chen, November 2026 | 10 / 12 | 11 / 12 |
| Repeating our root formula | 8 / 12 | 11 / 12 |
| Ordinary matrix multiplication, full matrix or same tiles | 0 / 12 | 0 / 12 |

The maximum measures the largest error in any orbital pair. The Frobenius norm also counts errors spread across many entries. The change of ranking for the Dumas formula shows why both measures matter. This experiment measures numerical errors in orbital overlaps. It gives no calculation of a molecular energy or elapsed-time advantage.

Every fast formula uses the same ordered 64-by-64 tiles, including both halves of the symmetric result, with zero padding for incomplete tiles. The two partial products along the 76-element contraction are summed in the formula’s working precision. The reference is a binary64 product of the same rounded inputs. The unit-length orbitals and 76-term dot products give a conservative reference error allowance below 2.3 × 10⁻¹⁴ per entry. The saved results include all file hashes and both error measures. [Measurements](reference.json) · [Test design](protocol.md)

Download and unpack the authors’ bliss-thc.zip, then run the following in this directory. The script verifies the inputs and reports this machine’s errors. The parent directory supplies the published matrix formulas through its hash-checked download.

```sh
uv run --with h5py --with numpy python compare.py /path/to/Femoco_THC_data --output my-results.json
```
