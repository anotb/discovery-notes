# Does the 32-setting LiH estimator transfer to other bond lengths?

At **one million ideal shots**, the 32 measurement bases selected on the Bravyi LiH benchmark gave **43.52% to 56.76% lower energy variance** than the original 131 bases on five prespecified PennyLane LiH geometries. Both estimators used the same training rule. Their bases stayed fixed across geometries. The outcome scores and shot allocations were refitted separately from each geometry's Hamiltonian and restricted Hartree–Fock state. [Original 32-setting selection](../README.md) · [Prospective five-geometry plan](plan.md)

| Li–H distance, Å | 32-setting RMSE, mHa | 131-setting RMSE, mHa | Equal-shot variance reduction | Half-range allocation | Training-SD allocation |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.90 | 0.513 | 0.682 | 43.52% | 42.89% | 40.39% |
| 1.11 | 0.491 | 0.662 | 45.15% | 45.53% | 42.63% |
| 1.50 | 0.494 | 0.680 | 47.09% | 47.51% | 44.74% |
| 1.80 | 0.520 | 0.744 | 51.12% | 51.37% | 48.88% |
| 2.10 | 0.569 | 0.865 | 56.76% | 56.90% | 54.79% |

RMSE is for the primary equal-shot allocation with ideal, independent projective measurements. The last three columns use the same allocation policy on both sides and report 100 × (1 − variance₃₂/variance₁₃₁). The 1.11 Å entry was the nearest archive record to the prespecified 1.10 Å target. These are exact Born-probability calculations to floating-point accuracy. [All numerical results](results.json)

The subsequent sweep of the other 37 catalog entries used the same two schedules and training rule. The 32-setting schedule reduced variance at all 37. [Full-catalog extension](extension/)

## What was frozen

PennyLane’s native qubits alternate spin up and down. We changed to the original benchmark’s spin-block Jordan–Wigner encoding, including the sign changes from permuting occupied fermionic modes. This can be done during state preparation or by converting the prepared state. All 631 native Pauli coefficients at each geometry mapped to the corresponding block coefficients. The two native and transformed operators agreed exactly on all 50,625 entries of the two-up, two-down sector after accounting for the basis change. [Encoding and signed-permutation check](../../../pennylane/README.md)

The original 32 axes and the 131-axis control were fixed before accessing these geometries. At each geometry the training distribution was 90% restricted Hartree–Fock and 10% uniform over the 225 sector basis states. In every case the optimized restricted Hartree–Fock determinant had squared overlap above 0.999999999999 with the archived Hartree–Fock occupation. We saved all ten estimator tables, their integer allocations and their SHA-256 hashes before diagonalizing the held-out Hamiltonians. [Frozen designs](freeze.json)

The maximum absolute discrepancy between a fitted estimator and its Hamiltonian across the full sector was **1.36 × 10⁻¹³ Ha**. An independent calculation diagonalized each original native Hamiltonian and evaluated product-basis probabilities directly from the signed occupation amplitudes. Across two replays it agreed on all 30 reported variances to relative error below 4 × 10⁻¹⁴. No hardware runs or noise model enter these estimates. [Native-coordinate checks](native-check.json)

## Replay

Run the following command here with Python, NumPy, SciPy and Clarabel. It checks the source and frozen-design hashes, coefficient signs, estimator operators, shot budgets, mean energies and variances, including the independent native-coordinate calculation.

```sh
python verify.py
```

To repeat a fit from its coefficients, run `python refit.py 1.11 32`. To check those coefficients against the original HDF5, run `python check_source.py 1.11 original.h5` with `h5py` installed. Each record in `inputs/` gives its provider URL, ETag, exact binary64 coefficients as hexadecimal floats, and archived Hartree–Fock occupation. [Original HDF5 catalog](../../../../pennylane/geometry/manifest.json)

Utkarsh Azad and Stepan Fomichev supplied the PennyLane Quantum Chemistry Datasets. The input tables, derived schedules and score data in this directory are distributed under CC BY-SA 4.0. [PennyLane LiH data](https://pennylane.ai/datasets/lih-molecule) · [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)
