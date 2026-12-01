# The remaining 37 PennyLane LiH bond lengths

The same 32 bases gave lower ideal measurement variance than the fixed 131-base control at **all 37 remaining bond lengths**. With one million shots split equally across settings, the variance reduction ranged from **43.95% at 0.93 Å to 56.17% at 2.07 Å**, with a median reduction of 47.39%. The comparison now covers all **42** LiH entries in the frozen PennyLane catalog. The five prespecified test cases and the 37-case extension are identified separately in the data. [Five prespecified cases](../README.md) · [Every result, CSV](all-42.csv)

![Ground-state energy RMSE by bond length for the 32- and 131-setting schedules](equal-shot-rmse.png)

Open markers indicate the five prespecified bond lengths. Smaller filled markers indicate the subsequent 37. Lines connect the sampled geometries.

| Allocation across settings | Extension points favoring 32 | Variance reduction, minimum–maximum | Median reduction |
| --- | ---: | ---: | ---: |
| Equal integer shots | 37/37 | 43.95%–56.17% | 47.39% |
| Proportional to score half-range | 37/37 | 43.58%–56.32% | 47.78% |
| Proportional to training standard deviation | 37/37 | 40.95%–54.16% | 45.04% |

The extension was specified after the five initial results. It uses every other catalog record, the same two spin-block schedules, the same restricted Hartree–Fock training mixture and the same three allocation policies. We checked the signed coefficient transformation at each geometry, then froze all 74 score tables and allocations before computing any of the additional exact ground states. The minimum squared overlap between the optimized and archived Hartree–Fock determinants was 0.999999999975. [Extension plan](plan.md) · [Frozen tables and hashes](freeze.json)

Across the extension, the maximum full-sector operator entry discrepancy was **2.39 × 10⁻¹³ Ha**. An independent calculation diagonalized the 37 native-coordinate Hamiltonians and obtained the same Born variances from product-basis amplitudes. Its maximum relative variance discrepancy in the recorded run was below **2.65 × 10⁻¹⁴**. [Numerical results](results.json) · [Independent checks](native-check.json)

To replay the extension, run `python ../verify.py --extension` here with Python, NumPy, SciPy and Clarabel. To reproduce the original Hamiltonian comparison or refit one score table, run `python ../check_source.py 1.57 lithium-hydride.h5 --extension` or `python ../refit.py 1.57 32 --extension`. The source comparison requires `h5py`. The sources, measurement assumptions and data license are documented with the five-case comparison. [Methods and attribution](../README.md)

Optimizing the shot counts on both frozen estimators gives a variance reduction of 47.03% to 61.26% across the same 42 geometries. [Optimal shot allocation and the Hartree–Fock control](../shot-allocation/)
