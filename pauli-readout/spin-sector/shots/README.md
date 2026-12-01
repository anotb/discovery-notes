# Energy variance of the 14- and 36-setting readouts

At one million ideal shots on each molecule’s neutral ground state, the frozen 14-setting LiH readout reduced energy variance by **58.85%** against the original 131-setting readout with equal shots per setting. The corresponding reduction for the frozen 36-setting water readout versus 356 settings was **28.53%**. An allocation using only Hamiltonian coefficients also favored the smaller schedules, by **45.31%** for LiH and **23.47%** for water.

The estimators use the known number of electrons in each spin block. The original coefficient files are from Bravyi, Gambetta, Mezzacapo and Temme. Both molecules retain their original orbital order in this comparison. We evaluated exact outcome probabilities for the specified budgets; the numbers describe ideal measurements rather than device runs. [Original Hamiltonians and spin convention](https://arxiv.org/abs/1701.08213) · [Frozen estimators](freeze.json)

## Variance at one million shots

Values in both numeric columns are in **10⁻⁶ Hartree²**. Each arm gets one million independent shots in total. “All representatives” means averaging the sign-correct measurement alternatives available within each setting. “Shortest” selects a single compatible representative with minimum Pauli weight and breaks ties by the integer Z mask.

| Molecule | Settings | Estimator | Equal shots | Coefficient-only allocation |
| --- | ---: | --- | ---: | ---: |
| LiH | 131 | Original Pauli terms | 7.762984 | 6.468135 |
| LiH | 131 | All sector representatives | 6.181528 | 4.826440 |
| LiH | 14 | All sector representatives | 3.194827 | 3.537705 |
| LiH | 14 | Shortest representative | 3.196816 | 3.540047 |
| Water | 356 | Original Pauli terms | 110.999252 | 128.427175 |
| Water | 356 | All sector representatives | 105.802932 | 121.855759 |
| Water | 36 | All sector representatives | 79.326211 | 98.286030 |
| Water | 36 | Shortest representative | 79.312719 | 98.267387 |

Using sector information on **both** schedules gives a closer comparison. With all representatives, 131→14 reduces LiH variance by **48.32% with equal shots** and **26.70% with coefficient-only allocation**. The corresponding reductions for 356→36 are **25.02%** and **19.34%**. The coefficient-only allocation has higher absolute variance on each smaller cover than equal allocation. The table identifies results for these specific covers, states and estimator rules. [Full-precision variances, RMSEs and bias checks](results.json)

## What is estimated

For the original estimator, divide each Pauli coefficient equally among the settings that measure the term directly. For a sector estimator, combine terms that have identical or opposite matrices inside the chosen spin sector, keeping each sign. Divide the resulting coefficient equally among settings that can represent that matrix. Within each setting, the primary rule divides its share equally among all compatible representatives and multiplies each outcome by its relative sign. The list of coefficients retains its original total absolute nonconstant weight after class combination for these molecules. The improvement therefore persists without cancellation of opposing source coefficients.

The equal-shot policy gives any remainder shots to the first listed settings. The coefficient-only policy uses the sum of absolute assigned coefficients per setting as a standard-deviation bound and minimizes its integer allocation objective with at least one shot per setting. Both policies were frozen before scoring the sector covers. The shot estimator adds each setting’s sample mean to the deterministic constant. Its variance is the sum of the full within-setting variances divided by their respective shot counts, including covariance between terms measured together.

## Domain and checks

LiH has two electrons per spin block and water has five. Diagonalizing every neutral spin sector gives singlet ground states at −9.3719924183 and −83.8425211526 Ha in the archived convention. The readouts are unbiased for **any state supported in the specified spin-number sector**. The independent replay derives equivalent Pauli words directly from the allowed occupation transitions, checks the signed phase for every assigned representative, reproduces the frozen arrays, and compares the aggregate estimator matrix to the full Hamiltonian on the entire target sector. The maximum discrepancy across the eight cases is below 1.3 × 10⁻¹³ Ha. A second calculation enumerates every product-basis outcome to verify each setting’s mean and variance to 3 × 10⁻¹⁵ in the corresponding units.

State preparation and readout errors are outside this calculation. In particular, coherence with other spin-number sectors can bias the estimate. For LiH, a wrong-spin occupation state with the same total electron count has a diagonal energy error of up to 0.05247 Ha for the 14-setting primary estimator. The variance calculations include all physical measurement outcomes, including components of the measured operator acting outside the target sector. [Leakage controls](results.json)

## Replay

From the root of the `pauli-readout` package, run with Python 3.10 or newer, NumPy and SciPy, and assertions enabled. Download the original archive separately. The verifier accepts its path or an extracted archive directory and checks the original LiH and water coefficient-file hashes. Archive input requires bsdtar or 7-Zip with RAR support. [Source archive](https://arxiv.org/src/1701.08213v1/anc/TaperingPaperHamiltonians.rar)

```sh
python -m pip install numpy scipy
python -B spin-sector/shots/verify.py /path/to/TaperingPaperHamiltonians.rar
```

The eight small NumPy files store the frozen per-setting Pauli masks, signed shares and both exact shot allocations. No statevector was used to choose those values. The replay used two threads and under 300 MiB of memory.

### Separate orbital-order control for water

For the archived 356-setting schedule and the reordered 322-setting schedule, literal full-space Pauli readout gave **110.999252 → 110.900089** with equal shots and **128.427175 → 126.404059** with coefficient-only allocation, in the same table units. These are reductions of **0.089%** and **1.575%** at one million shots. The test used the same physical neutral ground state, including the signs from permuting occupied orbitals. [322-setting construction](../../water-order/) · [Numerical results](water-order-results.json) · [Frozen allocation](water-order-allocation.json)

```sh
python -B spin-sector/shots/water_order.py /path/to/TaperingPaperHamiltonians.rar
```
