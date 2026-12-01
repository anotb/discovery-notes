# What 100 readout settings buy for LiH

With one million ideal state preparations, swapping spatial orbitals 2 and 4 in both spin blocks lowered the energy-estimator variance by **2.60%** when a restricted Hartree–Fock state supplied the measurement weights and shot allocation. We froze that design and evaluated it on the exact neutral LiH ground state. A design using only Hamiltonian coefficients lowered variance by **3.03%**. Giving every measurement setting the same number of shots made the swap **7.80% worse**. The 131-to-100 setting reduction has a different effect under each sampling policy.

These are deterministic Born-rule calculations for the published 12-spin-orbital, 1 Å STO-3G Hamiltonian. The experiment assumes independent ideal state preparations, noiseless local readout, and equal cost per shot. All six comparisons estimate the same energy; none use a constant estimator or substitute the known energy for the measurements. [Hamiltonian and orbital conventions](https://arxiv.org/pdf/1701.08213) · [Source coefficients](https://arxiv.org/src/1701.08213v1/anc/TaperingPaperHamiltonians.rar)

## Ground-state variance at one million shots

Entries give energy variance in **10⁻⁶ Hartree²**. Negative changes mean lower variance under the orbital swap. The 100 bases are the specific local readout schedule in this directory.

| Coefficient sharing and shot allocation | Original (131) | Swap (100) | Change |
| --- | ---: | ---: | ---: |
| Equal shares, equal shots per setting | 7.762984 | 8.368303 | +7.80% |
| Equal shares, shots from coefficient magnitudes | 6.468135 | 6.272059 | −3.03% |
| Equal shares, shots from Hartree–Fock variances | 5.699840 | 5.711003 | +0.20% |
| Hartree–Fock-optimized shares and shots, frozen | 2.285431 | 2.226054 | −2.60% |
| Equal shares, shots from exact-state variances | 5.697303 | 5.708571 | +0.20% |
| Exact-state-optimized shares and shots | 2.071126 | 1.945498 | −6.07% |

The last row lowers the root-mean-square error from **1.4391 to 1.3948 mHartree**. It assumes access to the exact state's measurement covariances. The coefficient-only row uses no state information. Its allocation is proportional to the sum of absolute assigned coefficients in each setting. The Hartree–Fock rows use a classical reference with energy −9.3548940113 Ha in the archived convention. We minimized over two real occupied spatial orbitals shared between spins, starting from three closed-shell determinants. The secondary computational-basis control occupies modes 0, 5, 6 and 7, the minimum diagonal energy in the two-up/two-down sector. On that product state, optimized variance falls 12.98%, from 1.427609 to 1.242350 in table units. [Numerical results](results.json)

## Estimator and controls

For each nonidentity Pauli term i, its real coefficient shares across compatible settings sum to its Hamiltonian coefficient. Equal sharing divides it by the number of compatible settings. A shot in setting s contributes the sum of its shares times their measured Pauli signs. The estimate adds the mean from each setting and the identity coefficient. Its variance is the sum of *Var(Yₛ)/nₛ* over settings. This retains all within-setting covariances.

For the optimized rows, a second-order cone program numerically minimizes the sum of the setting standard deviations over signed coefficient shares. The resulting shares can include cancellations. Its continuous shot allocation is proportional to those standard deviations. At a fixed budget the replay uses integer allocations with at least one shot per setting and checks that moving a shot cannot lower the variance. The fixed Hartree–Fock design carries both its shares and integer allocations to the correlated state. [Code](compare.py) · [Saved coefficient shares](weights.npz)

Neutral LiH has four electrons. Diagonalizing every four-electron spin sector puts the lowest archived energy, −9.3719924183 Ha, in the two-up/two-down sector. Its computed ⟨S²⟩ is below 10⁻²⁸. The same statevector is carried into the new orbital order with the fermionic sign from each inversion of occupied orbitals. The signed permutation reconciles every matrix element in the 4,096-dimensional occupation space to under 10⁻¹² Ha. Omitting the signs gives a maximum error of **0.63319 Ha**. Explicit local-basis Born probabilities independently reproduce each optimized group's mean and variance, including the frozen Hartree–Fock design on the correlated state. This comparison covers the two supplied basis sets; alternative minimum-setting schedules can have different variance.

## Replay

From this directory, download the original archive linked above and run the fixed-weight replay. It also accepts the extracted archive directory. The source reader verifies the SHA-256 of the original LiH coefficient file. For RAR input use an installation of bsdtar or 7-Zip with RAR support. Tested with Python 3.13, NumPy 2.5.5, SciPy 1.18.1 and Clarabel 0.11.1.

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 clarabel==0.11.1
python compare.py TaperingPaperHamiltonians.rar --fixed-weights weights.npz --output fixed-replay.json
python compare.py TaperingPaperHamiltonians.rar --output refit.json
```

The first command after installation scores the saved shares and reconstructs shot allocations. The second refits the shares on the two training states and the exact ground state. Covariance matrices can have null directions, so equivalent numerical minimizers may give different transferred estimates. The saved weights identify the transferred design used in the table. The code limits numerical libraries to two threads. The full refit used under 340 MiB on our machine.
