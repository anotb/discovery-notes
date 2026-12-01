# What the spin-sector promise buys, and what leakage can cost

The 14-setting LiH and 36-setting water schedules can reconstruct every archived Pauli expectation for an unknown state within the specified spin-number sector. LiH assumes two electrons of each spin in six spatial orbitals. Water assumes five of each spin in seven spatial orbitals. The checker verifies the matrix elements of the 631 LiH and 1,858 water observables on every allowed determinant transition, including their complex phases. It uses a frozen assignment of one signed representative to each source word and the setting lists in the [shot benchmark](../shots/).

## Leakage at fixed total electron number

An energy estimator can fail even if every state has the correct **total** number of electrons. The examples below put 1% population outside the required spin populations. They are constructed stress tests for this specific single-representative assignment. They do not estimate hardware leakage rates.

| Preparation | LiH energy bias, absolute | Water energy bias, absolute |
|---|---:|---:|
| Incoherent mixture with a state in another spin sector | 6.278 mHa | 8.258 mHa |
| Coherent superposition across spin sectors | 13.068 mHa | 37.931 mHa |

Bit zero denotes the first character of the archived Pauli word. For the incoherent test, prepare a 99% mixture of the target determinant $a$ and 1% of the equal superposition of $u$ and $v$. Both $u$ and $v$ belong to the same wrong sector. For the coherent test, prepare $\sqrt{0.99}|a\rangle+\sqrt{0.01}|b\rangle$ with $b$ in a different sector. The diagonal energy difference vanishes at all four determinants, so the table follows from two off-diagonal matrix elements of the original Hamiltonian minus the frozen estimator.

| Molecule | $a$ | $b$ | $u$ | $v$ | Sector of $b$ | Sector of $u,v$ |
|---|---:|---:|---:|---:|---|---|
| LiH | 330 | 960 | 2055 | 2086 | (0,4) | (3,1) |
| Water | 4085 | 2815 | 13535 | 13565 | (7,3) | (6,4) |

## Relation to prior measurement methods

A simultaneous quarter rotation about Z takes X to Y and Y to minus X. On a state with a definite electron number it preserves expectation values. Independent rotations of the two spin blocks also preserve expectations whenever the density matrix commutes with both block-number operators. Pure quarter-rotation substitutions therefore work even for incoherent mixtures of different spin sectors. The stronger fixed-sector recipes may also change Z factors on other sites, which is why the incoherent test above can produce a bias.

Davis and Freericks derive the signed quarter-rotation identity and also use a smaller rotation to relate linear combinations of quartic observables across several quarter-rotation orbits. Smart and Mazziotti develop a general symmetry-projected operator basis for measurement, including particle number and spin projection. These are prior measurement principles. Searching and certifying finite schedules for signed, individually equivalent Pauli representatives gives a more specific resource comparison. A lower bound in that class does not bound every estimator that uses arbitrary linear combinations on the sector. [Davis and Freericks, Symmetry (2026)](https://doi.org/10.3390/sym18020251) · [Smart and Mazziotti, Physical Review A (2021)](https://doi.org/10.1103/PhysRevA.103.012420)

## Settings and shots

The frozen term-by-term LiH recipe in this directory assigns each source word to one setting. On the exact neutral LiH ground state its variance times total shots is 12.931 Ha² for equal shot allocation and 13.608 Ha² for coefficient-only allocation in the large-shot limit. Giving the 131 ordinary settings equal shares of every compatible literal term yields 7.763 and 6.468 Ha² on the same two comparisons. Choosing fewer settings alone did not lower variance here.

The separate shot benchmark distributes coefficients across compatible settings and signed representatives. Its frozen, state-independent all-representative estimator **does** lower ideal ground-state variance versus the archived literal baseline. At one million shots, the reductions are 58.85% and 45.31% for LiH, and 28.53% and 23.47% for water, under equal and coefficient-only allocations respectively. The leakage numbers above apply to the one-setting-per-word recipe. Changing the shares changes the operator outside the target sector and can change leakage sensitivity. [Frozen shot policies and replay](../shots/)

## Replay

Run the first command with Python to check every signed term assignment using the included words and settings. Supply the authors' original coefficient archive or extracted directory for the two energy-bias calculations. The loader checks each original file's SHA-256. [Original source archive](https://arxiv.org/src/1701.08213v1/anc/TaperingPaperHamiltonians.rar)

```sh
python verify.py
python verify.py --source /path/to/TaperingPaperHamiltonians
OPENBLAS_NUM_THREADS=1 python verify.py --source /path/to/TaperingPaperHamiltonians --variance
```

The optional third command uses NumPy to reproduce the single-assignment ground-state variances. It includes the part of each measured group's action that leaves the target sector when computing its second moment.
