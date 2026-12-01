# The 32-setting advantage survives optimal shot allocation

When **both frozen estimators get their best possible shot allocation**, the 32-setting schedule has **47.03% to 61.26% lower energy variance** than the 131-setting schedule across all 42 PennyLane LiH bond lengths. The median reduction is 50.93%. Even the implementable 32-setting allocation beats a 131-setting allocation given the exact ground-state variances at every bond length. [All 42 comparisons](outcomes.csv) · [Original schedules and score tables](../README.md)

| Allocation for 32 settings | Allocation for 131 settings | Bond lengths favoring 32 | Variance reduction, range | Median |
| --- | --- | ---: | ---: | ---: |
| Ground-state oracle | Ground-state oracle | 42/42 | 47.03%–61.26% | 50.93% |
| HF training mixture | HF training mixture | 42/42 | 40.39%–54.79% | 44.89% |
| HF training mixture | Ground-state oracle | 42/42 | 26.99%–47.77% | 31.82% |

The denominator in each percentage is the variance of the 131-setting estimator under the allocation in that row. Each schedule gets **1,000,000 independent ideal shots** in the same spin-block Jordan–Wigner encoding and the same two-up, two-down sector. The axes and complete outcome-score tables are fixed. The comparison optimizes how often each setting is measured. [Five initially selected bond lengths](../) · [Subsequent catalog extension](../extension/)

| Li–H, Å | Oracle 32 RMSE, mHa | Oracle 131 RMSE, mHa | Oracle variance reduction |
| ---: | ---: | ---: | ---: |
| 0.90 | 0.4359 | 0.5989 | 47.03% |
| 1.11 | 0.4127 | 0.5741 | 48.33% |
| 1.50 | 0.4149 | 0.5912 | 50.75% |
| 1.80 | 0.4401 | 0.6599 | 55.52% |
| 2.10 | 0.4888 | 0.7853 | 61.26% |

For setting $j$, let $v_j$ be the variance of its frozen outcome score and $n_j$ its shot count. Independent sample means give total variance $\sum_j v_j/n_j$. With continuous counts totaling $N$, Cauchy–Schwarz gives the minimum $(\sum_j\sqrt{v_j})^2/N$, attained when $n_j$ is proportional to $\sqrt{v_j}$. The oracle uses the ground-state Born distribution to get these variances. It is a benchmark for the fixed estimator.

We also computed the optimal positive **integer** counts summing to exactly one million. For each allocation, the checker uses rational arithmetic on the recorded binary64 variances to verify that no one-shot transfer improves it. The gain from adding a shot to setting $j$ is $v_j/[n_j(n_j+1)]$. At an optimum this gain cannot exceed the smallest loss from removing a shot elsewhere. Since the gains decrease with $n_j$, that condition certifies the integer optimum. Across all 84 panels the maximum relative difference from the continuous optimum was below $2.4\times10^{-9}$. [Per-setting variances and integer allocations](oracle.json.gz)

The implementable rule uses the existing 90% restricted Hartree–Fock, 10% uniform-sector training mixture to predict the per-setting variances. We set the same floor of $10^{-6}$ Ha² on each training variance and froze all 84 proxy allocations before evaluating the oracle. Every training variance exceeded the floor, so the allocations exactly reproduce the previously frozen training-SD rule. The proxy uses no ground-state measurements. [Allocation plan](plan.md) · [Frozen proxy allocations](freeze.json)

## Replay

Run `python check.py` here with NumPy and SciPy. It checks all 84 frozen score-table hashes and calculates per-setting probabilities two ways, using the originally deposited native-coordinate Hamiltonians and the independently diagonalized spin-block Hamiltonians. It verifies the optimal integer counts for both oracle and proxy allocations, then recomputes every comparison. A replay took about ten seconds. [Checker](check.py)

Shot allocation changes the variance of these independent sample means and preserves their expectation as long as every setting receives shots. The largest observed difference between the estimator mean and the ideal ground-state energy in the replay was below $3\times10^{-14}$ Ha. The earlier full-sector operator checks apply to the same score tables. Gate errors, readout errors and state-preparation errors are outside this calculation. [Full-sector checks, data credit and license](../README.md)
