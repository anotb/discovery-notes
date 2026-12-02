# Independent audit of the recursive schedule

The checker reconstructs the formulas from the three coordinate files for Table 1 of Dumas, Pernet and Sedoglavic and the two integer basis matrices in the schedule. The three coordinate files match the matrices printed in the July 2026 revision entry by entry. All coefficient comparisons and growth checks use exact integer or rational arithmetic. [Primary paper, Table 1 and equation (4)](https://arxiv.org/html/2603.18699v3)

With the upstream inputs downloaded from the parent directory, run from this directory:

```sh
python audit.py ..
python comparators.py
```

The first command checks all 4,096 bilinear tensor identities for the source, the root and each of the four inner states. For every input pair of matrix units it demands their usual product, including all sixteen output entries. The second command checks the rational tensor from Chen and the Gaussian rational tensor in DeepMind’s original notebook. The latter uses exact integer real and imaginary parts. Chen’s input has SHA-256 `dca0c00e4c00c0cb6a988938b06c81bde03a17320dd8a0a6751fe95748dbc4f4`. [Chen’s deposited preprint](https://zenodo.org/records/24404332) · [Chen’s coefficient file](https://github.com/jeffchen006/tensor-rank-4x4/blob/822b2281116ae29b0ca3b947dfa4544b69258c0e/agents/hmz20-B2/B2-Q-r48-growth-h636562078_768398401.json)

| Scheme or schedule | Euclidean-input, maximum-output coefficient factor |
| --- | ---: |
| Original complex AlphaEvolve factors | 44.676576092875… |
| Dumas–Pernet–Sedoglavic, July 2026 Table 1 | 25.455844122715… |
| PLinOpt’s published accurate-262 variant | 22.627416997969… as verified by Chen |
| Chen, November 20, exact rational 48-product scheme | 21.407339161598… |
| This schedule, first level | 16√2 ≈ 22.627417 |
| This schedule, two levels | 448, equivalent to √448 ≈ 21.16601 per level |
| This schedule, long-run factor per level | 14√2 ≈ 19.79899 |

These bounds use the Frobenius norms of the two inputs and the largest absolute output-entry error. The floating-point comparators in the first, second and fourth rows are reported as decimals of exact rational enclosures. The code brackets square roots using integer square roots on a decimal grid, then sums the outward intervals. Chen’s three cyclic choices for the output factor have mean output factors of 21.407339, 29.356320 and 22.390873 respectively. Simply repeating Chen’s published orientation gives the exact one-level factor raised to the recursion depth. Chen separately optimized the maximum-entry-input metric and reached approximately 117.689 in that metric. [Earlier 22.627 comparison](https://github.com/jeffchen006/tensor-rank-4x4/blob/822b2281116ae29b0ca3b947dfa4544b69258c0e/agents/ref/ACCURACY19.md)

### Why the factor holds at every depth

For each output j, each branch contributes the absolute output coefficient times the two input-vector lengths. Divide these nonnegative weights by √2. For the root, the sum of weights assigned to each of the four child states is exactly four at each of the sixteen output coordinates. At an inner node, the state s rotates both the second input coefficient matrix and output coefficient matrix by s columns. Branch r then enters state s + h[r] modulo four. For each output coordinate j, form the four-by-four matrix M[j] of weights summed by current and child state. The checker verifies that **every column of every M[j] sums to fourteen**.

For an output at depth L, the normalized total is the root row vector (4,4,4,4), multiplied by the L−1 transfer matrices selected by that output’s remaining digit sequence, then summed. The root row is a common left eigenvector of these matrices with eigenvalue fourteen. Restoring one factor √2 per level gives 16√2 × (14√2)^(L−1) for *every* output. The checker also directly adds all 2,304 leaf contributions at every output of a 16-by-16 product and recovers 448. A control repeating the root gives maximum factor 512 at that depth.

### Explicit roundoff bound for direct recursive sums

Consider real input matrices of size 4^L and the implementation that forms each specified linear combination by direct sequential summation. Use the usual scalar floating-point model with unit roundoff u, representable dyadic scheme coefficients, and no overflow or underflow. At a fixed leaf, an original entry of A reaches its linear form by a unique path through disjoint child blocks. Its exact coefficient is the product of the L local coefficients. The same holds for B. A fixed leaf product also has one path back to a fixed final output.

Expand the rounded result into leaf contributions and then input products, keeping the individual relative roundoff factors on each path. A 16-term input dot takes at most 16 factors along any one path (one coefficient multiplication and at most 15 additions); a 48-term output dot takes at most 48. Both input paths, the output path and the leaf multiplication together give at most 80L+1 factors. Each monomial coefficient therefore differs from its exact path coefficient by at most its absolute value times (1+u)^(80L+1)−1. Summing absolute errors and applying Cauchy–Schwarz to the two input contractions at each leaf gives

```text
max_entry |computed C − AB|
  ≤ ((1+u)^(80L+1) − 1) · 16√2 · (14√2)^(L−1) · ||A||F · ||B||F.
```

This derivation covers direct summation. A different arithmetic graph with shared subexpressions can introduce other cancellation and rounding paths. A timing or floating-point error claim needs a specified implementation. The literal unshared formulas use 752 additions/subtractions at the root and 704 per child, excluding constant scalings. The optimized published programs can reuse many intermediates. All comparisons here retain 48 bilinear products per level.

### Prior work checked

Branch-dependent permutations in recursive matrix multiplication have a long history. Ballard and colleagues studied nonuniform nonstationary algorithms and used them to improve numerical stability estimates. The contribution under examination is the explicit four-state schedule and its particular exact transfer identity for this rank-48 family. [Ballard et al., SIAM 2016](https://doi.org/10.1137/15M1032168)

The December 2, 2026 search covered OpenAlex citations of the July paper, DataCite title and description queries, and direct Zenodo queries on matrix multiplication, growth factors and nonstationary schedules. The November Chen preprint is a stronger single-level comparator than the July paper. I found no preceding report of this particular four-state certificate. This search cannot establish global optimality or historical priority. Recent FP8 work optimizes a different expected-error functional on rank-seven Strassen and checks application-level behavior. [FP8 coefficient optimization](https://arxiv.org/abs/2609.26077) · [Prefix invariance](https://arxiv.org/abs/2609.39816)
