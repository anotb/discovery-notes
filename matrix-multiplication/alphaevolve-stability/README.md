# A smaller error-growth factor for the AlphaEvolve matrix multiplication family

Google DeepMind multiplied two 4×4 complex matrices using 48 products. Dumas, Pernet and Sedoglavic found rational formulas with the same product count and better numerical error bounds. This experiment changes which rational formula each recursive call uses. At two levels the resulting 16×16 multiplication has growth factor **448**, compared with **648** for two copies of the published Dumas formula and about **458.27** for two copies of Chen’s subsequent one-level improvement. All three use **2,304 products**. [DeepMind coefficients](https://github.com/google-deepmind/alphaevolve_results/blob/4226acbf237ff9ad10ba7673a2af127a2d8a5971/mathematical_results.ipynb) · [Dumas, Pernet and Sedoglavic, Table 2, v3](https://arxiv.org/html/2603.18699v3#S2.SS3) · [Chen’s November 2026 result](https://doi.org/10.5281/zenodo.24404332)

The metric is the coefficient-growth factor $\gamma_{\infty,2}$ in a first-order forward-error bound. It bounds amplification from the Frobenius norms of the inputs to the largest absolute output error. Taking $k$ levels together as one bilinear formula gives the following **exact** factor, equal at every output coordinate:

$$\gamma(k)=(16\sqrt{2})(14\sqrt{2})^{k-1}.$$

The effective factor per level tends to **19.79899**. Chen’s stationary factor is 21.40734, the Dumas v3 stationary factor is 25.45584, and applying the same coefficient formula to the released AlphaEvolve complex arrays gives 44.67658. A single level of our construction gives 22.62742, a value already reported in Chen’s work. The contribution here is the branch schedule and its exact growth at every depth. Earlier work on Strassen established the general idea of changing algorithms at different nodes of a recursion. [Ballard et al., §5.2](https://doi.org/10.1137/15M1032168) · [Recent work on alternative-basis stability](https://doi.org/10.1007/s00211-026-01531-9)

At the fixed size 16×16, a separate construction lowers the factor further to **434.88743** at the same 2,304-product count. It combines a rational variant of Chen’s outer formula with 48 individually scaled inner formulas. The floating-point tests below refer to the four-state dyadic schedule. [Mixed construction and independent checks](mixed/)

## How the schedule works

For one product $r$ let $U_r,V_r,W_r$ be its two coefficient matrices and its output matrix. Define its contribution to output $j$ as $a_{jr}=|W_r[j]|\lVert U_r\rVert_F\lVert V_r\rVert_F$. The largest row sum of $a$ is the growth factor. Under recursive composition a coefficient vector is a Kronecker product along a path, so the Frobenius norms and absolute output coefficients multiply. Summing those nonnegative contributions over every path gives the growth of the flattened formula. This is equation (4) of Dumas et al. applied to a larger base algorithm.

Start with the authors’ June 2026 PLinOpt coefficients named `4x4x4_48_accurate`. The two small integer matrices $R,S$ in the schedule have two signed unit entries per row and column and satisfy $RR^T=SS^T=2I$. Replace each term by

$$U'_r=M U_r,\qquad V'_r=V_r N,\qquad W'_r=M W_r N/4.$$

This computes $M[(M^T A)(B N^T)]N/4=AB$. Use $(M,N)=(R,R)$ at the root and $(S,R)$ below it. All coefficients are dyadic rationals. At an inner node in state $s$, roll the columns of both $V'$ and $W'$ by $s$ slots; this is a permutation of the input and output wiring. Each product at the root sends its child to the state listed in `child_column_shifts`. At an inner node, product $r$ sends its child to state $(s+h_r)\bmod4$, where $h$ is the second 48-entry table. [Matrices and routing](schedule.json) · [Source files with immutable links and SHA-256 digests](sources.json)

All contributions in these two formulas are integer multiples of $\sqrt{2}$. For each root output, each of the four states receives a total of exactly $4\sqrt{2}$ from the 48 products. At each inner level fix an output coordinate and a destination state. For each of the four incoming states, sum the contributions of the branches routed to that destination. The combined sum is **$14\sqrt{2}$**, for each of the 16 coordinates and each destination. Thus the equal four-state vector at the root stays equal at every level; its weight per state is multiplied by $14\sqrt{2}$. Summing its four entries proves the displayed formula. The integer verifier checks the transfers directly and expands all 256 depth-two entries and 4,096 depth-three entries as controls.

The lower bound for reindexing the published competitors is also simple. The mean growth over all output coordinates of a stationary formula is invariant under row and column permutations. Its mean after $k$ levels is the original mean to the power $k$, even when every node chooses its own permutation. This follows by first averaging each child’s outputs and then the parent’s. The maximum is at least the mean. Allowing a cyclic interchange of the three tensor roles at each node gives a lower bound using the smallest of the three means. These floors for free permutations and cyclic role changes are 37.37356 for Google, 21.31371 for Dumas v3 and 21.40734 for Chen. Other changes of basis can alter the means. Global optimality over all algorithms is open.

For each fixed $k$, the flattened algorithm can itself be repeated as an ordinary stationary base of size $4^k$. Its error-bound exponent under the published theorem is $\log_{4^k}\gamma(k)$. It is 2.202 for $k=2$, 2.186 for $k=3$, and tends to 2.154. These are numerical error-bound exponents. The algebraic multiplication exponent for this family is $\log_4 48$ throughout. Constants in the floating-point bound depend on the program used for the linear forms. For the literal scalar program using direct dot products, there is also a bound at every depth. In real round-to-nearest arithmetic with unit roundoff $u$ and no underflow or overflow, a fixed input-coordinate path through $k$ transform stages on each of the two operands and $k$ output stages incurs at most $80k+1$ scalar roundings. Expand the rounded result along paths, use $|(1+\delta_1)\cdots(1+\delta_m)-1|\le(1+u)^m-1$, then use Cauchy–Schwarz on the two Kronecker coefficient vectors at each leaf. The resulting max-entry error is bounded by $[(1+u)^{80k+1}-1]\,\gamma(k)\,\lVert A\rVert_F\lVert B\rVert_F$. Common-subexpression programs have different rounding paths.

## What happened in float32

We compared the four-state implementation with the released formulas on 480 input pairs. The six test groups used 16×16 or 64×64 matrices with independent real Gaussian entries, independent complex Gaussian entries, or opposing powers of two on the inner dimension. The same dense linear-form evaluation was used for each fast scheme. Reported error is the largest absolute entrywise difference from a float64 or complex128 reference divided by the product of the input Frobenius norms.

| Size and input | Median error, AlphaEvolve | Dumas v3 | Chen | Four-state | Classical BLAS |
| --- | ---: | ---: | ---: | ---: | ---: |
| 16, real | 5.52e−8 | 3.25e−8 | 3.48e−8 | 3.28e−8 | 5.20e−9 |
| 16, complex | 5.59e−8 | 3.13e−8 | 2.79e−8 | 2.77e−8 | 4.22e−9 |
| 16, scaled | 5.10e−8 | 2.67e−8 | 3.44e−8 | 2.55e−8 | 1.06e−12 |
| 64, real | 3.44e−8 | 1.68e−8 | 1.59e−8 | 1.46e−8 | 2.05e−9 |
| 64, complex | 3.47e−8 | 1.38e−8 | 1.27e−8 | 1.19e−8 | 1.32e−9 |
| 64, scaled | 3.39e−8 | 1.51e−8 | 2.10e−8 | 1.33e−8 | 5.86e−13 |

The four-state formula had less error than AlphaEvolve on 474 of 480 pairs, Dumas v3 on 310 and Chen on 313. Classical multiplication had less error on all 480. Against the stationary version of our own root formula, the four-state schedule won 230 of 480. Its smaller worst-case coefficient-growth factor gives no general guarantee that typical inputs benefit from switching. The counts describe this implementation and these fixed inputs. [All results](float32-results.json) · [Experiment](experiment.py)

On the twelve archived FeMoco orbital factorizations, the four-state formula had a smaller maximum entry error than Google’s released formula in every overlap matrix. Ordinary matrix multiplication was more accurate across all twelve. [Orbital overlaps, both error measures and the replay](femoco/)

## Cost and replay

There are exactly 48 bilinear products at each node. In a straightforward unshared implementation the root needs 752 additions/subtractions and the interior needs 704, plus 624 and 720 non-unit coefficient scalings respectively. The corresponding counts are 760 and 672 for PLinOpt’s accurate source. Alternatively one can use the authors’ straight-line program with 284 additions, subtractions and scalings. Applying the four signed two-term transforms and the final output scaling costs at most 80 more, for a bound of 364 such operations per node. This count follows the usual convention in which an isolated sign change is free. A tuned BLAS kernel, memory traffic, and wall-clock speed were outside this comparison. Google’s source uses complex coefficients; for real inputs it still uses complex intermediate products.

Run these commands here with Python 3 and NumPy. The first run downloads the pinned public inputs into the system temporary directory. All tensor identities and squared growth entries for the new formulas are checked using bounded integer arithmetic. The auxiliary checker reconstructs Chen’s rational identity with arbitrary-precision integers and verifies the upstream straight-line programs on every input basis vector.

```sh
python check.py
python comparators.py
python experiment.py
```

The upstream algorithms and coefficient data are credited to Google DeepMind, Jean-Guillaume Dumas, Clément Pernet, Alexandre Sedoglavic and Zhiyang Chen. Downloaded files retain their original terms.

An independent implementation checks every tensor coefficient and gives a direct roundoff bound for the stated summation order. [Independent proof and replay](independent/)
