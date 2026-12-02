# How much can diagonal rescaling improve the comparison?

Consider the released AlphaEvolve coefficients, the Dumas–Pernet–Sedoglavic accuracy formula, and Chen’s November 2026 accuracy formula. At each recursive call choose any of the three formulas, any cyclic placement of its tensor factors, any permutation of each of the three four-dimensional index spaces, and any invertible diagonal rescaling of those spaces. For this family the largest coefficient-growth entry of a depth-`k` formula exceeds `21.282^k`. At depth two the floor is **452.923524**. Our separate rational 16-by-16 construction gives **434.88743**. These are bounds on the flattened coefficient-growth factor for Frobenius inputs and maximum-entry output.

| Published coefficients | Lowest certified mean over the three cyclic roles, rounded down |
| --- | ---: |
| Google AlphaEvolve | 37.2692 |
| Dumas–Pernet–Sedoglavic, v3 “Here” | 21.3043 |
| Chen, November 2026 | 21.2823 |

## A certificate for a single level

Write each term of the bilinear formula as input matrices $U_r,V_r$ and an output matrix $W_r$. Its coefficient-growth entry at output $i,j$ is $\sum_r |W_{r,ij}|\|U_r\|_F\|V_r\|_F$. Let $m$ be the mean of all 16 output entries. The three log-diagonal vectors $p,t,s$ transform a coefficient of $U$ by $e^{t_j-p_i}$, one of $V$ by $e^{s_j-t_i}$ and one of $W$ by $e^{p_i-s_j}$. Phases of diagonal entries drop out. Permutations only relabel the scalings or the averaged entries.

Assign nonnegative rational masses $a_{r,ij}, b_{r,ij}, c_{r,ij}$ to the nonzero entries of $W,U,V$ respectively. Require the total mass of $a$ to be one, and the three masses within every term $r$ to have the same sum $d_r$. Balance $a$’s row marginal against $b$’s row marginal, $b$’s column marginal against $c$’s row marginal, and $c$’s column marginal against $a$’s column marginal, each summed over terms. Jensen’s inequality for the logarithm first applied across the outer summands of $m$ with weights $a$, and then inside the two squared norms with weights $b/d_r$ and $c/d_r$, gives

$$
\log m \ge
\sum_{r,i,j} a_{r,ij}\log\frac{|W_{r,ij}|}{16 a_{r,ij}}
+\frac12\sum_{r,i,j} b_{r,ij}\log\frac{|U_{r,ij}|^2 d_r}{b_{r,ij}}
+\frac12\sum_{r,i,j} c_{r,ij}\log\frac{|V_{r,ij}|^2 d_r}{c_{r,ij}}.
$$

The marginal constraints cancel all twelve log-diagonals exactly. The right-hand side uses the original unscaled coefficients. The certificate contains the integer numerators of the three mass arrays and one common denominator per formula and cyclic role. The entries follow standard tensor, row and column order over nonzero coefficients. [Rational distributions](diagonal-duals.json.gz) · [Independent replay of the inequalities](compare_diagonal.py)

The verifier checks every marginal by integer arithmetic. It uses exact rational squared magnitudes and Arb interval logarithms. From this folder run the following command.

```sh
uv run --no-project --with numpy --with python-flint==0.9.0 python compare_diagonal.py
```

## From a mean to a bound on recursive formulas

After two levels, the growth at an outer output digit $i$ and inner output digit $j$ is $\sum_r w_{r,i} g_{r,j}$, where $w_{r,i}$ is the nonnegative contribution of root term $r$ and $g_{r,j}$ belongs to its chosen child. The mean over $j$ is at least $L\sum_r w_{r,i}$ whenever every child has mean at least $L$. Averaging over $i$ gives at least $L^2$ if the root also has mean at least $L$. The same induction applies at every depth, with a separate formula and scaling choice at each node. The largest entry is at least the mean.

The dyadic root and inner formulas admit a sharper result. Each has a log-convex mean in $p,t,s$, since its summands are products of exponentials and square roots of sums of exponentials. At the identity their mean gradients vanish exactly, including for both cyclic reorderings. For the root the three minima are $16\sqrt2$, $12+7\sqrt2$ and $11+9\sqrt2$. For the inner formula they are $14\sqrt2$, $12+7\sqrt2$ and $11+9\sqrt2$. Signs and permutations preserve these minima. With the fixed root role and these inner choices, the recursion in the main note attains the lower bound $(16\sqrt2)(14\sqrt2)^{k-1}$ on worst-output growth even when every node can rescale independently. [Exact stationarity check](diagonal_certificate.py)

## The mixed 16-by-16 construction

The root comes from Chen’s released accuracy family with its published row-scale parameter replaced by $5/6$. The checker verifies the resulting tensor identity over the rationals. At each of its 48 child products we use the dyadic inner formula with a separate rational diagonal scaling and separate row and column permutations. Each of the 49 nodes has its own 12 scales. The file records all 49 sets and the 48 permutation pairs. Integer square roots enclose every term contributing to each of the 256 flattened output growth entries. All 2,304 block products and these extra scalings matter when implementing the formula. The certificate gives an accuracy metric, with no runtime or wall-clock speed claim. [Rational schedule](mixed-16.json) · [Exact identity and growth verifier](mixed_depth_two.py)

```sh
python diagonal_certificate.py
python mixed_depth_two.py
```

The separate standard-library audit encloses the mixed result between **434.8874292009137 and 434.8874292009191**. It checks all 49 tensor identities. Once the source files are fetched, this command runs the independent program from this folder.

```sh
python -c "import subprocess,sys; from pathlib import Path; sys.path.insert(0,str(Path('..').resolve())); from fetch import fetch,CACHE; fetch(); subprocess.run([sys.executable,'../independent/mixed_audit.py','mixed-16.json','../schedule.json',str(CACHE)],check=True)"
```

The three local scripts look for `fetch.py`, `formulas.py`, `check.py`, `sources.json` and the original four-state `schedule.json` in the parent folder. Pass `--source-dir PATH` to use a different location for those files. The fetcher downloads pinned originals into its temporary cache and checks their SHA-256 hashes. The lower bounds here apply to the three named published formulas under the stated changes of basis. General nondiagonal changes and other rank-48 decompositions are outside that comparison.

Coefficient sources are [DeepMind’s AlphaEvolve](https://github.com/google-deepmind/alphaevolve_results), [Dumas, Pernet and Sedoglavic](https://arxiv.org/abs/2603.18699), and [Zhiyang Chen](https://doi.org/10.5281/zenodo.24404332).
