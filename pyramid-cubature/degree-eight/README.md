# A 41-point degree-eight cubature rule on the square pyramid

The rule integrates every Cartesian polynomial of total degree at most eight on the square pyramid with $0\le z\le 1$ and $|x|,|y|\le 1-z$. All 41 nodes are distinct and strictly interior. Their positive weights sum to the volume $4/3$. Thirteen nodes lie on $x=y$ and fourteen pairs are related by exchange of $x$ and $y$. The exact rule has precisely this one nonidentity symmetry among the square's eight symmetries.

[Download the Cartesian coordinates and volume weights](nodes.csv). Each row gives $x,y,z,w$. Approximate an integral by summing $w f(x,y,z)$ over the rows. The proof bounds the absolute difference between each printed coordinate or weight and an exact one by $5.1\times10^{-25}$. A ninth-degree height moment fails, so the polynomial degree is exactly eight.

## Comparison

Diallo and Worku give a 44-point fully symmetric rule at degree eight. Their coordinates have 14 nodes fixed by this diagonal mirror and 15 exchanged pairs. For a general integrand, the two rules evaluate it 41 and 44 times, respectively. For an integrand invariant under this one mirror, the counts are 27 and 29. The fully symmetric formula can exploit additional symmetries of an integrand. This comparison concerns ordinary polynomial integration on the reference pyramid. Rational finite-element bases and curved geometry require separate accuracy checks. [Published Table 6](https://arxiv.org/html/2601.14488v1#S6) · [Published node files](https://github.com/mdiallo-fula/SymmetricPositiveInteriorCubatures.jl/tree/354d5f2152d7bdd2680c16bd127d7091796c1a97/data/published-results/pyr/expanded)

Jaśkowiec and Sukumar also report nonsymmetric positive-interior formulas at degrees two through twenty. Their degree-eight node count and symmetry are unverified here. Global priority and minimality remain open in this comparison. [Addendum](https://doi.org/10.1002/nme.6600)

## Verify

Run the following commands in this folder.

```sh
python replay.py
uv run --no-project --with python-flint==0.9.0 python certify.py
```

The first command uses rational arithmetic on the rounded CSV to check all 165 monomials, 32 seeded polynomials, positivity, interiority, and symmetry. The second uses 256-bit outward-rounded Arb arithmetic to prove a nearby exact rule.

We started from the published 44-node rule, kept one diagonal mirror, removed one fixed node and one pair, then fitted 13 fixed nodes and 14 pairs. The initial fit used a collapsed Legendre–Jacobi basis with bounded least squares and seed 881. The proof instead uses the ordinary Cartesian moments. With volume normalized to one, the moment of $x^a y^b z^c$ vanishes for odd $a$ or $b$. Otherwise it equals $3(a+b+2)!c!/((a+1)(b+1)(a+b+c+3)!)$.

The [orbit parameters](rule.json) supply 95 variables for the 95 distinct moment equations under the mirror. With approximate inverse $L$ of the Jacobian at a refined center $p$, the verifier encloses the map $q\mapsto q-LF(q)$ on the box of radius $2^{-100}$ about $p$. Its derivative has infinity norm below $2.38\times10^{-23}$ and its displacement at $p$ is below $6.40\times10^{-72}$. Contraction and strict self-mapping give a root. Invertibility of $L$ follows from the derivative bound. The certified minimum volume weight exceeds $0.00572$, the minimum algebraic facet slack exceeds $0.00138$, and the pairwise maximum-norm separation exceeds $0.1440$.
