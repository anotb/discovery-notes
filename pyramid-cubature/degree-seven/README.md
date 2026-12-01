# A 30-point degree-seven cubature rule on the square pyramid

The rule integrates every Cartesian polynomial of total degree at most seven on the square pyramid with $0\le z\le 1$ and $|x|,|y|\le 1-z$. All 30 nodes are distinct and strictly interior. Their positive weights sum to the volume $4/3$. The rule is invariant under reflection in either vertical diagonal plane and under a half-turn about the vertical axis. These symmetries split the rule into two singleton nodes on the vertical axis, five pairs on each diagonal plane, and two orbits of four.

[Download the Cartesian coordinates and volume weights](nodes.csv). Each row gives $x,y,z,w$. Approximate an integral by summing $w f(x,y,z)$ over the rows. The certificate bounds the absolute difference between each printed coordinate or weight and an exact one by $5.1\times10^{-25}$. The eighth-degree height moment fails, so the polynomial degree is exactly seven.

## Comparison

Diallo and Worku report 31 nodes for their fully symmetric positive-interior degree-seven formula, matching their cited previous count. The formula here uses 30 evaluations on an arbitrary integrand. For a function invariant under both diagonal reflections, both formulas take 14 evaluations after grouping equivalent points. The published fully symmetric formula can exploit additional integrand symmetries. The degree statement concerns ordinary Cartesian polynomials on a reference pyramid. Rational shape functions and curved elements need separate analysis. [Published Table 6](https://arxiv.org/html/2601.14488v1#S6) · [Reference coordinates](https://github.com/mdiallo-fula/SymmetricPositiveInteriorCubatures.jl/tree/354d5f2152d7bdd2680c16bd127d7091796c1a97/data/published-results/pyr/expanded)

Jaśkowiec and Sukumar also report nonsymmetric positive-interior formulas for degrees two through twenty. Their degree-seven node count and symmetry are unverified here. Global priority and minimality remain open in this comparison. [Addendum](https://doi.org/10.1002/nme.6600)

## Verify

Run these commands in this folder.

```sh
python replay.py
uv run --no-project --with python-flint==0.9.0 python certify.py
```

The first command uses exact rational arithmetic on the rounded CSV to check all 120 monomials, 32 seeded polynomials, positivity, interiority, and symmetry. The second proves the existence of an exact rule using 256-bit outward-rounded Arb arithmetic.

The search started with the published 31-node rule, retained half-turn symmetry, and deleted an axial point. Least squares with a collapsed Legendre–Jacobi basis and seed 731 gave a 30-node candidate. The extra diagonal symmetries suggested a reduction to 42 variables. Freezing two parameters at the values supplied in [the orbit data](rule.json) leaves a square system of 40 independent Cartesian moment equations. Unit-normalized moments vanish for odd $a$ or $b$. For even $a,b$, the moment of $x^a y^b z^c$ is $3(a+b+2)!c!/((a+1)(b+1)(a+b+c+3)!)$.

The interval verifier checks the map $q\mapsto q-LF(q)$, where $L$ is a midpoint inverse of the Jacobian at a refined center. The bound on its derivative in the box of radius $2^{-100}$ is below $8.11\times 10^{-25}$. Its displacement at the center is below $3.05\times 10^{-73}$. Contraction and strict self-mapping imply an exact root. Invertibility of $L$ follows from the derivative bound. The exact rule has minimum volume weight above $0.01054$, minimum algebraic facet slack above $0.0001503$, and minimum pairwise maximum-norm separation above $0.16677$.
