# Independent Cartesian certificate and exact quartets

The 30-node rule integrates all 120 Cartesian monomials of total degree at most seven. It is invariant under the two vertical diagonal reflections and their composition, the half-turn. Under these symmetries the 30 rows in [nodes.csv](../nodes.csv) split into two singletons, ten pairs and two quartets. The normalized $z^8$ defect equals approximately $-1.090447\times10^{-6}$, hence the degree is exactly seven.

Run `uv run --python 3.12 --script cartesian.py` from this directory. The only numerical dependency is python-flint. The checker converts each decimal to an exact rational and each volume weight to its mass-one normalization by multiplying by $3/4$. It independently constructs the 40 Cartesian monomial equations with $a\ge b$ and $a+b$ even. Other monomials are obtained by exchange or have zero moments due to half-turn symmetry. Of the 42 independent orbit coordinates and weights, two are held fixed at their printed rational values. A 192-bit Arb contraction test proves an exact zero of the remaining square system in a box of radius $2^{-66}$. The center displacement is below $5.85\times10^{-25}$ and the Lipschitz bound is below $1.13\times10^{-14}$. This verifies an exact rule near the table on an independently chosen slice. The normalized weights exceed 0.0079060, Cartesian facet slack exceeds 0.0001503, and the pairwise max-norm distances exceed 0.1667 across the certified box.

## Eight analytically forced nodes

Each quartet consists of $(r,0,z),(-r,0,z),(0,r,z),(0,-r,z)$. Their heights, squared radii and individual volume weights are exact.

| Height $z$ | $r^2$ | Volume weight per node |
| ---: | ---: | ---: |
| $1/15$ | $56/75$ | $3125/87808$ |
| $1/3$ | $8/21$ | $49/1280$ |

To see why a general four-point orbit must lie on the coordinate axes here, take $H=xy(x^2-y^2)^2$. Both $H$ and $zH$ are invariant under the given symmetries, integrate to zero by oddness in $x$, and vanish at every diagonal node and both singletons. The two unknown remaining quartet contributions to these equations are at distinct heights, giving an invertible two-by-two Vandermonde matrix. Therefore each contribution vanishes. The weights are positive and $x^2\ne y^2$ for both quartets throughout the certificate box. This forces $xy=0$ in each. Thus all 30 exact nodes lie on four vertical planes, $x=0$, $y=0$, $x=y$ and $x=-y$.

Next set $G=(x^2-y^2)^2$. Again only the two quartets contribute. For $Gz^k$, $0\le k\le3$, integrating the square cross section at height $z$ yields a positive constant times $(1-z)^6z^k$. The quadratic having the two unknown heights as roots is therefore orthogonal to both $1$ and $z$ for the weight $(1-z)^6$. Its unique monic form is $z^2-2z/5+1/45$, giving the two heights above.

Let $w$ denote the normalized weight of one point. Solving the two linear moment equations for $G$ and $zG$ yields $4wr^4=5/84,1/60$ at the respective heights. Using $(x^2+y^2)G$ and $z(x^2+y^2)G$ yields $4wr^6=2/45,2/315$. Division gives $r^2$; multiplying $w$ by $4/3$ gives each listed volume weight. The checker independently evaluates all four right-hand sides as exact fractions.

## Scope of comparison

Diallo and Worku's Table 6 reports 31 nodes for this degree in both their fully symmetric reference rule and their comparison with Jaśkowiec and Sukumar. The 30-node formula retains the two diagonal reflections and half-turn. [Table 6](https://arxiv.org/html/2601.14488v1#S6.T6)

We also built the unrestricted Slobodkins–Tausch `gen-quad` at commit `2abe4f0744bc0e92f07f426e55dd356ca45d3921`. At degree seven, the best result across search widths 1–16, 20, 24, 28, 32 and 48 was 33. For reproduction, replace its `main.cpp` by [the tested driver](gen_quad_driver.cpp), build with `make MKL=0` and run `OMP_NUM_THREADS=1 ./quad.x 1`. These finite searches do not determine a global minimum. The nonsymmetric degree-seven pyramid table in Jaśkowiec and Sukumar's earlier addendum could not be inspected. Priority over that table remains unresolved. [Pinned prior software](https://github.com/arkslobodkins/gen-quad/tree/2abe4f0744bc0e92f07f426e55dd356ca45d3921) · [Nonsymmetric addendum and supplementary archive](https://doi.org/10.1002/nme.6600)
