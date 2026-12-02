# Integrating on the square pyramid

For the five-node element used to join brick and tetrahedral meshes, six interior points integrate both its rational mass and stiffness matrices exactly on affine cells with constant material. Keeping every square symmetry and positive weights takes eight. [Six-point formula and lower bound](rational-element/)

The formulas below give interior sample points and positive weights for integrating ordinary polynomials on the reference pyramid. Two independent interval calculations certify each rule. [Submission to the Quadrature Rules Encyclopedia](https://github.com/quadraturerules/quadraturerules/pull/137)

| Polynomial degree | Evaluations | Published fully symmetric comparison | Coordinates and proof |
| --- | ---: | ---: | --- |
| 6 | 22 | 23 | [Coordinates](nodes.csv) · [Proof](certify.py) |
| 7 | 30 | 31 | [30-point rule](degree-seven/) |
| 8 | 41 | 44 | [41-point rule](degree-eight/) |

The comparison uses rules with all eight symmetries of the square. The new rules retain fewer symmetries. For the degree-eight rule, a function symmetric under exchange of the horizontal coordinates takes 27 evaluations, compared with 29 for the published rule using that same symmetry. [Published comparison](https://arxiv.org/html/2601.14488v1#S6)

For pyramids with distorted bases, we proved that four-point Gauss integration can miss a single stiffness component and gave a certificate for its size. It reaches 26.48% of the energy in one Gmsh tutorial cell. The conductance error in a complete 5,101-node pipe test is only 0.081 ppm. [Warped cells, heat-flow test and proof](warped-element/)

## The degree-six rule

This rule integrates every polynomial of total degree at most six on the reference pyramid below. The CSV gives rounded coordinates and weights for numerical use. Two interval proofs locate an exact rule near those decimals. [Nodes and weights](nodes.csv)

```text
0 ≤ z ≤ 1,    |x| ≤ 1−z,    |y| ≤ 1−z.
```

Every point is strictly inside the pyramid and every weight is positive. The rule preserves the reflection `(x,y,z) → (y,x,z)`. Eight points lie on the mirror plane and the remaining fourteen form seven mirrored pairs. The weights in the CSV sum to the pyramid's volume, `4/3`. To integrate `f`, sum `volume_weight * f(x,y,z)` over the 22 rows.

Diallo and Worku's 2026 Table 6 lists **23 points** for the same polynomial degree under full square symmetry, as does the earlier Jaśkowiec–Sukumar comparison. The 22-point rule uses one fewer function evaluation and retains one of the square's reflections. Global minimality and historical priority are unverified. [Diallo and Worku, Table 6](https://arxiv.org/html/2601.14488v1#S6.T6) · [Jaśkowiec and Sukumar](https://doi.org/10.1002/nme.6528) · [Witherden and Vincent](https://arxiv.org/abs/1409.1865)

An independent comparison reproduced a **22-point asymmetric rule** using Slobodkins and Tausch's public `gen-quad` code at its November 2024 revision. Running `gquad::ComputeAndOutputPyramids3D({6},gquad::SearchWidth{3})` produced an interior rule with 22 distinct heights and no square symmetry. The point count is therefore attainable with prior software. The rule here preserves a diagonal reflection at that count and comes with a direct existence proof. [Pinned `gen-quad` source](https://github.com/arkslobodkins/gen-quad/tree/2abe4f0744bc0e92f07f426e55dd356ca45d3921) · [Slobodkins and Tausch](https://doi.org/10.1016/j.camwa.2023.06.001)

Jaśkowiec and Sukumar also published nonsymmetric pyramid rules for degrees 2 through 20. Their degree-six node count requires a separate comparison with their supplementary data. [2021 addendum](https://doi.org/10.1002/nme.6600)

At least 20 nodes are necessary for any degree-six formula on this domain. The space of cubic polynomials has dimension 20. On fewer than 20 nodes a nonzero cubic vanishes at every node, while its square has positive volume integral. This argument leaves 20- and 21-node formulas as possibilities.

**Seven off-plane pairs are necessary for a rule with this mirror.** The antisymmetric cubics form a seven-dimensional space. Each has the form `(x−y)s`, where `s` lies in the span of `1`, `x+y`, `z`, `(x+y)²`, `(x+y)z`, `z²` and `xy`. Fewer than seven pairs would leave a nonzero antisymmetric cubic vanishing at every off-plane pair and everywhere on the mirror. Its square again contradicts degree-six exactness. The present rule attains this off-plane-pair bound.

If the integrand is invariant under `x↔y`, evaluate it once per pair and use the pair's combined weight. This takes **15 evaluations** here, compared with **16** for the published 23-node rule when exploiting the same reflection (nine on-plane points and seven pairs). The fully symmetric rule can exploit additional symmetries when the integrand has them.

## Verification

From this directory, the first command checks the rounded CSV with exact rational arithmetic. The second proves existence and positivity of a nearby exact rule using outward-rounded 256-bit ball arithmetic.

```sh
python replay.py
uv run --no-project --with python-flint==0.9.0 python certify.py
uv run --python 3.12 --script independent/cartesian.py
```

| Check | Result |
|---|---:|
| Maximum absolute error across all 84 monomials, rounded table | 1.16 × 10⁻²⁴ or less |
| Maximum absolute error across 32 seeded degree-six polynomials, rounded table | 1.68 × 10⁻²³ or less |
| Minimum volume weight, exact rule | greater than 0.009327 |
| Minimum slack in `z`, `1−z`, `1−z−abs(x)`, `1−z−abs(y)` | greater than 0.003625 |
| Minimum separation between nodes in the infinity norm | greater than 0.2548 |
| Absolute integration error for `z⁷`, rounded table | 6.4342 × 10⁻⁶ |

The certificate also checks the degree-seven error against the interval-enclosed exact rule. The decimal coordinates and weights in the CSV are each within `5.1 × 10⁻²⁵` of their certified values. [Rounded-data replay](replay.py) · [Interval certificate](certify.py) · [Starting and fixed parameters](rule.json)

The third command independently starts from the Cartesian CSV, selects free Jacobian columns by pivoted QR, and checks a separate contraction in physical coordinates at 192-bit precision. In a radius-`10⁻¹²` box it obtains a Lipschitz bound below `4.71 × 10⁻⁷` and a displacement below `6.28 × 10⁻²⁵`. This certifies existence directly near the distributed Cartesian table. [Independent Cartesian checker](independent/cartesian.py)

## Construction and proof

We started from the published 23-node fully symmetric rule, removed an on-plane node, let the remaining orbits retain only the diagonal mirror, and fitted moments numerically. We searched in a collapsed Jacobi–Legendre basis. The certificate evaluates Cartesian monomials through a separate formula. [Published starting rule](https://github.com/mdiallo-fula/SymmetricPositiveInteriorCubatures.jl/blob/354d5f2152d7bdd2680c16bd127d7091796c1a97/data/published-results/pyr/expanded/%28degree%2Cnodes%29%3D%286%2C23%29.csv)

For exponents `a,b,c` the integral of `xᵃyᵇzᶜ` is zero when `a` or `b` is odd. Otherwise the integral is

```text
4 · (a+b+2)! · c! / [(a+1)(b+1)(a+b+c+3)!].
```

The proof works with the volume-normalized weights in `rule.json` and divides the displayed integral by `4/3`. In that file, `x=(1−z)u` and `y=(1−z)v`. A diagonal orbit has three parameters `(u=v,z,w)`. A paired orbit has four `(u,v,z,w_total)`, and each of its two nodes gets half the orbit weight. The formula therefore uses 52 parameters. Mirror symmetry reduces the 84 moment equations to 50 by retaining `a ≥ b`. We fix parameters 18 and 41 (zero-based) to the exact decimals `0.8943143` and `−0.4702755`, respectively.

Starting from the supplied decimals, the checker refines the other 50 coordinates and builds a box of radius `2⁻¹⁰⁰` around their dyadic midpoints. For `F` the vector of moment residuals, `m` its center, and `L` a fixed approximation to `DF(m)⁻¹`, it verifies `||LF(m)||∞ < 3 × 10⁻⁷³` and `sup ||I−L DF||∞ < 6.5 × 10⁻²⁵` on the whole box. The map `q → q − L F(q)` contracts the box into itself; `L` is invertible because `L DF(m)` differs from the identity by norm less than one. Its unique fixed point is a root of the moment equations. The checker then examines all 84 moment enclosures, all node pairs, and all facets.

The guarantee concerns polynomial integration on the reference domain and its affine images. For a mapped finite element, exactness depends on the pulled-back integrand, including the Jacobian determinant. Rational pyramid shape functions and curved mappings require their own checks. Depending on an implementation, full symmetry can also reduce storage or simplify assembly. [Quadrature for high-order pyramidal elements](https://www.math.u-bordeaux.fr/~durufle/article/PyramidsHdivCicp.pdf)
