# Independent quartic and handedness check

At the critical parameter of each interaction, the 32-charge shell remains a strict local minimum modulo rotation. The fourth-order energy after the positive-curvature modes relax is strictly positive in every soft direction. Just past the crossing, the lowest nearby configurations form two mirror-related families with proper symmetry $D_3$.

The verifier uses explicit Cartesian coordinates for a regular icosahedron and its dual dodecahedron. It starts from the previously established parameter intervals and the transverse fivefold eigenvalue crossing. Three even displacement coordinates fix rotations. At antipodal sites the five critical displacements have equal Cartesian velocity, so inversion changes the sign of each soft displacement. The remaining odd and even Hessian blocks are certified positive on the entire original parameter bracket. The verifier bisects the root enclosure ten times and solves for the kernel as a graph over five dyadic directions. [Original Hessian and interval calculation](../../)

## Expanding the physical energy

Use the chart $p(v)=p\sqrt{1-|v|^2}+v$, with $v$ tangent at $p$. For sites $p,q$, velocities $v,w$, set $a=p\cdot q$, $l=v\cdot q$, $h=w\cdot p$, $n=|v|^2$ and $m=|w|^2$. The coefficients of orders one through four in the squared distance along $(tv,tw)$ are

$$
-2(l+h),\quad a(n+m)-2v\cdot w,\quad ml+nh,\quad a(n-m)^2/4 .
$$

Arb power series provide the radial potential coefficients as a function of squared distance. Their composition with this series gives the bare fourth-order energy. Mixed forward differences on integer points recover all 70 coefficients of the homogeneous quartic in the five kernel coordinates. The cubic is zero on the kernel by inversion. Its derivative into the even complement gives a quadratic vector $g(x)$ obtained by polarization. The relaxed fourth-order energy is $Q_4(x)-g(x)^T H_{\rm even}^{-1}g(x)/2$. The odd hard modes have no quadratic forcing.

Write the quartic as a quadratic form in the 15 monomials $x_ix_j$. The checker can add a multiple of $\operatorname{tr}(Z^2)-\operatorname{tr}(Z)^2$, which vanishes at $Z=xx^T$. A dyadic congruence followed by interval diagonal dominance certifies a positive margin. Both calculations use the same positive energy rescalings as the Hessian proof. One representative of each antipodal pair contributes to the tangent norm in the table.

| Interaction | Verified monomial Gram margin | Relaxed quartic, unit threefold tangent | Relaxed quartic, unit fivefold tangent |
| --- | ---: | ---: | ---: |
| Yukawa | 541 | 1003.68 to 1003.70 | 4321.72 to 4321.74 |
| Riesz | 13 | 26.575 to 26.577 | 105.987 to 105.989 |

The Gram margin depends on coordinates. The comparison of energies at equal physical tangent norm determines the ordering of directions.

## The two preferred branches

The critical representation of the proper icosahedral group is its five-dimensional irreducible representation, equivalent to the sum-zero subspace of its action on six antipodal vertex pairs. The checker constructs the action of physical threefold and fivefold rotations on these axes. Its 60 exact permutations give one quadratic invariant and two quartic invariants by the cycle-index calculation. The quartics $|x|^4$ and $\sum_i x_i^4$ are independent. An invariant quadratic norm is unique up to scale.

In the six-axis coordinates the threefold fixed line has two groups of three equal entries. The fivefold fixed line has one group of five and one remaining entry. At unit norm their sums of fourth powers are $1/6$ and $7/10$. To evaluate these physical directions the checker averages local tangent seeds over each cyclic group, then projects onto the enclosed critical kernel using its metric. The higher fivefold energy in both models proves that the coefficient of $\sum_i x_i^4$ is positive.

At fixed norm, Cauchy–Schwarz gives $\sum_i x_i^4\ge1/6$, with equality precisely at three positive and three negative equal-magnitude entries. At these points the constrained angular Hessian is $4/3$ times the identity. The verifier checks that the 20 choices split into two proper-rotation orbits of ten, with complementary triples in different orbits. A triple stabilizer has order six and acts as $D_3$. Inversion exchanges the two orbits.

For a positive parameter excess $\delta$, scale the relaxed soft displacement by $\sqrt\delta$. After dividing energy differences by $\delta^2$, the leading potential is a negative multiple of $|x|^2$ plus the positive relaxed quartic. Its radial and angular curvatures at the preferred directions are positive. The implicit function theorem gives persistent local minima; compactness and the strict angular selection give the two lowest local families. A rotation-orthogonal slice makes the finite icosahedral symmetry explicit. Changing from the coordinate slice in the verifier preserves the leading reduced quartic on the tangent quotient. This is local branch selection near the finite-range stability crossing. Fowler and colleagues discuss Danzer’s earlier threefold packing in the hard-contact problem. [Fowler and colleagues, packing analysis](https://doi.org/10.1098/rspa.2008.0164)

Run `python verify.py yukawa` and `python verify.py riesz` with NumPy and python-flint installed. All verification code is in this directory. [Verifier](verify.py)
