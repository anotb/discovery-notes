# A 32-charge shell buckles into a mirror pair

At each of the two critical interaction ranges, the icosahedral shell of 32 equal charges is still a strict local energy minimum, apart from rigid rotations. Its five soft directions have zero quadratic and cubic energy there. Their first restoring force comes from a positive fourth-order energy term.

Just past the transition, the lowest-energy shapes in a sufficiently small neighborhood come in **two handed forms**. Each has a threefold axis and three perpendicular twofold axes, the rotation group $D_3$. Reflection turns one into the other. The displacement grows as the square root of the distance past the transition, and the local energy gain grows as that distance squared. This holds for both the screened Coulomb interaction and the inverse-power interaction. The global minimum over all 32-charge configurations remains a separate problem. [Geometry and critical parameters](../)

Fowler and colleagues found the five-dimensional odd flex of the 60 shortest contacts and listed several symmetry-lowering paths. Their hard-sphere examples include Danzer’s $D_3$ packing and Goldberg’s $D_5$ packing. Here the energy of all 496 interacting pairs selects the $D_3$ path locally at the onset of buckling. The argument does not continue the branch to hard-sphere packing. [Fowler et al., section 4(d)](https://doi.org/10.1098/rspa.2008.0164)

![Two mirror-related relaxed shells at screening parameter 42 and a branching plot of the upper triplet’s azimuth against screening strength](mirror-branches.png)

In a numerical relaxation at $\kappa=42$, the three upper icosahedral vertices each twist by 3.07° about the threefold axis. The opposite branch twists the other way. Their energy is 0.154106% below the unbuckled shell at the same screening. The two drawings follow each charge’s measured displacement along its great circle and enlarge it fourfold. The graph shows the unscaled angles from seven numerical relaxations. Each calculation checks all 61 nonrotational curvatures at the relaxed geometry. At the illustrated parameter a separate interval calculation proves that a chiral strict minimum lies within $2^{-31}$ in each local chart coordinate of the stored numerical configuration. The certified energy gain is between 0.1540% and 0.1542%. [Finite-amplitude certificate](finite_branch.py) · [Coordinates and measured energies](branches.json) · [Generate the figure with SciPy and Matplotlib](plot_branches.py)

## The energy on the soft modes

For each site $p_i$ of the unit sphere, write a nearby point as $(p_i+v_i)/\sqrt{1+|v_i|^2}$ with $v_i$ tangent to the sphere. Antipodal sites use the same Cartesian tangent basis. A field with equal velocities at opposite sites is odd under spatial inversion. A field with opposite velocities is even. Infinitesimal rotations are even. In the even space we choose the 29-dimensional subspace orthogonal to rotations. Together with the 32 odd directions this gives a local slice through rigid rotations, invariant under the symmetries of the original shell.

The [Hessian certificate](../) isolates a critical parameter for each potential, with five zero curvatures and 56 positive ones at the critical point. Within each published bracket our checker proves positivity on the 29 even directions and 27 independent odd directions. Let $D$ be a matrix of these 27 odd columns and $F$ a five-column complement. The five columns

$$X=F-D(D^T H D)^{-1}D^T H F$$

span the exact kernel at criticality. This follows by the Schur complement and the known nullity. The calculation encloses $X$ over the entire critical bracket. All five kernel fields are odd. Their cubic energy vanishes under inversion.

Write $x$ for coordinates in $X$, $E$ for the positive even Hessian, and $g(x)$ for the even gradient of the cubic energy at $Xx$. Its entries are quadratic in $x$. The absence of a cubic term with three odd arguments also eliminates the gradient in hard odd directions. Minimizing the hard displacements to second order gives the reduced quartic

$$Q(x)=Q_{\mathrm{raw}}(Xx)-\tfrac12 g(x)^TE^{-1}g(x).$$

The implicit function theorem applies because the hard Hessian is positive. One can take the orthogonal complement of the kernel when reducing the energy. The 27 auxiliary columns $D$ above serve to compute $X$.

Here is the pair expansion used by the verifier. Put $A=p_i\cdot p_j$, $B=v_i\cdot p_j+p_i\cdot v_j$, $C=v_i\cdot v_j$, and $n_i=|v_i|^2$. With $v$ replaced by $tv$, the squared distance has coefficients

$$
d_1=-2B,\quad d_2=A(n_i+n_j)-2C,\quad d_3=B(n_i+n_j),\quad
d_4=C(n_i+n_j)-A[3(n_i^2+n_j^2)/4+n_i n_j/2].
$$

For the pair energy $f$ as a function of squared distance, write $f_j=f^{(j)}(r^2)/j!$. The cubic is $f_1d_3+2f_2d_1d_2+f_3d_1^3$. The quartic is $f_1d_4+f_2(d_2^2+2d_1d_3)+3f_3d_1^2d_2+f_4d_1^4$. Differentiating the cubic in an even direction gives its contribution to $g$.

## Why the selected direction is chiral

The rotation group $A_5$ permutes the six fivefold axes of the icosahedron. Its action on the sum-zero subspace of six real amplitudes is the five-dimensional irreducible representation. The action on axes is doubly transitive, giving irreducibility on the sum-zero subspace. There is only one five-dimensional irreducible representation of $A_5$. Thus these six amplitudes, $y_1+\cdots+y_6=0$, give coordinates on the soft space. Use an equivariant isometry with $\sum y_i^2$ equal to half the squared Cartesian norm of the physical field. Their common overall sign is a choice of convention.

There are exactly two independent fourth-degree invariants. The traces on symmetric fourth powers for the identity and rotations of orders two, three and five are 70, 6, −2 and 0 respectively, obtained from their permutation cycles on the six axes. The invariant dimension is $(70+15\cdot6-20\cdot2)/60=2$. Two independent examples are $(\sum y_i^2)^2$ and $\sum y_i^4$. Consequently

$$Q=\alpha\left(\sum y_i^2\right)^2+\beta\sum y_i^4.$$

To determine the sign of $\beta$, evaluate $Q$ on the unit line fixed by a fivefold rotation and compare it with its mean on the soft unit sphere. On that line the six coordinates are proportional to $(5,-1,-1,-1,-1,-1)$, with $\sum y_i^4=7/10$ after normalization. The sphere average of the same invariant is $5/14$. The verifier computes the first value by averaging a kernel field over the five rotations. It computes the sphere mean by contracting the quartic with the inverse metric of $X$.

| Interaction | Interval for $\beta$ | Interval for the minimum of $Q$ on the soft unit sphere |
| --- | ---: | ---: |
| Screened Coulomb | (6,000, 6,400) | (980, 1,020) |
| Inverse power | (145, 155) | (25, 29) |

The energy units in the table include the positive scale factors $e^{0.64\kappa}$ and $0.64^s/s$, respectively. The sign and shape selection are independent of this rescaling.

Because $\beta>0$, the minima on the unit sphere have all six squared amplitudes equal. The sum-zero constraint requires three positive and three negative amplitudes. These are 20 isolated minima. The angular Hessian of $\sum y_i^4$ there is $4/3$ times the identity on the tangent space. The verifier enumerates all 60 rotations: the 20 triples split into two orbits of 10, interchanged by taking the complement, and each stabilizer has order six with three elements of order two. Thus its group is $D_3$. Inversion exchanges the two orbits. No improper rotation fixes a selected direction.

Let $\delta$ be the parameter distance past criticality. The previously certified Hessian crossing is transverse. On the soft kernel its first parameter derivative is a negative scalar in the invariant metric by irreducibility. Substitute $y=\sqrt\delta\,w$ into the reduced energy difference and divide by $\delta^2$. On bounded $w$ this converges with its first two derivatives to $-a|w|^2+Q(w)$ for some $a>0$. The quartic is positive in every direction, so the minima in a fixed small neighborhood have $|y|$ bounded above and below by positive multiples of $\sqrt\delta$. Their scaled limits minimize this last polynomial. Its twenty nonzero minima are nondegenerate, including the radial direction. Each therefore continues uniquely for sufficiently small positive $\delta$, preserving its stabilizer. Full symmetry gives them equal energy. After identifying rigid rotations and indistinguishable charges, the twenty directions describe a mirror pair.

## Interval check

Run from this folder using NumPy and python-flint.

```sh
python prove.py yukawa
python prove.py riesz
python finite_branch.py
```

The checker evaluates derivatives, solves for hard displacements and reconstructs the reduced quartic with Arb intervals. Floating-point eigensystems propose dyadic coordinate changes. Interval congruences and strict diagonal dominance certify the signs. A second positivity test works directly with the 15 pair monomials $z_{ij}=x_ix_j$. Adding a multiple of $\sum_{i<j}(z_{ij}^2-z_{ii}z_{jj})$, identically zero on those monomials, gives a positive Gram matrix in each case. The Hessian root bracket and geometry come from the parent calculation. [Verifier](prove.py)



The finite-amplitude check uses the stored decimal coordinates as a seed. After normalizing the seed, it computes the gradient and encloses the full 61-dimensional Hessian in a tangent-chart box. A preconditioned Newton map contracts that box into itself, and the Hessian is positive throughout it. To distinguish the mirror, the verifier compares the sorted pairwise dot products at each possible image of an anchor. Three noncoplanar anchors allow six images of their ordered triple. All six preserve the sign of its determinant, which rules out every improper symmetry. The finite check establishes a local minimum at $\kappa=42$ independently of the asymptotic branch proof. To redraw the figure use `python plot_branches.py`. Its optional `--refit` reruns the numerical optimizations into separate files.

An independent implementation used explicit dual-polyhedron coordinates, a different local chart and interpolation of directional energies. It verifies the fourth-order restoring energy and the threefold preference for both interactions. [Independent proof and replay](independent/)

A continuous path can switch the shell’s handedness without straightening it completely. Near onset the least barrier is 34.06% of the well depth for screened Coulomb repulsion and 31.83% for power-law repulsion. [Switching path and barrier proof](switching/)

Rahil Banthia
