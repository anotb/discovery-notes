# Why the energy bounds survive assembly

Use four cyclic base vertices and one apex $A$. In collapsed coordinates the physical point is $X=A+tB(u,v)$, where $B$ interpolates the vectors from the apex to the base, bilinearly in $u,v\in[-1,1]$. A nodal field is $f=f_A+t b(u,v)$ with $b$ bilinear. Write $D$ for the absolute determinant with rows $B_u,B_v,B$. The volume Jacobian is $t^2D$. A consistently oriented, nonsingular element has four nonzero signed corner determinants of the same sign.

The physical gradient satisfies $B_u\cdot\nabla f=b_u$, $B_v\cdot\nabla f=b_v$ and $B\cdot\nabla f=b$. All of $D$ and the three components of $N=D\nabla f$ are bilinear in $u,v$. To see the cancellations, use the four generators $1,u,v,uv$. Form the rows $(g_u,g_v,g)$ for each generator. The four possible three-row minors are $1,u,-v,-uv$. Multilinearity gives the result for the determinant and each replaced-column numerator. The extrema of a bilinear determinant on the square occur at its corners. For constant positive material $M$, the energy after integration in height is

$$
E(f)=\tfrac13\int_{[-1,1]^2} N^T M N/D.
$$

## Gauss, Lobatto and the single correction

For one component of $N$ and any tensor polynomial $w$ of degree at most $n-1$ in each coordinate,

$$
\int N^2/D=\int(2Nw-Dw^2)+\int(N-Dw)^2/D.
$$

The tensor $n$-point Gauss rule integrates the first term exactly. Its maximum over $w$ is obtained by interpolating $N/D$ at the Gauss nodes. That maximum equals the Gauss approximation of the energy. The polynomial spaces are nested, so the approximations increase to the exact value. Positivity of $D$ gives convergence by polynomial approximation. Diagonalizing the constant material tensor extends this to every nodal energy.

For an upper bound, hold one coordinate fixed. The integrand is a sum of squares of affine numerators divided by a positive affine denominator. For each square, the difference between the chord joining its endpoint values and the function itself is a nonnegative constant times $(1-x^2)/D(x)$. Lobatto integrates the chord exactly. Its interior nodes and weights applied to the remainder are Gaussian quadrature for the measure $(1-x^2)dx$. The same variational argument there gives increasing lower bounds on the subtracted remainder. Thus Lobatto bounds decrease to the integral. Positive product weights allow the argument successively in both coordinates. [Independent proof and quotient-polynomial replay](independent/)

Let $\bar g_i$ be the volume mean gradient of nodal function $i$. The Gauss and Lobatto rules integrate $D$ and $D\nabla f$ exactly; their consistent part is $K_{0,ij}=V\bar g_i^TM\bar g_j$. The difference between a pointwise gradient and its volume mean annihilates the nodal data of every physical affine function. Those nodal data span four dimensions. Choose $h$ in their one-dimensional orthogonal complement, and normalize its largest component to one. Every shape-gradient fluctuation is consequently $h_i$ times the same vector field. This proves the single-scalar correction for each constant material. A nodal field with zero mean gradient can attain the full relative error in the correction: start with any field with nonzero $h$ component and subtract its mean-gradient affine function. The relative error quoted for the individual cell is therefore a worst-case energy ratio, not a norm chosen for the nodal coordinates.

## Bounding the residual

For the common fluctuation write its numerator as $N_0$. In a tensor polynomial basis $p_i$, solve $\int Dp_i p_j\,w_j=\int p_i N_0$ for the three components of $w$. These moments are rational if the vertices and material entries are rational. The Gauss coefficient $g$ is the captured energy divided by three. With $R=N_0-Dw$ and $s=\tfrac13\int R^T M R$ the exact correction obeys

$$
g+s/D_{\max}\le\theta\le g+s/D_{\min}.
$$

The residual is polynomial. Both $s$ and the four corner values use exact arithmetic. On a dyadic patch the formula still holds with the patch measure and its own corner bounds. Summing such enclosures for the globally centered field tightens the bound on the same matrix.

A geometry-only guarantee is available before computing the residual. For $n\ge2$ choose $w=N_0 p(D)$, where $p$ has degree at most $n-2$. It belongs to the admissible tensor polynomial space. On $[a,b]=[D_{\min},D_{\max}]$ choose $1-Dp(D)$ as the shifted Chebyshev polynomial of degree $n-1$, normalized to one at zero. Its maximum absolute value is $\delta=1/T_{n-1}((b+a)/(b-a))$. Hence $0\le\theta-g\le\delta^2\theta$. For $a=b$ the order-two rule is exact. These statements assume constant material, the five-node isoparametric space and a regular map.

## Enclosing an assembled Dirichlet output

Elementwise ordering of quadratic forms is preserved by assembly. The conductance for a unit temperature difference is the minimum unhalved Dirichlet energy over cap-compatible nodal fields. For any such trial $v$, its Lobatto energy bounds the exact discrete conductance from above. For the Gauss system let $r=(K_Gv)_{\rm free}$. The difference between its trial and minimum energies is exactly $r^T(K_G)_{\rm free}^{-1}r$.

For this mesh the tetrahedra alone provide a coercivity bound. On a tetrahedron of volume $V$ and longest edge $L$, the sum of squared nodal differences over its six edges is at most $6L^2|\nabla f|^2$. The verifier checks $V/(6L^2)>1/40000$ on every tetrahedron. Each of the 5,101 nodes is at most 17 tetrahedral edges from a prescribed cap node. For a variation that vanishes on the caps, Cauchy–Schwarz along these paths gives $\|v\|^2\le 5101\cdot17\sum_{\rm edges}(v_i-v_j)^2$. This deliberately loose bound suffices to enclose the solve correction once the residual is evaluated with interval arithmetic.

The verifier uses the exact binary64 mesh coordinates and trial coefficients, encloses each Gaussian and Lobatto root by sign checks on rational Legendre polynomials, and accumulates all energies and free-node residuals with Arb. No eigenvalue estimate from a floating-point solver is needed. [Assembled certificate](pipe_certificate.py)
