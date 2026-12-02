# An independent stiffness enclosure on a warped pyramid

For a five-node vertex-mapped pyramid with constant positive-definite diffusion, tensor Gauss–Legendre quadrature underestimates the stiffness in every nodal direction. Tensor Gauss–Lobatto quadrature overestimates it. Both sequences converge monotonically. Their difference is a positive matrix of rank at most one. This applies to a bilinear, nonplanar base as well as a planar quadrilateral.

## Why the numerator is bilinear

Take the apex as the origin. In collapsed coordinates write the physical point as $tB(u,v)$ and a finite-element field as $f_A+t g(u,v)$, where $u,v\in[-1,1]$, $0\le t\le1$ and $B,g$ are bilinear. Put $J=[B_u,B_v,B]$. The scaled Jacobian is $D=\det J$. Choose orientation so $D>0$. Solving $J^T\nabla f=(g_u,g_v,g)^T$ by Cramer's rule gives $N=D\nabla f$. The three components of $N$ are determinants of the same form as $D$, with one coordinate of $B$ replaced by $g$.

For fixed $v$, replace the third column in each determinant by $B-uB_u$. Both this column and $B_u$ are independent of $u$, while $B_v$ is affine. Exchanging $u,v$ proves each determinant is bilinear. The diffusion energy is therefore $\frac13\int N^TMN/D\,du\,dv$ for material matrix $M$. The factor $1/3$ integrates $t^2$ exactly.

For physical affine nodal data, the gradient is constant. Its energy pairing with any other finite-element field then has a bilinear integrand, which the two rules integrate exactly. The space of affine nodal vectors has dimension four. Hence every error matrix annihilates that space and has rank at most one. For constant small-strain elasticity the same componentwise argument gives the energy ordering, with error rank at most three for the fifteen displacement components.

## The two monotone bounds

Factor $M$ and treat a scalar component $p$ of its transformed numerator. At each fixed value of the other coordinate, $p$ and $d=D$ are affine. The integral of $p^2/d$ against a positive measure equals the supremum of the integrals of $2pw-dw^2$. Restrict $w$ to polynomials of degree at most $n-1$. Gauss quadrature is exact on the trial integrand of degree at most $2n-1$, and interpolation independently prescribes the value of $w$ at every Gauss node. The restricted supremum therefore equals the Gauss quadrature of $p^2/d$. Nested polynomial spaces give increasing lower bounds, including the one-point rule.

For the upper bound, let $p=a+bx$, $d=c+ex>0$ and let $L(x)$ be the straight chord interpolating $p^2/d$ at $x=\pm1$. Direct multiplication gives

$$L(x)-p(x)^2/d(x)=
\frac{(bc-ae)^2}{d(-1)d(1)}\frac{1-x^2}{d(x)}.$$

Applying the $n$-point Lobatto rule to the remainder is the $(n-2)$-point Gaussian rule for $1/d$ with positive measure $(1-x^2)dx$. The interior nodes are the zeros of $P_{n-1}'$. Their new weights are the Lobatto weights times $1-x^2$ by exactness through degree $2n-5$. With $n=2$ the remainder quadrature is zero. Its increasing lower bounds proved above give decreasing upper bounds on the original integral. Applying these pointwise comparisons successively in each coordinate is valid because the one-dimensional quadratures have positive weights. Continuity and polynomial density give convergence whenever $D$ is strictly positive on the compact square.

Chan and Warburton developed semi-nodal bases for vertex-mapped pyramids. Golub and Meurant established Gauss and Lobatto bounds for Stieltjes integrals. Russo and Sukumar identified a rank-one stabilization energy on four-node quadrilaterals. The calculations here apply the quadrature ordering and codimension-one affine space to the five-node pyramid. [Pyramid geometry and spectral elements](https://doi.org/10.1137/15M1011408) · [Gauss and Lobatto bounds](https://www.gerard-meurant.fr/cgestbit_1997.pdf) · [Hourglass energy on quadrilaterals](https://arxiv.org/abs/2304.00063)

## An exact arithmetic check

The verifier accepts rational vertices and material coefficients in its `stiffness` function. It constructs the finite algebra $\mathbb Q[u,v]/(g_n(u),g_n(v))$, using the Legendre node polynomial for Gauss and $(x^2-1)P_{n-1}'(x)$ for Lobatto. Multiplication by $D$ is invertible because $D$ is positive at all tensor nodes. Solving there gives the value of the rational integrand at every node. Its polynomial representative has degree below $n$ per coordinate, so integrating its rational monomial coefficients gives the quadrature sum exactly, including its generally irrational nodes and weights.

In the manufactured family $B=(u,v,1+\gamma uv)$, $g=uv$ and $M=I$, the denominator is $1-\gamma uv$ and $N=(v,u,-uv)$. The exact energy independently follows from

$$E(\gamma)=\frac43\sum_{j=0}^{\infty}\gamma^{2j}
\left[\frac2{(2j+1)(2j+3)}+\frac1{(2j+3)^2}\right].$$

At $\gamma=0.9$ this gives 1.36482349902. The two-by-two Gauss rule gives 1.13960113960. The six-by-six Gauss and Lobatto values are 1.36248694243 and 1.38000497326. The script bounds the series tail by a geometric sum, checks a second cell with anisotropic diffusion and verifies exact rank-one positive increments through order six.

## Why a single fixed rule cannot cover every shape

Set $B=(u(1+\gamma v),v,1)$, where $0<\gamma<1$. The planar trapezoidal base approaches a triangle with two vertices coalescing. For $g=uv$ we still have $N=(v,u,-uv)$ but $D=1+\gamma v$. Integrating the square gives

$$E(\gamma)=\frac29\left[\left(1+\frac4{\gamma^2}\right)
\frac1\gamma\log\frac{1+\gamma}{1-\gamma}-\frac8{\gamma^2}\right].$$

Every fixed finite reference rule gives a rational function of $\gamma$, even for arbitrary real nodes and signed weights. It cannot match this logarithmic divergence at $\gamma=1$. Every fixed interior rule stays bounded in this limit, so it can miss arbitrarily close to the entire energy along this nodal direction. This limiting statement concerns degenerating cells. At $\gamma=0.99$ the exact energy is 4.22348331290, and two-by-two Gauss underestimates it by 63.53%.

With 64-bit Python and python-flint installed, run `python independent.py`. All ordering and rank checks use exact rationals. The one logarithm used for the comparison uses outward-rounded Arb arithmetic.
