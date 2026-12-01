# Six points are enough for the five-node pyramid element

Pyramids let a finite-element mesh pass from bricks to tetrahedra. The usual five-node pyramid has a rational shape function, which changes the integration problem. On an affine pyramid with constant material coefficients, **six points give the exact consistent mass and anisotropic diffusion matrices. Five cannot.** The six points lie strictly inside the element and all weights are positive. The same rule integrates the small-strain elasticity matrix for any constant elastic tensor. [Coordinates and volume weights](nodes.csv) · [Standard-library implementation](rule.py) · [Bergot, Cohen and Duruflé’s pyramid elements](https://www.math.u-bordeaux.fr/~durufle/article/BergotCohenDurufle.pdf)

The familiar eight-point Gauss–Jacobi product rule preserves every symmetry of the square base. Our six-point rule keeps quarter turns and gives up the mirrors. Requiring all eight square symmetries changes the minimum. So does letting the conductivity vary through the height.

| One common quadrature rule for both matrices | Minimum points | Attained by |
| --- | ---: | --- |
| Constant coefficients, positive weights | **6** | Four points on a tilted square and two on the vertical axis |
| Constant coefficients, all square symmetries, signed weights allowed | **7** | Four diagonal points and three axial points |
| Constant coefficients, all square symmetries, positive weights | **8** | Two-by-two-by-two product rule |
| Constant density, conductivity tensor affine in height | **8** | The same product rule |

These counts concern rules that sample the integrand at the same points for every matrix entry and every allowed material tensor. Implementations can also precompute reference integrals for constant material. The point counts alone do not measure solver runtime. Curved elements and nonaffine maps have different integrands.

## The six points

![Top and side views of the six integration points. Four form a tilted square and two lie on the axis at different heights.](six-points.png)

Use the pyramid with base $[-1,1]^2$ at $z=0$ and apex $(0,0,1)$. Write $t=1-z$, $u=x/t$ and $v=y/t$. For the volume-normalized integral, $u,v$ are independent uniform variables on $[-1,1]$ and $t$ has density $3t^2$ on $[0,1]$. Thus $E[t]=3/4$ and $E[t^2]=3/5$.

Let $\tau=\sqrt{3/5}$, $a=\sqrt{2/3}$ and $b=\sqrt{2/9}$. Put four nodes at height coordinate $t=\tau$ with horizontal pairs $(a,b),(-b,a),(-a,-b),(b,-a)$. Each carries normalized weight $3/16$. The remaining mass $1/4$ goes on the axis. Its conditional mean must be $m=3(1-\tau)$ and its conditional second moment $3/5$. Take $l=1/10$ and $h=(3/5-lm)/(m-l)$. Place the fraction $(m-l)/(h-l)$ of the axial mass at $t=h$, the rest at $t=l$. Convert to physical coordinates with $(x,y,z)=(tu,tv,1-t)$ and multiply normalized weights by $4/3$.

## What has to integrate exactly

The five shape functions span $1,t,tu,tv,tuv$. Put $H=\operatorname{span}(1,u,v,uv)$ and let $Q_2$ contain monomials of degree at most two in each horizontal coordinate. Mass products span $1,tH,t^2Q_2$. In Cartesian coordinates, the gradient of $tuv=xy/(1-z)$ is $(v,u,uv)$. The remaining basis functions have constant gradients. Allowing all constant symmetric diffusion tensors gives the full horizontal space $Q_2$ through the stiffness entries. Positive-definite tensors suffice because they span the symmetric matrices.

The combined requirements are exactly $Q_2$, $tH$, and $t^2Q_2$, a total of 22 independent moments. For the four tilted points, the normalized sums of $u^2$ and $u^2v^2$ are $1/3$ and $1/9$. The quarter turns cancel the required odd moments. The same horizontal moments weighted by $t^2$ pick up the factor $3/5$. The axial weights supply the prescribed first and second height moments. [Exact symbolic verification](exact.py)

## Why five fails

1. The mass Gram matrix has rank five. A scheme using five point evaluations must therefore have an invertible five-by-five evaluation matrix. Its five weights must all be positive by congruence with the positive-definite mass matrix. Fewer points already fail on mass alone.
2. Write $V$ for the five-by-four evaluation matrix of $(1,u,v,uv)$. It has rank four because the horizontal Gram matrix is integrated exactly. Set $D=\operatorname{diag}(w_i(t_i^2-3/5))$. Exactness for $Q_2$ and $t^2Q_2$ gives $V^TDV=0$. Hence $D$ maps a four-dimensional subspace into the one-dimensional kernel of $V^T$ and has rank at most two.
3. If all five nodes had $t=\tau$, they would miss $E[t]=3/4$. Exactly two nodes must therefore differ from $\tau$, one above and one below. Their two rank-one contributions to $V^TDV$ cancel. Their horizontal evaluation vectors are proportional, and their first coordinate is one, so the vectors are identical. Exactness for $tH$ gives $\sum_i w_i(t_i-\tau)V_i=(3/4-\tau)(1,0,0,0)$. The common vector is consequently $(1,0,0,0)$, the center of the square.
4. Merging the repeated center leaves at most four horizontal sites. Exactness of their rank-four Gram matrix requires exactly four. In the orthonormal basis $(1,\sqrt3u,\sqrt3v,3uv)$ the four weighted evaluation rows form a square orthogonal matrix. The center row has nonzero inner product with every other row because their first coordinates are positive. This contradiction excludes five.

## When seven or eight is necessary

With full square symmetry and at most seven nodes, the only possible off-axis configuration that integrates $u^2v^2$ is one four-point diagonal orbit. If its total normalized weight is $k$ and $|u|=|v|=s$, the two moment equations are $ks^2=1/3$ and $ks^4=1/9$. They force $s^2=1/3$, $k=1$. The $t^2u^2$ moment forces the orbit to lie at $t=\tau$. The axial weights must sum to zero and have zero second height moment. Positive axial weights are therefore impossible. Even signed weights at only two axial heights cannot change the first height moment under those two constraints.

Three signed axial weights do work. With $d=\tau-3/4$, put normalized weights $10d,-16d,6d$ at $t=1/4,1/2,3/4$, respectively. Add the four-point diagonal orbit with weights $1/4$. This gives the seven-point rule. Eight positive symmetric points are obtained by taking two Gaussian points on each horizontal axis and two Gauss–Jacobi points in height.

If conductivity can have the form $A+tB$ with constant symmetric tensors, stiffness additionally requires $tQ_2$. The quadrature must now integrate the Gram matrix of the eight independent functions $(1,t)\otimes(1,u,v,uv)$. It has rank eight. The positive eight-point product rule attains the bound and also handles density affine in height.

## Independent assembly

FEniCS Basix 0.11 tabulated the five nodal basis functions and their gradients on 32 affine cells. Compared with a 216-point reference, the six-point mass, diffusion and 15-by-15 elasticity matrices agreed within $1.8\times10^{-15}$ in relative Frobenius norm. With linearly varying conductivity, the six-point diffusion error reached 0.40% on these tests, while the eight-point product rule still agreed to rounding error. [Basix assembly and negative control](basix_check.py) · [FEniCS quadrature implementation](https://github.com/FEniCS/basix/blob/main/cpp/basix/quadrature.cpp)

We also sent the same mass-plus-anisotropic-diffusion UFL form through FFCx 0.11 with each custom quadrature. The generated C kernels agreed to within $1.2\times10^{-15}$ in every matrix entry across 32 skewed affine cells. On one Ryzen 9 9950X3D using Zig 0.17.1’s C compiler at `-O3`, median times for 131,072 local matrices were 48 ms and 65 ms. The six-point kernel used 25.8% less time by the median of 21 paired blocks with alternating order. This timing covers local element kernels only. [Form and C generation](compiled.py) · [Timing harness](kernel_check.c) · [All paired times](kernel-timings.csv)

Felippa also tabulated five- and six-point pyramid formulas. His published six-point formula gives 0.0987428571 for the normalized moment $E[u^2v^2]$, whose exact value is $1/9$. Chen, Křížek and Liu’s six-point cubic formula targets ordinary Cartesian polynomials. The optimality result above is for the rational finite-element matrix pair. We have not established historical priority for this rule. [Felippa’s paper](https://doi.org/10.1108/02644400410554362) · [Archived Felippa coordinates and weights](https://people.math.sc.edu/Burkardt/datasets/quadrature_rules_pyramid/quadrature_rules_pyramid.html) · [Chen, Křížek and Liu](https://doi.org/10.4208/aamm.12-m12110)

The public Linux run repeated the symbolic moments, all three Basix matrix comparisons and both compiled kernels. Its median paired kernel time fell by 24.3%. The proposed Basix demo includes the varying-conductivity example. [Linux run and timings](https://github.com/anotb/discovery-notes/actions/runs/46696646330) · [FEniCS Basix PR #1141](https://github.com/FEniCS/basix/pull/1141)

```sh
uv run --with sympy python exact.py
uv run --python 3.12 --with fenics-basix==0.11.0 python basix_check.py
uv run --python 3.12 --with fenics-ffcx==0.11.0 python compiled.py
```

The last command requires a C17 compiler named `cc`, configurable with `--cc`. To use a separate C toolchain, pass `--sources PATH` and compile the two generated kernels together with `kernel_check.c`.
