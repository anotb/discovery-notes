# How much stiffness can four integration points miss?

Four-point Gauss integration underestimates the diffusion energy of a five-node pyramid with a distorted base. The error has a specific form: **only one of the five nodal directions needs a correction**. For any constant positive-definite conductivity, we give upper and lower bounds for that correction using the vertex coordinates. They apply to planar trapezoidal bases and to nonplanar bilinear bases.

We tried it on two meshes generated from Gmsh CAD examples. In one tutorial cell the four-point rule misses **between 26.47761% and 26.47763%** of the energy in the most affected field. For an end-to-end heat-flow test on the entire swept pipe from that tutorial, the same rule misses only **0.08058 to 0.08059 parts per million** of its discrete conductance. Both statements have arithmetic certificates. They concern different questions: the largest possible loss on an individual element, and the loss in one specified boundary-value problem. [Worst cell](real_cell.py) · [Complete pipe](pipe_certificate.py) · [Gmsh tutorial 19](https://gmsh.info/doc/texinfo/gmsh.html#t19)

![Temperature on the pipe and the distribution of local worst-direction errors across the Gmsh meshes](mesh/pipe-and-census.png)

The mesh uses Gmsh 4.15.2 with the optional Mesh.RecombineAll setting enabled for the tutorial. Of its 8,017 pyramids, three have a Jacobian that changes sign. Gmsh's own quality checker identifies the same three. We excluded them from the energy calculation. All 2,532 pyramids in the separate pipe component pass the corner test. The other mesh comes from a coil–mold example. [Mesh inputs, all-cell comparisons, generation options and licenses](mesh/)

## What the certificate gives

For the five-node vertex-mapped element and constant material, tensor Gauss–Legendre rules of increasing order approach the stiffness matrix **from below**. Tensor Gauss–Lobatto rules approach it **from above**. The ordering holds for every vector of nodal values, including those on cells with a nonplanar base. We integrate the height analytically, so “four points” means a 2 × 2 rule in the two base coordinates. These are guarantees about numerical integration of the discretized element. Approximation of the physical geometry and the continuum solution is a separate source of error.

There is also a way to certify a computed Gauss rule directly. The program returns a constant-gradient matrix $K_0$, a five-entry vector $h$, and scalars $g,\ell,u$ with

$$
K_{\rm Gauss}=K_0+g\,hh^T,\qquad
K_{\rm exact}=K_0+\theta\,hh^T,\qquad g\le\ell\le\theta\le u.
$$

No analytic integral of the distorted stiffness entries is needed. The enclosure uses the squared residual of a polynomial approximation and the four corner Jacobians. It can be tightened by increasing the rule order or subdividing the base. The formula respects arbitrary constant anisotropy of the conductivity tensor. [Derivation and limitations](derivation.md) · [Exact-rational implementation](bracket.py) · [Independent quadrature construction](independent/)

## An example with a known answer

Take a pyramid whose base is a planar trapezoid. Parameterize it as $(x,y,z)=t\,(u(1-\gamma v),v,1)$, with $u,v\in[-1,1]$ and $t\in[0,1]$. For the nodal field $tuv$ with unit conductivity, the exact energy contains $\log((1+\gamma)/(1-\gamma))$. Four-point Gauss integration misses 4.89% at $\gamma=0.5$, 19.97% at $0.8$, and 63.53% at $0.99$. The last shapes approach a degenerate base. A fixed finite reference rule gives a rational function of $\gamma$, so no single such rule, even with signed weights, integrates every valid shape exactly. The earlier six-point result covers affine cells. [Exact family and controls](controls.py) · [Affine six-point rule](../rational-element/)

## What was checked on the pipe

We prescribed temperatures zero and one on the two end caps, insulated the walls, and used unit conductivity. The mesh has 5,101 nodes, 16,191 tetrahedra and 2,532 pyramids. The lower and upper matrix bounds survive assembly and minimization of the energy. The directed-arithmetic replay also bounds the residual of the approximate linear solve. At order six it puts the conductance of this fixed finite-element problem strictly between **0.02051574538556444 and 0.02051574538561328**, in the chosen units. We built this test on the public geometry; it is not a physical measurement of a pipe. [Numerical assembly and independent gradient controls](mesh/pipe.py) · [Interval replay using the stored trial fields](pipe_certificate.py)

Chan and Warburton derived the bilinear structure of the vertex-mapped pyramid Jacobian. Russo and Sukumar examined stabilization in terms of the energy of a quadrilateral's nonaffine mode. Here we use the structure of the five-node pyramid to bracket the entire matrix and the assembled output. [Chan and Warburton](https://doi.org/10.1137/15M1011408) · [Russo and Sukumar](https://arxiv.org/abs/2304.00063)

## Replay

From this folder:

```sh
python -m pip install python-flint numpy scipy
python bracket.py cell-16221.json 3
python controls.py
python independent/independent.py
python real_cell.py
python pipe_certificate.py
python mesh/census.py
python mesh/pipe.py
```

The mesh archive is frozen. Regeneration instructions and the upstream license accompany it in [the mesh folder](mesh/). The separate trial-field file contains the numerical vectors used for the interval replay.

Rahil Banthia
