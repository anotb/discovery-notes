# How much of a pyrochlore tetrahedron is a triplet?

Measure the total spin of a uniformly chosen tetrahedron in the ground state of the three-dimensional spin-½ pyrochlore Heisenberg antiferromagnet. The probability of seeing **spin one is at least 27.06539%**. The probability of seeing **spin two is at most 9.57324%**. Both numbers are rounded outward. A description that keeps only the tetrahedron’s spin-zero states therefore discards at least a quarter of its measured spin weight, even in the infinite system.

Ravi Chandra and Jyotisman Sahoo found nearly equal singlet and triplet weights by exact diagonalization on a 36-site cluster near the uniform-coupling point. The inequalities here concern the spatial average in bulk ground states. They hold for mixtures of ground states and allow different tetrahedra to have different local populations. [Chandra and Sahoo, Fig. 4](https://arxiv.org/abs/1710.11316)

## Two inequalities for the ground state

Let $p_k$ denote the mean probability of total spin $k$ and let $e$ denote the ground energy per lattice spin in units of the nearest-neighbor antiferromagnetic exchange $J$. The contribution of the six bonds in one tetrahedron is $(S_{\mathrm{tet}}^2-3)/2$. The lattice has one tetrahedron for every two spins, hence $e=-3/4+(p_1+3p_2)/2$.

We certified two operator inequalities $s e+\sigma p_k/2\ge b$ by adding a spin-sector projector to an 18-site crown Hamiltonian. They constrain the populations individually. Both slopes $s$ are positive, so a variational energy upper bound $e\le U$ yields $p_1\ge 2(b-sU)$ or $p_2\le 2(sU-b)$.

| Observable | $\sigma$ | $s$ | $b$ |
| --- | ---: | ---: | ---: |
| Triplet probability $p_1$ | +1 | 320245/1048576 | −590085017/68719476736 |
| Quintet probability $p_2$ | −1 | 114037/262144 | −4343982105/17179869184 |

For the upper bound we use a periodic product of 12-spin singlets. A finite polynomial applied to six singlets on each pair of hexagons gives an explicit vector whose integer Rayleigh quotient puts the energy below $U=-0.47121610$. Inserting just this conservative rational value into the table gives

$$
p_1\ge\frac{145306231952543}{536870912000000},
\qquad
p_2\le\frac{64244921527141}{671088640000000}.
$$

For comparison, the local energy identity and $p_1\ge0$ alone give $p_2\le18.59\%$ with the same $U$. The published study of dressed hard hexagons reported a more negative variational estimate with numerical uncertainty. The two guarantees above use the integer trial. [12-spin construction and verifier](../entanglement-depth/upper/) · [Schäfer, Placke, Benton and Moessner](https://doi.org/10.1103/PhysRevLett.131.096702)

## The calculation

Kránitz and Penc cover the lattice with elementary hexagons surrounded by 18-spin crowns, one crown per lattice spin. Our two auxiliary Hamiltonians use the 28 terms from the energy calculation whose contributions cancel when crowns are added together. Exchange carries the coefficient $s$. Each physical tetrahedron occurs in 12 crowns, so the additional projector on each of the six tetrahedra in a crown has coefficient $\sigma/12$. A spectral lower bound $b$ on this finite cluster gives the two bulk inequalities, without any extrapolation of a finite cluster’s ground state. [Kránitz and Penc](https://doi.org/10.1515/zna-2026-0009) · [Crown and cancellation identities](../)

The spin-two projector on four spin halves is the projector onto completely symmetric states. In a sector with $w$ up spins, every entry equals $1/\binom{4}{w}$. The spin-one projector is $(S_{\mathrm{tet}}^2-6P_2)/2$. The code constructs these matrices as integers with a common scale, verifies their projector identities and traces, then covers all 48,620 zero-magnetization configurations of the crown in 13 symmetry sectors. Every total-spin multiplet of 18 spin halves contains a zero-magnetization member. The positive-matrix checks therefore cover the entire physical Hilbert space. [Triplet coefficients](triplet_lower.json) · [Quintet coefficients](quintet_upper.json) · [Independent reconstruction](independent/)

## Can the quintet probability vanish?

The two static population bounds in this calculation allow zero quintet probability. A subsequent calculation using stationarity excludes it and gives a ground-state probability greater than 1 in 200,000. [Positive quintet bound](../quintet-weight/) There is an exact obstruction to proving a *positive* quintet population with these 28 auxiliary operators and the energy upper bound. A mixture of ten local crown states has exactly zero quintet weight, zero expectation for every auxiliary operator, and energy −0.497324919647 J per spin. That is lower than both the 12-spin trial and the published −0.489472 variational estimate.

Such a mixture makes any inequality with a nonnegative energy multiplier and a strictly positive proposed lower bound on $p_2$ fail already on the crown. The construction establishes a limitation of this family of proofs. Whether these local states extend consistently to a ground state of the infinite lattice is a separate question. [Ten rational states and weights](zero_quintet_mixture.json) · [Exact obstruction check](verify_obstruction.py)

## Replay

Use a 64-bit Python installation with NumPy and SciPy. From this directory run

```sh
python verify_populations.py
python verify_obstruction.py
```

The first script recomputes the 12-spin trial, verifies both crown inequalities, and compares the resulting rational bounds to the values above. The second checks the ten-vector mixture by integer and rational arithmetic. Both read the crown implementation and variational trial from the parent directory in this repository. The JSON files preserve the original matrix-test offsets, which used a six-spin-ring energy. The verifier reconstructs the same $b$ from those offsets before substituting the sharper 12-spin value. No external datasets are required.

Rahil Banthia
