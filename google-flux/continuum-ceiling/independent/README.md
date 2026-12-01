# Independent check of the vacuum flux probability

In the ideal 17-link model, **nine digital steps make connected flux 643.4233 times as likely as continuous Hamiltonian evolution can ever make it** from the same initial state. The calculation uses the exact variational minimum defined by the ReCirq notebook. The continuous-time probability has supremum between **0.000022352370406610835819** and **0.000022352370406610835820**. A direct state-vector calculation with the authors’ 19-qubit Cirq gates gives **0.01438203547** at step nine, with small optimizer-dependent rounding in the preparation angle. [Certified numerical results](results.json) · [Direct Cirq control](upstream-result.json)

The event is that an occupied-link component touches both sites where the string would be attached in the other preparation. Sites 2 and 32 in the data release are the middle vertices of the left and right boundaries. This run starts with the no-string WALA state. At matter coupling zero, ideal evolution preserves even occupied-link degree at every vertex. A connected component therefore has a closed trail, which can pass through a vertex more than once. Of the 64 possible vacuum-sector readouts, 27 contain a connecting component and only 17 contain a single simple cycle through both sites. [Published geometry and experiment](https://arxiv.org/pdf/2409.17142v2) · [Hardware archive](https://doi.org/10.5281/zenodo.15008487)

## Reproducing the result

From this directory, the following command generates `results.json` using FLINT integer arithmetic and 768-bit Arb intervals. Runtime is about two seconds on the verification host. Each record gives an integer decimal scale for its values. [Certificate](check.py)

```sh
uv run --python 3.12 check.py
```

For the separate floating-point control, give `upstream.py` a clean checkout of the ReCirq revision shown below. It executes the upstream state-preparation circuit and all nine steps on the 17 internal links and two fixed exterior links. It applies the graph test to the resulting electric-basis probabilities. [Cirq control](upstream.py) · [Pinned notebook](https://github.com/quantumlib/ReCirq/blob/e9f8b5aea594e4f32889696a7907bbde7bb6bf71/docs/lattice_gauge/lattice_gauge.ipynb)

```sh
git clone https://github.com/quantumlib/ReCirq.git
git -C ReCirq checkout e9f8b5aea594e4f32889696a7907bbde7bb6bf71
uv run --python 3.12 upstream.py ReCirq
```

## Why the bound holds at every time

1. Enumerate subsets of the six rectangular faces. An edge is occupied when it belongs to an odd number of chosen faces. These give 64 distinct even-degree edge sets. The connected rectangle has cycle-space dimension $17-12+1=6$, proving completeness. For a face subset $s$ with $w(s)$ occupied edges, removing the constant energy gives $H_{ss}=14w(s)/5$. Each face flip contributes a matrix element of $-1$. The WALA amplitude of a subset of $k$ faces is $\cos^{6-k}(\theta/2)\sin^k(\theta/2)$. This follows from six $R_y(\theta)$ rotations and the CNOT map from face bits to their boundaries. [ReCirq preparation and rotations](https://github.com/quantumlib/ReCirq/blob/e9f8b5aea594e4f32889696a7907bbde7bb6bf71/recirq/lattice_gauge/lattice_gauge_experiment.py#L27)
2. Reflections in the two axes leave the Hamiltonian, preparation and graph event invariant. Configurations form 24 orbits. The verifier builds the integer matrix of $5H$ on their common per-configuration amplitudes and verifies that it is self-adjoint for the inner product weighted by orbit sizes. Its polynomial has 24 distinct real roots. For every eigenvalue $e_i$, compute the starting-state component $v_i$ by applying the Lagrange polynomial $\prod_{j\ne i}(5H-e_j I)/(e_i-e_j)$, then restrict it to the accepting configurations. Let $G$ be the resulting real, orbit-weighted Gram matrix.
3. For any time, the probability is $z^*Gz$, with $z_i=\exp(-ite_i/5)$. The sum of the entry magnitudes of $G$ is an upper bound for every such probability. At the notebook parameter, a search also finds a sign vector $s$ for which $d_i=s_i(Gs)_i$ makes $L=\operatorname{diag}(d)-G$ positive semidefinite. The checker certifies all 23 leading principal determinants as strictly positive. The exact relation $Ls=0$ gives rank 23 and verifies the full matrix is positive semidefinite. Consequently $s^\mathsf{T}Gs=\sum_i d_i$ equals the largest probability among all unit-modulus phases.
4. The integer matrix's characteristic polynomial is irreducible modulo 53. Modulo 521 it splits into distinct irreducibles of degrees 1 and 23. The former gives a transitive Galois group over the rationals, and the latter gives an element cyclically permuting all but one root. By conjugation, every root stabilizer is transitive on the other roots. In any rational zero-sum coefficient relation among the roots, averaging over the stabilizer of one root with nonzero coefficient would make that root equal the common rational mean. This contradicts irreducibility. The 23 eigenvalue differences relative to one fixed root are therefore rationally independent. The continuous-time Kronecker theorem makes the physical relative phases dense in the 23-torus, so the computed maximum over phases is the time supremum. At nonzero finite time, attaining the maximizing signs would force rational ratios of distinct eigenvalue gaps. At time zero all phases are equal, while the maximizing signs are mixed. [Galois cycle types](https://kconrad.math.uconn.edu/blurbs/gradnumthy/galois-Q-factor-mod-p.pdf)

The sector's ground state is unique and reflection-invariant because the off-diagonal entries of $H$ are negative on a connected hypercube. At the notebook angle the squared ground-state overlap is approximately 0.99995217. The all-time calculation retains every spectral component populated by the initial state.

## Preparation angle and digital gate order

The notebook passes 5 × 4 to its mean-field energy function when the simulated lattice has 4 × 3 vertices. The respective minimizing angles are approximately 0.17868203 and 0.17832413 radians. The entire interval **[0.178310, 0.178710]** has certified bounds. Twenty contiguous cells cover it. In each cell the checker computes the spectral bound and digital probabilities at the center, then allows the exact state-norm variation $\sqrt{6}\,|\Delta\theta|/2$. Unitary evolution preserves this bound. [Mean-field energy](https://github.com/quantumlib/ReCirq/blob/e9f8b5aea594e4f32889696a7907bbde7bb6bf71/recirq/lattice_gauge/lattice_gauge_experiment.py#L850)

| Quantity across the entire angle interval | Bound on probability |
| --- | ---: |
| Continuous evolution, every time | ≤ 0.000022769920132 |
| Nine ReCirq steps, plaquette rotations followed by the electric field | ≥ 0.014372497965897 |
| Nine steps in the opposite order written in Supplement Eq. S8 | ≥ 0.010894381494848 |

Thus the implemented block order gives **more than 631 times** the continuous ceiling throughout this parameter interval. The other block order gives **more than 478 times** the ceiling. Both products converge to the same continuous Hamiltonian as the step size tends to zero at fixed total time. [Implemented step](https://github.com/quantumlib/ReCirq/blob/e9f8b5aea594e4f32889696a7907bbde7bb6bf71/recirq/lattice_gauge/lattice_gauge_experiment.py#L354) · [Supplement Eq. S8](https://arxiv.org/pdf/2409.17142v2#page=35)

## What the paper already established

- **Ground-state fidelity.** The authors already compared WALA with exact diagonalization at the same system size and across electric fields, including the matter-free line. Supplement Fig. S1 plots the infidelity. [Supplement §II and Fig. S1](https://arxiv.org/pdf/2409.17142v2#page=26)
- **Finite-step errors.** Supplement §IV.C derives hopping terms from the leading product-formula correction. Fig. S9 compares step sizes for charge separation and for the occupation of site A1. The latter used matter coupling 0.5 at time 1.8. Fig. S10 compares entanglement growth after initializing a string, with different preparations for its digital and continuous conditions. [Supplement Figs. S9 and S10](https://arxiv.org/pdf/2409.17142v2#page=36)
- **Measured electric charges.** At zero matter coupling, the authors report experimental vertex excitations even though ideal circuit evolution conserves vertex parity. They discuss device noise in interpreting those measurements. In the calculation here every ideal readout has even parity. The crossing compares two noiseless path probabilities and provides no decomposition of the measured hardware frequency. [Methods, temporal mapping of vacuum fluctuations](https://arxiv.org/pdf/2409.17142v2#page=11)

The observable-specific all-time comparison extends these checks. The original paper reports charge occupations, separations and entanglement for the cited comparisons. The effect certified here is the excess connected-flux probability generated by finite digital steps in this vacuum arm of the ideal finite lattice. Priority across all later work remains unverified.
