# Eight-spin entanglement from the energy of a pyrochlore magnet

For the spin-½ Heisenberg antiferromagnet on the infinite pyrochlore lattice, **every state with energy below −0.470 J per spin has entanglement depth at least eight**. An explicit trial state has energy below −0.47121610 J per spin, so the ground state crosses this threshold. Here J is the uniform, positive nearest-neighbor exchange. The energy includes each nearest-neighbor bond once.

There is also a higher-energy threshold. An energy below −0.425 J per spin certifies depth at least six. These are energy witnesses for the ideal model. They can be applied to mixed states. Depth eight means the state cannot be written as a mixture of states that each factor into groups of at most seven spins; the grouping can change from one component to the next. The witness does not identify the individual groups or determine the magnetic phase.

| Largest allowed group | Certified floor for e/J |
| --- | ---: |
| Five spins | −17/40 = −0.425 |
| Seven spins | −47/100 = −0.470 |

Gühne and Tóth derived energy witnesses for multipartite entanglement in spin lattices, including frustrated geometries. Schäfer and colleagues constructed hard-hexagon states for the quantum pyrochlore. We use the energy-witness principle with finite certificates for the possible group shapes, and use pairs of hard hexagons to construct a comparison state. [Energy witnesses in spin lattices](https://doi.org/10.1103/PhysRevA.73.052319) · [Hard hexagons on the pyrochlore lattice](https://doi.org/10.1103/PhysRevLett.131.096702)

## From groups to a finite list of operators

Set J = 1. In a product of cluster states, write **m**ᵢ = ⟨**S**ᵢ⟩. Interactions between distinct clusters factor into dot products of the mean spins. For one cluster C let H_C contain its internal nearest-neighbor bonds. Let $\mathbf T_{t,C}$ be the total spin in the intersection of C and tetrahedron t. Completing the square separately on each tetrahedron gives the exact identity

$$
\langle H\rangle =
\tfrac12\sum_t\left|\sum_{i\in t}\mathbf m_i\right|^2
+\sum_C\left(\langle H_C\rangle-\tfrac12\sum_t
|\langle \mathbf T_{t,C}\rangle|^2\right).
$$

Drop the first, nonnegative sum. An energy floor for the quantity in parentheses on each cluster now applies to every product state and, by linearity of total energy, to every mixture of products. Disconnected components of a cluster can be considered separately because no tetrahedron contains sites in two components, and only their reduced density matrices enter. The cluster functional is concave in its density matrix, so its minimum over mixed states is attained on pure states.

Pyrochlore sites are edges of the diamond lattice. Two sites interact exactly when their diamond edges share an endpoint. Diamond is bipartite, has degree four, and its shortest cycles have six edges. Thus through seven edges a connected diamond subgraph is a tree of maximum degree four, a six-cycle, or a six-cycle with one extra leaf. Two distinct six-cycles in a seven-edge graph would have a nonempty symmetric difference containing a cycle of length at most two. A chord in a six-cycle would also violate the girth. We generate the tree list by attaching a leaf and identifying duplicates by their rooted tree encodings. This covers every allowed shape whether or not all the trees embed. There are 1, 1, 2, 3, 5, 10 and 19 cases at sizes one through seven.

## Certifying the cluster energy

For a pure cluster state ψ, place m identical copies in the tensor product. Write A for the cluster’s adjacency matrix. On the copies use the operator

$$
K_m=\frac{1}{m(m-1)}\left((m-1)\sum_a H_C^{(a)}
-\sum_{a<b}\sum_{i,j}(2\delta_{ij}+A_{ij})\,
\mathbf S_i^{(a)}\cdot\mathbf S_j^{(b)}\right).
$$

Its expectation on ψ⊗⋯⊗ψ equals the cluster functional above. Each site belongs to two tetrahedra, which gives the 2 on the diagonal. Two neighboring sites share one tetrahedron, giving A. A lower eigenvalue bound on the copy-symmetric subspace therefore also bounds the original nonlinear minimization. K_m commutes with total spin. Every spin multiplet has a vector in the sector with the smallest possible absolute magnetization, so checking this one sector suffices. This argument allows polarized cluster states.

The verifier uses four copies for four-site clusters, three for five-site clusters and two elsewhere. The six-site ring needs one more condition. If P is the ring’s total-spin-zero projector and p = ⟨P⟩, split [0,1] into 32 closed intervals. For an interval [a,b] add to K₂ a nonnegative multiple of

$$
P\otimes P-\tfrac{a+b}{2}(P\otimes I+I\otimes P)+ab I .
$$

On identical products the added expectation is proportional to (p−a)(p−b), which is nonpositive on that interval. A lower bound on the corrected operator is therefore a lower bound on the original functional for every state in the interval. This avoids treating correlations between the two copies as physically free. The total-spin projector is an exact rational polynomial in total spin squared. All 32 multiplier values are rational. [Interval multipliers](ring-coefficients.json)

We represent each exchange by the spin swap and each copy orbit by an unnormalized sum of basis vectors. The orbit sizes supply the diagonal Gram matrix. The program proves positive definiteness of the energy form minus the proposed threshold times that Gram matrix. It uses an integer matrix and a dyadic Cholesky proposal whose error is checked with integer-exact dot products and an explicit row-sum bound. The argument covers all 41 shapes in 72 matrix checks, with 32 checks in place of one for the ring. [Cluster generator](clusters.py) · [Verifier](verify.py) · [Recorded margins](verified-matrices.json)

## Why the ground state crosses the witness

A periodic 48-site cell admits a partition into pairs of six-spin rings. On each pair an integer filter applied to six singlets gives an explicit twelve-spin trial vector with zero mean spin at every site. Bonds between different blocks then have zero expectation; every bond inside a block is included in an exact rational Rayleigh quotient. The resulting energy is below −0.47121610 J per spin. The same construction tiles the infinite lattice. [Trial state, geometry and integer replay](upper/)

There is a conservative finite-temperature consequence. In units where θ = k_B T/J, the Gibbs free energy per spin is at most the trial energy in units of J, and the entropy per spin is at most k_B log 2. Thus e(T)/J ≤ −0.47121610 + θ log 2. This certifies depth at least eight through θ = 1/600, and depth at least six through θ = 1/15. A measured energy below the appropriate threshold is enough on its own. The depth may persist to higher temperatures.

## Replay

Run these commands in this folder.

```sh
python -m pip install numpy scipy
python verify.py
python upper/verify.py
python upper/geometry.py
```

The upper bound uses Python’s standard library. Each run of the lower-bound check constructs its own Cholesky factors. Different numerical libraries can give slightly different integer residuals. The acceptance test is a strictly positive verified margin for every matrix. The bounds apply in the thermodynamic limit or on sufficiently large compatible periodic cells, with boundary-to-volume effects vanishing for open samples.

A second implementation reconstructed the replicated Hamiltonians from physical spin bits, obtained the singlet projector from valence-bond states and certified the same 72 inequalities. Its own integer trial gives an energy below −0.47121613 J per spin. [Independent derivation, controls and replay](independent/)

Rahil Banthia
