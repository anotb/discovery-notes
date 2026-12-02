# Independent check of the entanglement-depth witness

A state made from groups of at most seven spins has nearest-neighbor Heisenberg energy per spin above −0.4700 J. With at most five spins per group, the lower threshold is −0.4250 J. A tiled trial state for the same infinite pyrochlore lattice has energy below −0.47121 J per spin, so its ground-state energy requires entanglement depth of at least eight.

## From independent groups to a local matrix

For a product of groups C, write μ(C,t) for the expected total spin of group C inside tetrahedron t. The links between different groups contribute exactly one-half of the sum over t of the squared total moment minus the squared individual moments. Dropping the nonnegative squared total moment leaves a sum of single-group functionals, each equal to its internal bond energy minus half the sum of |μ(C,t)|².

A disconnected group splits into components for this calculation because each tetrahedron touches at most one component. A component's reduced state can be mixed. Its functional is concave in the density operator, so its minimum is attained on a pure state. The energy of a mixture of product-group states is the average of their energies.

Each connected block of sites is a set of edges on the diamond lattice. Its nearest-neighbor graph is the line graph of those edges. We generate trees up to seven edges by attaching one leaf at every allowable vertex and identifying isomorphic rooted encodings. Diamond has degree four, is bipartite and has girth six. Up to seven edges, the only cyclic alternatives are a six-cycle and a six-cycle with one leaf. A chord would force a shorter cycle. Two distinct six-cycles in seven edges would have a nonempty even-degree symmetric difference containing at most two edges, impossible in a simple graph.

The checker constructs the spin operators directly on the bit strings of two, three or four copies and then groups configurations into permutation orbits. Between copies the coupling matrix is minus the tetrahedron incidence matrix's Gram matrix. On identical pure copies the result reproduces the squared moments exactly. For the hexagon, it builds the spin-zero projector from five noncrossing products of singlets. For p equal to the probability of spin zero in the single block, the 32 intervals exhaust [0,1]. On an interval [a,b], the multiplier term has expectation λ(p−a)(p−b) ≤ 0. Each corrected operator is invariant under simultaneous spin rotations and copy permutations. Its smallest eigenvalue in the symmetric-copy space is represented at minimal |Sz|.

## Numerical certification and trial state

Across the 72 positivity tests, each target is certified by a Cholesky residual. Matrix entries are first rounded downward to a 2⁻³⁶ grid. We allow n+1 units in maximum absolute row sum for both matrix and diagonal rounding in dimension n. We subtract 2⁻¹⁷ times the identity and round an approximate Cholesky factor to the same grid. Under classical round-to-nearest binary64 dot products we charge the product error against 4n·2⁻⁵³ times the product of the exact maximum absolute row and column sums of that factor. The sum of all error allowances is smaller than the subtracted shift in every case. The reported approximate eigenvalues are diagnostics.

The variational check builds the hexagons from three diamond-edge colors, expands the paired tiles over periods 6 and 12, counts every spin once, and recovers 16 internal bonds per twelve-spin tile. Translations by the period-6 conventional cell generate the infinite covering. Rounding a trial vector to integers and symmetrizing its amplitudes under spin reversal gives zero expected spin at each site: total Sz is zero and reversed configurations have equal probabilities. External bonds then contribute zero. Exact integer Rayleigh quotients give an energy below −0.47121 J per spin.

## Reproduce

Run from this directory with Python, NumPy and SciPy:

```sh
python controls.py
python prove.py
python tiling_check.py
```

The witness concerns the isotropic spin-½ nearest-neighbor model. Gühne and Tóth developed energy-based multipartite criteria on other lattices. Recent work on anisotropic pyrochlore spin ice quantifies depth using quantum Fisher information. Hard-hexagon crystals and their variational energies were investigated by Schäfer and colleagues. [Gühne–Tóth](https://doi.org/10.1103/PhysRevA.73.052319) · [Pyrochlore spin-ice QFI](https://doi.org/10.1038/s41467-026-74589-6) · [Hard-hexagon states](https://doi.org/10.1103/PhysRevLett.131.096702)
