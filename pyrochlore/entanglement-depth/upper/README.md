# A twelve-spin product trial for the pyrochlore magnet

The spin-½ nearest-neighbor Heisenberg antiferromagnet admits a periodic product of twelve-spin singlets with energy **−0.471216112252 J per spin** (rounded). The exact rational Rayleigh quotient is below −0.47121610 J. This provides an upper bound on the infinite-lattice ground-state energy using only integer arithmetic.

The idea of starting from hard hexagons and dressing them was developed by Robin Schäfer, Benedikt Placke, Owen Benton and Roderich Moessner. Their much more accurate variational estimate, −0.489472(8) J per spin, uses a numerical linked-cluster expansion. Our purpose here is an exact comparator for an entanglement-depth witness. We give an explicit small-period covering, pair its rings and replace each pair with a concrete trial vector. [Schäfer et al.](https://doi.org/10.1103/PhysRevLett.131.096702) · [Their supplementary methods](https://arxiv.org/abs/2210.07235)

## Covering and internal bonds

The pyrochlore spins occupy the edges of the diamond lattice. Two spins are exchange-coupled exactly when the two diamond edges share an endpoint. Write each edge as an A-sublattice primitive cell p ∈ ℤ³ and a color c. It joins A(p) to B(p+δc), where δ₀=0 and δ₁, δ₂, δ₃ are the three coordinate unit vectors.

Use the quotient of primitive cells q(x,y,z)=((y+z) mod 3, z mod 2, x mod 2). It has twelve representatives and therefore 48 spin sites. A color triple (a,b,c) describes a closed elementary hexagon by traversing the six colors a,b,c,a,b,c in alternating A-to-B and B-to-A directions. The verifier lists eight triples and their initial cell representatives. Their 48 covered edges yield every pair (q(p),c) once. Translating those eight rings by ker(q) therefore tiles the entire infinite lattice. The specified four pairings include one offset of (−2,0,0), which lies in ker(q). Translating the pairs by the same kernel partitions the tiling into twelve-spin clusters.

The checker enumerates all 66 possible spin pairs in each twelve-spin cluster using their unwrapped A and B endpoints. Exactly 16 interact: twelve edges of the two hexagonal rings and four intervening exchanges. The explicit 864-site periodic realization in geometry.py independently counts these bonds and the bonds crossing between clusters.

## Exact variational state

Begin each cluster with six disjoint two-spin singlets on alternating bonds of the two rings. This initial product has energy −3/8 J per spin, which is reproduced exactly as a control. Let H be the 16-bond cluster Hamiltonian in units of J. Act on this state with (16I−4H)⁶⁴. Any finite power defines an admissible trial state and commutes with total spin. Each resulting cluster is still a singlet, so all single-site spin means vanish. In a product over clusters every intercluster two-spin energy is the dot product of two such means and is exactly zero.

In the computational basis, 4H adds +1 on parallel bits and −1 on opposite bits for each bond, plus an exchange with coefficient 2 for opposite spins. All 924 zero-magnetization basis amplitudes in the state above are integers. The verifier computes their Rayleigh quotient by integer multiplication and rational division and averages the four cluster energies over 48 sites. The power iteration is only a recipe for this finite trial vector; no convergence assumption is used.

From this folder run:

```sh
python verify.py
python geometry.py
```

Both programs use the Python standard library. No downloaded inputs are required.
