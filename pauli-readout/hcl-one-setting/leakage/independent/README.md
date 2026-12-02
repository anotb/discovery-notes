# Independent leakage check

The verifier starts from the original 4,427 decimal coefficients, constructs the neutral HCl energy matrix, and calculates its full-support Pauli coefficients by acting on the individual computational basis states. Run `python verify.py` here. Python’s standard library is sufficient. [Integer verifier](verify.py) · [Receipt](receipt.json)

## From conditional energy to an operator identity

Let $P$ project onto nine electrons per spin, $B=PHP$ and $p=\mathrm{Tr}(P\rho)$. The target is $\mathrm{Tr}(B\rho)/p$. Fix any $\epsilon>0$. The positive-definite states with $p>1-\epsilon$ contain an open set in the trace-one affine space. If a traceless Hermitian perturbation $K$ is invisible to all measured outcome probabilities, small displacements of either sign from a state in that set stay admissible. Differentiating the conditional target forces $\mathrm{Tr}(BK)=E(\rho)\mathrm{Tr}(PK)$ throughout the set. The conditional energy varies within the set, so both traces must vanish. Consequently $B$ and $P$ must both be in the real span of the measured effects. This also proves necessity for nonlinear estimators given exact probabilities. In the spin-dephased case the same argument applies in the direct sum of the two-spin-number blocks, using the projections of the effects into that algebra.

## Counting Pauli words

For a pair of hole configurations $S,T$, a weight-20 Pauli word can connect them only if it has an X or Y exactly where $S,T$ differ and a Z on every other site. The checker enumerates the X/Y choices, evaluates each phase and accumulates the coefficient over all matrix elements. It finds 2,441 nonzero full-support words. Any fixed product-Pauli setting supplies just one such word, its complete parity.

For the reverse direction, a single-hole population projector is diagonal in Z. The embedded real transition between holes $i,j$ is $(X_iX_j+Y_iY_j)/2$ times occupied-site projectors on every spectator. This operator vanishes on the rest of the Hilbert space. Expanding $B$ in products of populations and real transitions on the two spin blocks gives one Z/Z pattern, 17 distinct active pairs in each individual spin block and 593 combinations with both blocks active. Reading the two parities for each active pair therefore takes $1+2(17+17)+4(593)=2441$ settings. The all-Z setting also reads $P$.

If inputs commute with both electron numbers, averaging any measurement operator over independent spin-number rotations leaves all its expectations unchanged. Under this averaging $X_iX_j$ on the active pair becomes $(X_iX_j+Y_iY_j)/2$. Thus 628 settings suffice. Number rotations preserve both Pauli weight and the set of sites with transverse factors. A fixed Pauli basis can supply only one such mask at full support. The 628 distinct masks in $B$ give the matching lower bound.

## Arbitrary axes

With an arbitrary axis at each site, the full-support part of any score in one basis is proportional to the product of the twenty axis vectors. Flatten its ternary Pauli tensor across any division of the sites; it is a matrix of rank at most one. Across the recorded ten-versus-ten division, the energy matrix has rank at least 162 modulo the prime 1,000,003 and therefore over the reals. For spin-dephased inputs, divide the sites by spin. The two spin-number averages act separately on the two factors, so one basis still has rank at most one on that cut. The target has rank at least 46. These arbitrary-axis bounds alone do not give the minima.

There is also an obstruction for hardware that applies the same rotation to every site of a spin block. For each such setting its full-support tensor is invariant under permutations inside the block. This symmetry survives spin dephasing. The target has a nonzero full-support coefficient for XX on orbitals 0,1 in the first block and Z elsewhere, and zero for XX on orbitals 0,3. No number of block-uniform settings can recover this conditional energy for all admissible inputs.

## Finite leakage at one tilted setting

Let $u,v$ have hole positions (2,0) and (2,1), with indices starting at zero. Their Hamiltonian matrix element has magnitude 17.5127794044 hartree. Begin with $\psi_0=(u+\mathrm i v)/\sqrt2$. On the first differing physical site, apply $\exp(\pm \mathrm i t A)$, where $A=cZ+sX$ is the axis used in the readout. The two resulting pure states have exactly the same joint outcome law in this basis because these rotations only phase its basis vectors. They also give the same full computational-basis outcome law. On sector the rotation multiplies a basis amplitude by $\cos t\pm \mathrm i c z_i\sin t$. Off sector the only term is a single-site flip with amplitude $\pm\mathrm i s\sin t$.

Both states have leakage $\ell=s^2\sin^2t$. Their normalized sector components are $\exp(\pm\mathrm i\phi Z_i)\psi_0$, with $\sin\phi=(c/s)\sqrt{\ell/(1-\ell)}$. Half their conditional-energy separation is $|H_{uv}\sin(2\phi)|$. For $\ell=10^{-8}$, even an estimator given exact probabilities in the tilted and Z bases must err by more than **13.0717 millihartree** on one of the states at 15°. The corresponding bound for $(c,s)=(3/5,4/5)$ is **2.6269 millihartree**. The example uses two specified hole configurations. It measures worst-case ambiguity and makes no claim about leakage produced by a ground-state preparation.
