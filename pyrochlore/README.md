# A tighter ground-state energy bound for the pyrochlore quantum magnet

Put a spin ½ at each corner of a lattice of corner-sharing tetrahedra. Give neighboring spins an antiferromagnetic exchange of strength J. A single tetrahedron favors an arrangement that its neighbors cannot all share. Even the energy per spin of the lowest-energy state of the infinite three-dimensional magnet is unknown.

**Its ground-state energy per spin satisfies $e_0/J \geq -1144709/2097152 = -0.545839786529541015625$.** On November 28, 2026, Aditya Reddy Pullagurla posted an exact certificate at −0.545990 using two- and four-spin interactions on an 18-site cluster. Our bound raises that floor by 0.00015021347 J per spin. It uses the same 18 sites and a different set of interactions, including products involving more than four spins. Its coefficients were found independently of the deposited parameters. [Pullagurla’s preprint and exact certificates](https://doi.org/10.5281/zenodo.24618645)

Péter Kránitz and Karlo Penc introduced the 18-site crown and reported a floor of −0.549832(8) J. Relative to the published −0.489472 J variational energy of Schäfer and colleagues, the present improvement closes about 0.27% of the interval left by Pullagurla’s floor. For physicists comparing spin-liquid and valence-bond-crystal pictures of this magnet, the certificate gives a model-wide limit that is independent of either proposed wave function. The open interval is still too wide to distinguish those pictures. The ground-state energy, spin gap and phase remain open. [Kránitz and Penc, Table 1 and Sec. V](https://arxiv.org/html/2601.07800v1#S5) · [Schäfer and colleagues, Physical Review Letters](https://doi.org/10.1103/PhysRevLett.131.096702)

A separate result uses the energy to certify entanglement depth. Any state of this model below −0.470 J per spin requires groups of at least eight entangled spins. An explicit trial state crosses that threshold. [Eight-spin entanglement witness](entanglement-depth/)

The same trial state bounds what a local measurement can see. Measure the total spin of a tetrahedron chosen uniformly in the ground state. The probability of spin one is at least 27.06539%, and the probability of spin two is at most 9.57324%. The probability of spin two is strictly positive throughout the spectrum: greater than 1 in 200,000 in every ground state, and greater than 1 in 6 million in any stationary state. [Local spin probabilities](spin-populations/) · [Why the quintet is unavoidable](quintet-weight/)

## Replay the bound

Run the following in this folder with a 64-bit Python installation, NumPy and SciPy. The verifier reads a 28-number rational certificate and reconstructs every sector of the cluster Hamiltonian. A standard CPU is sufficient. Allow about 4 GiB of available memory for the largest block. The fast path uses conventional IEEE binary64 matrix multiplication. All dot products used to accept the result have integer operands and an explicit bound below 2⁵³ on the sum of absolute products.

```sh
python -m pip install numpy scipy
python controls.py
python verify.py
```

The replay used Python 3.13, NumPy 2.5.2 and SciPy 1.18.1. Use `python verify.py --output my-replay.json` for a machine-readable receipt. Different Cholesky implementations can produce slightly different residuals. Each run checks its own error bound. For a short arithmetic cross-check, `python verify.py --mask 010101 --integer-gram` uses signed integer matrix multiplication for the two-limb products in the 358-dimensional block. The fully integer dot products can also be selected for all sectors, at a higher runtime. [Rational coefficients](candidate.json) · [Verifier](verify.py) · [Recorded sector margins](certificate.json) · [Analytic controls](controls.py)

## From one cluster to the infinite magnet

Set J = 1 and write $h_{ij}=\mathbf S_i\cdot\mathbf S_j$. Label the six spins on a hexagonal loop by $r_0,\ldots,r_5$. Tetrahedron $i$ contains $r_i,r_{i+1}$ and two outer spins $x_i,y_i$, with indices modulo six. These six tetrahedra form the 18-site *crown* of Kránitz and Penc.

In a large periodic pyrochlore lattice with $N$ sites there are $N$ elementary hexagons. Each nearest-neighbor bond is on two hexagons. Thus giving each ring bond weight ½ reproduces the original Hamiltonian when summed over crowns. We add operators whose sum over all crowns vanishes, then bound each crown from below by the same scalar. The sum gives a bound per spin for every sufficiently large periodic lattice and hence in the thermodynamic limit. Open volumes of increasing linear size have the same limiting energy density since the omitted bounded interactions contribute only at their boundaries.

### Terms inside one tetrahedron

Label its sites $0,1,2,3$, with 0 and 1 on the ring. Write $P_{ij}=2h_{ij}+I/2$ for the spin swap. Alongside its half-strength ring bond, include three terms with coefficients $a,b,c$ in the order below.

| Coefficient | Operator |
| --- | --- |
| $a$ | $h_{23}-h_{01}$ |
| $b$ | $h_{02}+h_{03}+h_{12}+h_{13}-4h_{01}$ |
| $c$ | $P_{01}P_{23}-(P_{02}P_{13}+P_{03}P_{12})/2$ |

Every one of the six edges of a tetrahedron occurs equally often as the ring edge. An edge appears equally often as the opposite outer edge, and four times as often as a cross edge. The three disjoint pairings of the tetrahedron also occur equally often. These counts give zero for each added term when summed over the lattice.

### Terms across adjoining tetrahedra

Fix a ring site shared by two crown tetrahedra $L,R$. On either side label the shared site 0, the other ring site 1, and the two outer sites 2 and 3. Define $m_1=h_{01}h_{23}$, $m_2=h_{02}h_{13}$, $m_3=h_{03}h_{12}$. Each product uses disjoint bonds. The three operators in the middle column are invariant under permutations of 1, 2 and 3. The last column singles out site 1.

| Index | Invariant $A_i$ | Contrast $B_i$ |
| --- | --- | --- |
| 0 | $h_{01}+h_{02}+h_{03}$ | $h_{01}-(h_{02}+h_{03})/2$ |
| 1 | $h_{12}+h_{13}+h_{23}$ | $h_{23}-(h_{12}+h_{13})/2$ |
| 2 | $m_1+m_2+m_3$ | $m_1-(m_2+m_3)/2$ |

Write $D(X,Y)=(XY+YX)/2$. For each $i,j\in\{0,1,2\}$, add the following operator at every ring site of the crown, with coefficient $w_{ij}$.

$$
D(A_i^L,B_j^R)+D(A_i^R,B_j^L).
$$

Here is the cancellation that lets a local change improve a bound on an infinite lattice. Fix **one actual lattice site** and its two tetrahedra. Exactly six elementary hexagons pass through that site. On the right, each of the three other corners is chosen as the next ring site twice. Rotation by 120° about the shared site's threefold axis cycles these three choices. The left factor $A_i^L$ is the same for all six crowns. The three choices of distinguished corner make $B_j^R$ sum to zero, as one can read directly from the last column. Linearity gives zero even when the factors overlap at the shared spin. Interchanging left and right gives the same result. The nine coefficients are independent of this cancellation. [Original crown embedding](https://arxiv.org/html/2601.07800v1#S5.SS1)

### Sixteen vector contrasts

Retain the same central site and tetrahedral labels. For each tetrahedron let $T=\mathbf S_1+\mathbf S_2+\mathbf S_3$ and $W=\mathbf S_1-(\mathbf S_2+\mathbf S_3)/2$. The vector $T$ is independent of the choice of distinguished neighbor, while summing $W$ over the three choices gives zero. Start with $K_{LR}=T_L\cdot W_R$. Let $C_0=I,C_1=A_0,C_2=A_1,C_3=A_2$. For each $p,q=0,1,2,3$ add

$$
D(C_p^L,D(C_q^R,K_{LR}))+D(C_p^R,D(C_q^L,K_{RL})).
$$

The same six-hexagon count proves cancellation. Both dressing operators $C$ and $T_L$ are independent of the neighbor choice. The right-hand $W_R$ has zero sum across the three choices. Nested anticommutators are linear in $K_{LR}$, so overlap at the central spin does not affect the identity.

The coefficient list contains the three single-tetrahedron weights, then nine scalar contrasts and sixteen vector contrasts, both in row-major order. The denominator is $2^{22}$. A cutting-plane search proposed weights using trial ground states. The certificate uses their rounded rational values. [Coefficients](candidate.json) · [Exact vector operators](vector_terms.py) · [Numerical search](search/vector.py)

## Certifying the spectrum

All terms are invariant under global spin rotations. Eighteen spin halves carry only integer total-spin representations, so every eigenvalue occurs at total magnetization zero. In addition, each term is symmetric under exchange of the two outer spins of any tetrahedron. Its outer pair can therefore be treated as a singlet or triplet. Dihedral symmetries of the ring reduce the 64 binary strings to 13 representatives. Counting their multiplicities recovers all 48,620 configurations of 18 spin halves at magnetization zero. The largest block has dimension 7,780.

For exact assembly, the triplet basis is the unnormalized basis $|↑↑\rangle, |↑↓\rangle+|↓↑\rangle, |↓↓\rangle$. The singlet is $|↑↓\rangle-|↓↑\rangle$. Let $D$ be the diagonal matrix of basis norms squared, dropping a common positive factor from the singlets. The code constructs the symmetric matrix $M=D(H_{\mathrm{crown}}-eI)$ at the proposed $e$. Every entry is dyadic. Basis projection, local products, symmetrization, assembly, and checks of the integer ranges use integer arithmetic. Positive semidefiniteness of $M$ is equivalent to the crown bound in the original inner product.

A numerical Cholesky decomposition of $M-2^{-18}I$ supplies a candidate factor. The proof quantizes it to $L=2^{-20}U+2^{-40}V$ with integer $U,V$ and checks the residual. It needs neither an eigenvalue estimate nor a lower bound on a singular value of $L$.

1. The four limb products $UU^T,UV^T,VU^T,VV^T$ have exact integer entries. The verifier bounds each row's squared norm in signed integer arithmetic. By Cauchy–Schwarz the sum of absolute products in every dot product is below $2^{53}$, which makes multiplication and accumulation exact on the binary64 path.
2. The target $M-2^{-18}I$ and the $UU^T$ term are exact on a grid of spacing $2^{-40}$. For the other three terms the verifier applies power-of-two scaling and rounds to this grid, allowing a full grid unit per term per entry. The matrix residual and its absolute row sums are accumulated as signed integers with explicit magnitude checks.
3. The largest certified absolute row sum of $M-2^{-18}I-LL^T$ was $33516/2^{40}$ in the recorded run. It is less than $2^{-18}=4194304/2^{40}$. The symmetric error has spectral norm bounded by its largest absolute row sum, so $M$ is positive definite. This test passed in all 13 sectors.

For an exact solvable control, set $a=1/2$ and every other coefficient to zero. Only six disjoint outer bonds survive. Each singlet contributes −3/8 and each triplet +1/8. The integer verifier recovered a scalar multiple of the identity with the correct value in every sector. At all-zero coefficients it recovered the six-spin ring ground energy $-1/2-\sqrt{13}/4$. Independently, the search code reproduced Kránitz and Penc’s restricted two-parameter result as −0.55015830. [Control program](controls.py) · [Published reference, Eq. 67](https://arxiv.org/html/2601.07800v1#S5.SS4)

An independent implementation reconstructed the local seven-spin matrices directly, checked the global cancellation on periodic pyrochlore lattices with 256 and 500 sites and ran a second positivity test on all 13 blocks. The independent path used a smaller allowance of 2,097,152 grid units; its largest upper bound on the error row sum was 90,775. [Independent verification](independent/)

Rahil Banthia
