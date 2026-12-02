# A positive lower bound on quintet weight

In the ground state of the uniform spin-½ pyrochlore Heisenberg antiferromagnet, a uniformly sampled tetrahedron has probability **greater than 1 in 200,000** of having total spin two. The same lower bound holds for every stationary state whose energy per spin is at most −0.47121610 times the nearest-neighbor exchange. This is a lower limit on the probability, averaged over tetrahedra. The calculation does not predict the measured population to this precision.

The argument combines a 16-spin inequality with stationarity. The latter supplies information about local fluctuations that a static cluster energy calculation can miss. Chandra and Sahoo estimated the local spin-sector populations by diagonalization on a 36-site sample. The bound here applies in the bulk. [Chandra and Sahoo, Fig. 4](https://arxiv.org/abs/1710.11316)

## A finite star

Set the exchange to one. The four spins $s_i$ of a tetrahedron belong to four distinct outer tetrahedra. Write $T_i$ for the total spin of the three other sites on outer tetrahedron $i$. The twelve bonds joining the center to these outer triples form $V=\sum_i s_i\cdot T_i$. Let $P$ project the central tetrahedron onto spin two, and let $P_i$ be the corresponding outer projectors. The central internal Hamiltonian commutes with $P$, as do all bonds disjoint from the center. Hence $[H,P]=[V,P]$ has support on the star.

The checker proves the following positive operator inequality.

$$
V+\frac{97}{64}I+800\left(P+\sum_i P_i\right)
+18[V,P]^\dagger[V,P]\succeq0 .
$$

Each external triple carries spin one-half (twice) or three-halves (once). Every operator in the inequality acts on the triple through its total spin, so it acts as the identity on each multiplicity space. Permuting the four arms leaves five cases, classified by the number of spin-three-halves triples. All terms are rotationally invariant. Each total-spin multiplet has integer spin and contains a zero-magnetization component. The five matrices in that sector have dimensions 70, 112, 196, 352 and 646.

We realize each effective spin $n/2$ as a symmetric product of $n$ spin halves. The basis vector with $k$ up spins is the sum of those configurations and has squared norm $\binom{n}{k}$. In this basis the spin-ladder entries are integers. The Gram metric converts the operator into a symmetric integer matrix after clearing denominators. The central projector comes from $12P=Q(Q-4I)/8$, where $Q=2S_{\rm center}^2$ has eigenvalues 0, 4 and 12. On a spin-three-halves arm, $P_i=(4s_i\cdot T_i+5I)/8$; on a spin-half arm it is zero.

A floating-point Cholesky decomposition proposes a factor for each slightly shifted integer matrix. The checker rounds it to a dyadic grid and evaluates the Gram product, residual and row-sum error with integer arithmetic. An explicit bound on every absolute dot product rules out overflow. A strict positive shift remains after allowing for the entire residual. The numerical factor can differ between runs.

## What stationarity adds

Write $\delta A=[H,A]$. In a finite-volume energy eigenstate, let $L=H-E$ and let $\Omega$ be the eigenvector. Then $L^jP\Omega=(\delta^jP)\Omega$. The same identity holds for mixed stationary states using the generator of time evolution in the state's cyclic representation: $L\Omega=0$. Finite-range interactions define every fixed nested commutator of a local operator in the infinite system. One can equivalently use the local inequalities on growing periodic boxes and take stationary limits.

For a single tetrahedron put $q_t=\langle P\rangle$. Its spectral measure for $L$ on the vector $P\Omega$ has mass $q_t$. Hölder's inequality, applied to the second and eighteenth moments, gives

$$
\langle [H,P]^\dagger[H,P]\rangle
\le q_t^{8/9}\,\|\delta^9P\|^{2/9}.
$$

The norm on the right has a volume-independent bound. In $\delta P$, only twelve central-to-outer bonds contribute. Each Heisenberg bond is one-half times the swap plus a scalar. The commutator of a swap with a projector has norm at most one: in the range/kernel decomposition of the projector, it consists of the off-diagonal blocks of a unitary. Each initial bond therefore contributes norm at most one-half.

After $j$ bonds in a nested commutator, its support lies in a connected set of $s\le4+j$ sites containing the central tetrahedron. This set has at least $s+2$ internal edges: the six central edges plus at least one for each added site. The degree is six, giving at most $6s-(s+2)\le18+5j$ bonds meeting the set. Taking the commutator with another bond costs at most a factor of one, since the scalar-centered bond has norm one-half. Thus

$$
\|\delta^9 P\|\le C=6\prod_{j=1}^{8}(18+5j).
$$

Each physical bond occurs twice among the radial bonds when the star center runs over all tetrahedra. With one tetrahedron per two spins, the spatial average of $V$ is $4e$, where $e$ is the energy per spin. The five static projector expectations average to $5q$, where $q$ is the mean quintet probability. Concavity of $x^{8/9}$ gives

$$
4e+\frac{97}{64}+4000q+18 C^{2/9}q^{8/9}\ge0 .
$$

The right-hand terms increase with $q$. The 12-spin product trial gives $e\le -0.47121610$ for the ground state. At $q=1/200000$, the expression is strictly negative even at this upper energy. The checker confirms this by raising the positive sides of the comparison to the ninth power and comparing rational numbers. This excludes every smaller value as well. [Integer trial-state check](../../entanglement-depth/upper/)

## Replay

Install NumPy and SciPy in 64-bit Python and run `python verify.py` in this folder. The five matrices and the final rational comparison are rebuilt locally. To save the resulting margins, run `python verify.py --output replay.json`. [Verifier](verify.py) · [Recorded margins](receipt.json)
