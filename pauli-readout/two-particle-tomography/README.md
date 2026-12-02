# Six measurement settings for two-particle tomography

Suppose a register of $m\ge4$ qubits has exactly two occupied sites. **Six settings of single-qubit projective measurements determine its entire density matrix. Five can never suffice.** This includes complex mixed states and requires individual control of the measurement axes. The same result holds for two holes by exchanging zero and one.

For two spin blocks, each with two electrons or two holes and at least four orbitals, the exact minimum is **36**. The blocks can be entangled. For the twelve-qubit lithium hydride model of Bravyi and colleagues, the sector with two electrons of each spin has dimension 225. Those 36 settings recover all 50,625 operator coordinates, including the known trace, across that sector. These counts concern ideal outcome probabilities. They do not specify a shot budget. [Molecular example](https://arxiv.org/abs/1701.08213)

The same counting problem has a general answer for any fixed particle number. With three particles, the optimal number that works at every register size is 30. [General formula and finite-size proofs](../fixed-filling-tomography/)

## The measurement

Write $|S\rangle$ for the computational basis state whose occupied sites form the two-element set $S$. Take $c=3/5$, $s=4/5$, and let each site $i$ have a phase $z_i$ of modulus one. In setting $h=0,1,\dots,5$ measure

$$
A_i(h)=\begin{pmatrix}c&s\bar z_i^{\,h}\\s z_i^{\,h}&-c\end{pmatrix}.
$$

Every outcome gives signs $u_i=\pm1$. For each subset $L$ of two, three or four sites, average $\prod_{i\in L}(c-u_i)$ over the shots of a setting. This estimates the moment of $K_L(h)=\prod_{i\in L}(cI-A_i(h))$.

The diagonal entries of the single-site factor are zero for an empty site and $2c$ for an occupied site. Its off-diagonal entries carry the phase of the measured axis. Therefore $\langle S|K_L(h)|T\rangle$ can be nonzero only if

$$
S\mathbin{\triangle}T\subseteq L\subseteq S\cup T .
$$

When these containments hold, set $d=|S\mathbin{\triangle}T|$ and $w_{ST}=\prod_{i\in S\setminus T}z_i /\prod_{j\in T\setminus S}z_j$. The matrix element is

$$
(-s)^d(2c)^{|L|-d} w_{ST}^{\,h}.
$$

The measured moment consequently involves the density entry $\rho_{T,S}$ for each such ordered pair.

Recover the entries in descending order of $|S\cup T|$. For a fixed $L$, subtract the contributions already determined for proper supersets of $L$. For the remaining terms the union equals $L$. There are six ordered pairs when $|L|=4$ (disjoint two-element sets), six when $|L|=3$ (one common site), and one when $|L|=2$ (a diagonal population). Within each of these three cases the prefactor is a fixed nonzero number. The remaining system is a Vandermonde matrix in $w_{ST}$. Distinct nodes make it invertible. Both orientations of a pair occur, so the reconstruction includes its imaginary coherence.

## Choosing the phases

One rational construction for every $m$ is $z_i=((3+4\mathrm i)/5)^{3^i}$, starting at $i=0$. Every real and imaginary axis coordinate is rational. For fixed union $L$ the signed difference vector $1_S-1_T$ determines the ordered pair, because sites of $L$ with difference zero belong to both. Distinct such vectors have distinct balanced-ternary exponents. The base has infinite multiplicative order: if $(3+4\mathrm i)^t=5^t$ for a positive integer $t$, substituting $\mathrm i=2$ modulo 5 would give $1=0$. The corresponding phases are distinct.

A second construction uses the Sidon sequence of Erdős and Turán to bound the spacing on a grid of polynomial size. Choose an odd prime $p\ge m$, and let $t_i=2\,p\,i+(i^2\bmod p)$ for $0\le i<m$. These integers have distinct unordered pair sums, allowing repeated summands. Equality of two sums gives both the ordinary index sum and the sum of the two residues because the low digits add to less than $2p$. Reducing modulo $p$ recovers the sum and the sum of squares of the two indices, hence their product and the unordered pair. [Erdős and Turán, 1941](https://doi.org/10.1112/jlms/s1-16.4.212)

Let $Q=4\max_i t_i+1$ and $z_i=\exp(2\pi\mathrm i t_i/Q)$. For a four-site union the phase indices are twice an unordered pair sum minus the total over the four sites. They are distinct modulo $Q$. For a three-site union they are the six ordered differences, also distinct by the pair-sum property. Each pair of distinct nodes is separated by at least $\delta=2\sin(\pi/Q)$. Taking the first prime at least $m$ gives $Q=O(m^2)$. A six-node inverse Vandermonde has entries bounded by $2^5/\delta^5$ by the Lagrange formula, so the condition number of each individual six-by-six inversion is at most $36\,(2/\delta)^5$. Noise can also propagate through the subtraction of larger-union terms. Large shot counts can be needed to estimate small coherences.

## Why six settings are necessary

Fix four sites, set all other sites empty, and consider the three complementary pairs of two-site states within those four. Their complex coherences give a six-real-dimensional space of traceless Hermitian operators. Restrict any product measurement effect to these entries. Every complementary pair differs on all four sites. At each of those sites the off-diagonal entry of an outcome projector is the signed transverse component of its measurement axis, with its complex conjugate used in the reverse orientation. The product of all four outcome signs is common to every complementary pair. Outside the four sites the diagonal factors are common scalars. The axes set the three relative phases once for the entire setting.

All outcomes in one setting thus probe at most one real direction in this six-dimensional space. With fewer than six there is a nonzero invisible traceless Hermitian operator $B$. Adding or subtracting a sufficiently small multiple of $B$ from the maximally mixed state produces two valid density matrices with identical probabilities in every chosen setting. The obstruction applies to arbitrary local axes and arbitrary classical processing.

For two blocks, Cartesian products of the six settings reconstruct a product basis for the full operator algebra, even on entangled inputs. For the converse, the tensor product of the two six-dimensional invisible-direction test spaces has real dimension 36. Each global setting still accesses at most one direction in this space because physical effects factor across the two blocks. The same positive-state argument proves the lower bound of 36.

With only three orbitals, two particles are equivalent to a single hole. Its exact count is two for any $m\ge2$: a pair union has two ordered nodes, and one basis can read only one quadrature of that pair. For $m=2$ the sector of two particles has dimension one. The lower bound of six uses four available sites.

## Checks and prior work

Run `python verify.py` with standard Python to reproduce [the recorded ranks](ranks.json). The program constructs the actual tensor-product outcome operators, restricts them to the promised sector and computes their cumulative rank. It checks both phase constructions using prime-field images of their exact coefficients. A nonzero minor modulo the chosen prime certifies a nonzero minor in characteristic zero. With two electrons in six orbitals the successive ranks are 55, 104, 147, 181, 203 and 225.

For a working six-orbital example we also searched for six independent rows of azimuths on a 1,009-point grid. The [six physical configurations](six-orbital.json) give a largest local inversion condition number of 9.70, compared with about 51,298 for the explicit pair-sum construction on the same six orbitals. These are measurements of the local equation systems, before errors propagate between systems. The exact rank checker tests this design separately. [Reconstruction code](reconstruct.py)

With NumPy installed, run `python reconstruct.py`. It simulates all physical outcomes using a complex mixed state and individual qubit eigensystems, then reconstructs the state from those probabilities. The largest error in a density-matrix element was below $4\times10^{-16}$ in the six-orbital replay with ideal probabilities. For experimental counts, normalize each of the six rows to unit sum and use `python reconstruct.py --orbitals 6 --input probabilities.json --output rho.npy`. Each row contains the 64 outcomes ordered by integer bit string, with site zero the least significant bit. A zero bit denotes the positive-axis outcome. The estimates are linear, so finite samples can give a matrix outside the physical density-matrix set.

Řeháček and colleagues showed how a measurement on a larger space can yield information about noncommuting observables in a promised subspace. Trapped-ion experiments have measured populations and coherences in single-excitation states using distinct site-occupation and correlation readouts. Fermionic reduced-state tomography for general particle numbers has separate shot-complexity and circuit-count bounds. Our result specifies the minimum number of fixed product-projective settings for full tomography under a two-particle promise. [Subspace measurements](https://doi.org/10.1103/PhysRevLett.103.250402) · [Ion-ring tomography](https://doi.org/10.1103/PhysRevX.13.021021) · [Fermionic partial tomography](https://doi.org/10.1103/PhysRevX.10.031064)

Rahil Banthia
