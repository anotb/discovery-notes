# No stationary pyrochlore state can exclude spin-two tetrahedra

Four spin halves can have total spin zero, one or two. In every ground state of the uniform nearest-neighbor spin-½ Heisenberg antiferromagnet on the pyrochlore lattice, measuring a uniformly chosen tetrahedron gives spin two with probability **greater than 1 in 200,000**. An independent upper bound puts the same probability below 9.57324%. The lower number establishes that discarding the *entire* quintet sector changes the ground state. The interval leaves considerable room for its true weight. [Upper bound and triplet population](../spin-populations/)

The sector is present throughout the spectrum. **Every stationary state has spin-two probability greater than 1 in 6 million**, regardless of its energy. Two finite certificates give lower bounds of 1 in 10 million and 1 in 6 million. [Sharper all-energy bound](independent/stationary-note.md) This includes energy eigenstates, their stationary mixtures, and the corresponding bulk states. No assumption of magnetic order enters the calculation.

The distinction between a small probability and zero matters here. The related pyrochlore Klein Hamiltonian has exact ground states in which every tetrahedron avoids spin two. Chandra and Sahoo studied local spin probabilities on finite Heisenberg clusters. The bounds here concern the spatial average in the bulk Heisenberg model, including mixtures in a degenerate ground space. [Nussinov, Batista, Normand and Trugman](https://doi.org/10.1103/PhysRevB.75.094411) · [Chandra and Sahoo, Fig. 4](https://doi.org/10.1103/PhysRevB.97.144407)

## Why a zero probability would fix the energy

Use units with exchange $J=1$. For a central tetrahedron $t$, let $P$ be its spin-two projector. Write $V$ for the sum of the twelve bonds from its four sites to their three neighbors outside $t$. Across the lattice each bond appears in exactly two such sums. There is one tetrahedron per two sites, so the tetrahedron average of $V$ equals $4e$, where $e$ is the energy per spin. All commutators below involve finite sets of bonds.

In a stationary state, $\langle[H,A]\rangle=0$ for every local $A$. Only the twelve radial bonds contribute to $[H,P]=[V,P]$. Taking $A=PV$ gives

$$
\langle VPV\rangle=\langle P(V^2-[H,V])\rangle.
$$

If the mean probability $q$ of spin two is zero, positivity makes both terms $\langle P\rangle$ and $\langle VPV\rangle$ zero in the spatially averaged state. The reduced state of the five-tetrahedron star is then supported on vectors annihilated by the central and four outer projectors and by $PV$.

The three exterior spins on an arm can combine to spin ½ or spin 3/2. Their total spin is conserved by all five projectors and $V$. Let $r$ count arms of spin 3/2. Permuting arms gives equivalent problems. Total spin rotation symmetry puts one representative of every multiplet in the zero-magnetization sector. The multiplicity of an external spin-½ representation repeats an identical calculation. The following dimensions are per placement and multiplicity.

| $r$ | Star dimension at zero magnetization | Dimension after all five projectors and $PV$ | Positive and zero directions of $V+3/2$ on that subspace |
| ---: | ---: | ---: | ---: |
| 0 | 70 | 40 | 40, 0 |
| 1 | 112 | 12 | 7, 5 |
| 2 | 196 | 0 | 0, 0 |
| 3 | 352 | 0 | 0, 0 |
| 4 | 646 | 0 | 0, 0 |

Integer nullspace and inertia calculations establish both $V\ge-3/2$ on the allowed subspace and the absence of two or more quartet arms. The first fact gives $e\ge-3/8$. [Exact zero-weight calculation](zero_weight.py)

For the reverse inequality, on a single tetrahedron let $R_i$ project its face opposite site $i$ onto spin 3/2. Summing the four face Casimirs gives $\sum_i R_i=2\mathbf S_t^2/3$. At zero quintet weight its expectation is $4p_1/3$, where $p_1$ is the spin-one probability. Summing $r$ over stars counts every face once. Thus $4p_1/3\le1$. The six-bond energy of one tetrahedron is $(\mathbf S_t^2-3)/2$, so $e=-3/4+p_1/2\le-3/8$.

Consequently, any stationary bulk state with zero mean quintet weight would have energy exactly $-3/8$ per spin and $p_1=3/4$. A periodic product of twelve-spin trial states already has energy below $-0.47121610$. The geometry also rules out the remaining energy. [Integer trial state and lattice covering](../entanglement-depth/upper/)

## Why the exception cannot occur

Equality forces $r_t=1$ on the support of every star in the spatially averaged state. Take two centers of the same orientation sharing a neighboring tetrahedron $b$. Their other neighbors are distinct: two common neighbors would form a four-cycle on the diamond lattice. Distinct tetrahedra of the same orientation share no spins. Thus the commutator of their $r$ operators equals $[R_i,R_j]$ on $b$, for the faces opposite the two shared sites. Each such commutator must annihilate the state. An exact four-spin identity gives

$$
\sum_{i<j}[R_i,R_j]^\dagger[R_i,R_j]=\frac{32}{81}P_1 .
$$

Here $P_1$ is the tetrahedron's spin-one projector. The commutators would force $p_1=0$, contradicting $p_1=3/4$. This excludes the entire zero-quintet subspace as a possible support for a stationary state. [16-dimensional identity](faces.py)

## Quantifying the probability

A direct certificate in the same five sectors proves the local operator inequality

$$
V+13/8+1024(P+\textstyle\sum_{o}P_o)+16VPV\ \ge\ 0.
$$

Here $o$ runs over the four outer tetrahedra. The interval of eigenvalues of $V$ is contained in $[-5,3]$ by adding the four disjoint arm interactions. In $[H,V]$, the energy internal to each exterior triple commutes with its total spin. The remaining terms come from overlapping bond pairs, at most 36 involving a central bond and 36 involving a bond beyond the star. Each commutator has norm at most ½ because a bond differs from a spin swap divided by two by a scalar. Hence $\|[H,V]\|\le36$ and $\|V^2-25I/2\|\le25/2$. Cauchy–Schwarz applied to the stationarity identity gives

$$
\langle VPV\rangle\le (97/2)\sqrt{\langle P\rangle}+
(25/2)\langle P\rangle.
$$

After spatial averaging and using concavity of the square root, $4e+13/8+5320q+776\sqrt q\ge0$. Substituting the twelve-spin variational upper bound gives $q>10^{-7}$. The verifier constructs integer forms, proposes dyadic Cholesky factors, and certifies each residual using bounded, integer-exact dot products. [First-moment verifier](verify.py) · [Certificate margins](receipt.json)

A second calculation replaces $VPV$ by $[H,P]^\dagger[H,P]$ and bounds its expectation using the ninth spectral moment of the local projector. It gives the stronger bound $q>1/200000$. Spatial averaging in both arguments allows different tetrahedra to have different local probabilities. The bounds hold on sufficiently large compatible periodic samples and in bulk limits with vanishing boundary fraction. [Higher-moment derivation and separate verifier](independent/)

### A number that applies at every energy

Write $d$ for the spatial mean of $\langle(r_t-1)^2\rangle$. The face-Casimir identity gives $\overline{\langle r\rangle}=4p_1/3+4q$ even when $q>0$. Together with the tetrahedron energy identity, this gives $\overline{\langle V+3-3r/2\rangle}=0$ exactly. The following operator has a positive certificate in all five star sectors:

$$
V+3-3r/2-(r-1)^2+1/8192
+4096(P+\textstyle\sum_o P_o)+64[V,P]^\dagger[V,P].
$$

The same stationary spectral-moment bound as above, with $C=6\prod_{j=1}^{8}(18+5j)$, now gives $d\le 1/8192+20480q+64C^{2/9}q^{8/9}$. All constants are independent of system size. [All-energy star certificate and rational comparison](all_energies.py)

To constrain $d$ from the other side, take all four centers $t_i$ neighboring one tetrahedron. Each $r_{t_i}=R_i+k_i$, where $k_i$ sums face projectors on its other three outer tetrahedra. Those twelve tetrahedra are distinct and of the same orientation, so all $k_i$ commute, have integer spectra in $\{0,1,2,3\}$, and commute with all four $R_i$. On the central tetrahedron, $\sum_i(R_i+k_i-1)^2\ge P_1/3$ for every such assignment. Values $k_i\ge1$ give at least the $k_i=1$ square, leaving only 16 small integer matrices to check. Averaging gives $p_1\le12d$. Meanwhile $\overline{\langle r\rangle}\ge1-\sqrt d$ gives $p_1\ge(3/4)(1-\sqrt d-4q)$. If $q\le10^{-7}$, the star bound gives $d<1/22$, making the lower bound on $p_1$ larger than its upper bound. [Sixteen face checks](faces.py)

## Starting with zero quintets

Prepare any state entirely in the zero-quintet subspace and turn on the uniform Heisenberg Hamiltonian. Write $q(\tau)$ for the mean quintet probability at dimensionless time $\tau=Jt/\hbar$. It initially grows at a rate bounded below:

$$
\lim_{\tau\to0}\frac{q(\tau)}{\tau^2}>\frac1{1400}.
$$

Indeed, at $q(0)=0$, the two bounds on $p_1$ imply $d>1/21$. The star inequality then gives $g\ge(d-1/8192)/64>1/1400$, where $g$ is the mean expectation of $[H,P]^\dagger[H,P]$. Since $P$ annihilates the initial state locally, $q(0)=q'(0)=0$ and $q''(0)=2g$. The derivatives are local nested commutators, so their bounds at any fixed order are independent of system size. This is an initial curvature bound; it makes no assumption about equilibration or the later trajectory.

This also gives a finite interval: $q(\tau)>\tau^2/5600$ for $0<|\tau|\le 1/6000$. To see this, expand the evolved local projector through first order. The nested-commutator count gives $\|[H,[H,P]]\|\le 6\cdot23$, so the norm of the remainder is at most $69\tau^2$. Take the spatially averaged state-vector norm of the projected amplitude. Its constant term vanishes, and its linear coefficient has norm $\sqrt g$. Thus $\sqrt{q(\tau)}\ge |\tau|\sqrt g-69\tau^2$. On the stated interval the remainder costs less than half the guaranteed linear term. The argument applies to mixed preparations as well.

## Replay

With Python, NumPy and SciPy installed, run the following from this directory.

```sh
python verify.py
python zero_weight.py
python faces.py
python all_energies.py
python independent/verify.py
python independent/stationary.py
python ../entanglement-depth/upper/verify.py
python ../entanglement-depth/upper/geometry.py
```

Rahil Banthia
