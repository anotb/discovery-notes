# How many measurement settings does a fixed-particle quantum state need?

Suppose a device has exactly three particles in a register of qubits. Each qubit records whether an orbital is occupied. **Thirty settings of single-qubit measurements suffice to reconstruct the full density matrix, however many orbitals the register has.** Once there are at least 34 orbitals, no choice of 29 settings can distinguish all states. Smaller registers have their own exact answers: 20 settings for six orbitals, 21 for seven, and 23 for eight.

For any fixed particle count $k\ge1$, the optimal number of settings that works for every register size is

$$
A_k=\max_{0\le r\le k}\binom{k+r}{2r}\binom{2r}{r}.
$$

| Particles | Settings sufficient at every size | Orbital count from which the lower bound also gives this number |
| ---: | ---: | ---: |
| 1 | 2 | 2 |
| 2 | 6 | 4 |
| 3 | 30 | 34 |
| 4 | 140 | 146 |
| 5 | 630 | 638 |

The last column gives sufficient thresholds. The states may be mixed and have complex coherences. The axes can vary by site. A setting is fixed before collecting its outcomes and is repeated on fresh preparations. We assume the occupation count is known exactly. The number of density-matrix entries still grows as $\binom mk^2$ for $m$ orbitals. Holding the number of settings fixed says nothing by itself about the shots needed for a specified precision.

## Constructing the measurements

Label the computational basis states by their occupied sets $S$, with $|S|=k$. In setting $h=0,\ldots,A_k-1$ measure the axis

$$
A_i(h)=\begin{pmatrix}c & s\bar z_i^{\,h}\\ s z_i^{\,h} & -c\end{pmatrix},
\qquad c=3/5,\ s=4/5.
$$

The site phases $z_i$ are specified below. Given the observed signs $x_i$, take the mean of $\prod_{i\in L}(c-x_i)$ for each subset $L$ of interest. This measures the product of the local operators $cI-A_i(h)$. The empty-site diagonal entry of each factor is zero. Between occupation strings $S,T$, the product can contribute only if $S\mathbin\triangle T\subseteq L\subseteq S\cup T$. This lets us reconstruct entries in descending order of their union size.

Fix a union $U$ of size $k+r$. At the stage $L=U$, subtract all known contributions from proper supersets. There are $2r$ sites where $S$ and $T$ differ. Choose those sites, then choose the $r$ occupied on the row side. The remaining $k-r$ sites are occupied on both sides. There are $a_u=\binom{k+r}{2r}\binom{2r}{r}$ ordered matrix entries to find, with $u=k+r$. They all enter with the same nonzero magnitude $(-s)^{2r}(2c)^{k-r}$. The phase of each entry is $w_{ST}^h$, with

$$
w_{ST}=\prod_{i\in S\setminus T} z_i\,\prod_{j\in T\setminus S}\bar z_j .
$$

If these nodes are distinct within the union, the first $a_u$ settings give an invertible Vandermonde matrix. Both orientations of every off-diagonal pair are included. Diagonal populations are the final step.

One exact choice is $z_j=((3+4\mathrm{i})/5)^{3^j}$, where $j$ numbers the orbitals starting at zero. Signed digits in base three identify the two difference sets uniquely. The base has infinite multiplicative order: its real part doubled is $6/5$, whereas the sum of a root of unity and its conjugate is an algebraic integer. For a fixed union, the sites absent from both difference sets are precisely the shared occupied sites. The nodes are therefore distinct. A fixed-$k$ construction on a polynomial-size angular grid is described below.

## Why fewer settings eventually fail

There is a short dimension argument that proves optimality at sufficiently large register size. Look only at Hermitian operators with entries on unions of size at most $u$. This real vector space has dimension

$$
D=\sum_{v=k}^{u}\binom mv a_v.
$$

In any product measurement, shift each local observable by its empty-site diagonal entry. Products of these shifted observables still span all outcome effects, and products on more than $u$ sites vanish against every operator in this space. Each setting supplies at most $M=\sum_{v=0}^{u}\binom mv$ independent measurements on it. All settings include identity. If $D-1>t(M-1)$, there is a nonzero invisible traceless Hermitian matrix. Adding and subtracting a sufficiently small multiple of it from the maximally mixed sector state produces two valid states with identical outcomes.

For fixed $k,u$, the ratio $(D-1)/(M-1)$ tends to $a_u$ as $m$ grows. Choosing a union size that maximizes $a_u$ rules out $A_k-1$ settings for all sufficiently large $m$. This argument applies to arbitrary local axes and subsequent processing of their outcome probabilities.

The finite bounds in the table use a sharper obstruction. For each oriented set of flipped orbitals, choose coefficients on the shared occupied orbitals whose lower-order sums all vanish. Only measurements on exactly $u$ sites can see these operators. Even those measurements obey linear relations within each setting. With three particles on seven orbitals, this gives 420 independent operator directions and at most 20 measured directions per setting. With eight orbitals the numbers are 1,260 and 55. The corresponding lower bounds are 21 and 23. [Finite lower bound, proof and integer checker](independent/)

## Three particles on six, seven and eight orbitals

The attached schedules specify an azimuth on a 1,009-point circle for every qubit in every setting. Reducing each physical outcome projector in the sector modulo 10,091 gives a direct rank check. A nonzero minor in this finite field certifies a nonzero minor in the original complex matrix, since the chosen field element has order 1,009. The effect matrices are Hermitian, so full complex span also gives full real span of Hermitian observables. [Measurement axes](phases.json) · [Rank verifier](finite.py)

| Orbitals | Settings | Operator rank |
| ---: | ---: | ---: |
| 6 | 20 | 400 |
| 7 | 21 | 1,225 |
| 8 | 23 | 3,136 |

For six orbitals, the twenty ordered coherences connecting complementary three-particle strings give the lower bound directly. In any fixed product basis, the off-diagonal factor at a changed site has the same phase for both local outcomes up to a sign. All six sites change in every such coherence, so the complementary-pair subspace contributes at most one independent direction per setting. The finite lower-bound proof includes this case.

## Phase spacing and prior work

For fixed $k$, exponentially fine angular spacing in $m$ can be avoided. Choose a prime $p>\max(m,2k)$, radix $b=2kp$, and set $t_i=\sum_{j=1}^{2k}(i^j\bmod p)b^{j-1}$. Take $z_i=\exp(2\pi\mathrm{i}t_i/Q)$ for an integer $Q>4k\max_i t_i$. Equal nodes would equate two sums of at most $2k$ marks per side. There are no carries in the radix and no wrap modulo $Q$. Equality of the power sums modulo $p$ determines the two multisets by Newton's identities, since $1,\dots,2k$ are invertible modulo $p$. This determines the signed difference sets. Taking the smallest such $Q$ gives $Q=O_k(m^{2k})$. In setting $h$, use site azimuth $2\pi h t_i/Q$ and longitudinal component $3/5$. The generator returns the marks, period and number of settings. Statistical errors can still be large. [Generate the schedule](phase_grid.py)

Earlier work showed how a measurement on a larger system can be informationally complete on a known subspace. Fermionic partial tomography and classical shadows address related measurements with different targets and operation sets. The count here concerns full state tomography by fixed single-qubit projective measurements. [Subspace measurements, Řeháček et al.](https://doi.org/10.1103/PhysRevLett.103.250402) · [Fermionic partial tomography](https://doi.org/10.1103/PhysRevX.10.031064) · [Two-particle reconstruction on explicit complex states](../two-particle-tomography/)

## Replay

Run these commands in this folder. The counts use the standard library. The direct effect-matrix rank checks use NumPy and python-flint; the eight-orbital case can use about a gigabyte of memory.

```sh
python counts.py
python phase_grid.py 8 3 --verify-nodes
python independent/finite_bound.py 7 3
python -m pip install numpy python-flint
python finite.py
```

Rahil Banthia
