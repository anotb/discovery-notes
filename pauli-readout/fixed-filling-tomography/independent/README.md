# A finite lower bound for fixed-particle tomography

Let $m$ qubits contain exactly $k$ occupied sites, with $1\le k\le m/2$. A measurement setting fixes an arbitrary two-outcome projective axis at every site. The aim is to distinguish all density matrices in the sector from the resulting joint outcome probabilities. The following bound applies to any fixed list of settings, including ones with site-dependent polar angles and azimuths.

Choose $0\le r\le k$, put $u=k+r$ and $\ell=k-r$, and set

$$a_u={u!\over(2k-u)!(u-k)!^2}={u\choose 2r}{2r\choose r}.$$

Use the convention $\binom{m}{-1}=0$. Then the number of settings is at least

$$
\left\lceil\frac{
   \binom{m}{2r}\binom{2r}{r}
   \bigl[\binom{m-2r}{\ell}-\binom{m-2r}{\ell-1}\bigr]
}{
   \binom{m}{u}-\binom{m}{\ell-1}
}\right\rceil .
$$

Take the largest bound over $r$. For three particles in seven orbitals, $r=2$ gives an input space of dimension 420 and at most 20 independent outputs from that space per setting. **At least 21 settings are necessary**, including for nonlinear reconstruction.

## The subspace of density-matrix differences

Label computational basis states by their occupied $k$-subsets $S$. Consider matrix entries for ordered pairs with $|S\setminus T|=r$. Their difference set $F=S\triangle T$ has $2r$ elements. Choose an ordered split $F=A\sqcup B$ into $r$-subsets. Then $S=A\cup C$ and $T=B\cup C$ for an $\ell$-subset $C$ of the $q=m-2r$ remaining sites.

For each $F,A,B$ choose coefficients $h_C$ satisfying

$$\sum_{C\supseteq D}h_C=0\qquad\text{for every }D\subseteq[m]\setminus F,\quad |D|=\ell-1.$$

There is no condition when $\ell=0$. For $\ell>0$, the same identity holds for smaller $D$: sum the conditions over all $(\ell-1)$-subsets above $D$ and divide by the number of intermediate subsets inside each $C$. The dimension of the allowed coefficient space is $\binom q\ell-\binom q{\ell-1}$ by the inclusion-matrix argument below.

Place these coefficients in the entries indexed by $(A\cup C,B\cup C)$ and set other entries to zero. For $r>0$, use conjugate coefficients on reversed orientations. Each pair of orientations gives two real coordinates per independent complex entry. For $r=0$ use real diagonal coefficients. Distinct $F$ and ordered splits occupy distinct entries. The resulting **real** dimension $D_0$ is exactly the numerator of the bound. Every matrix in this space is traceless. For $r>0$ all its entries are off-diagonal. For $r=0$ the coefficient sum vanishes by the condition at the empty set.

## How many directions one setting can see

Write $A_i$ for the measured Pauli axis, $c_i=\langle0|A_i|0\rangle$, and $K_i=c_i I-A_i$. The moment operators $K_L=\prod_{i\in L}K_i$ for all site subsets $L$ span the same space as the joint outcome effects, since $I,K_i$ and $I,A_i$ span the same single-site space.

The empty-site diagonal of $K_i$ is zero and its occupied-site diagonal is $2c_i$. For the matrix entry at $(A\cup C,B\cup C)$ to contribute to a moment, one must have

$$F\subseteq L\subseteq F\cup C.$$

When this holds its coefficient is a transverse factor fixed by the setting and the oriented split of $F$, multiplied by $\prod_{i\in L\setminus F}2c_i$. It is independent of the portion of $C$ outside $L$. Thus all moments of order below $u$ vanish on the chosen subspace: they sum $h_C$ over all $C$ containing the proper subset $L\setminus F$. Moments of order above $u$ vanish because $|F\cup C|=u$. Only the $\binom mu$ moments indexed by $U$ of order $u$ remain.

Assume initially that every $c_i$ is nonzero. Divide the output for $U$ by $\prod_{i\in U}2c_i$. Call it $y_U$. The contribution of any fixed oriented split is now

$$
\mathbf{1}_{F\subseteq U}\,\gamma_{F,A,B}\,h_{U\setminus F}
$$

with $\gamma_{F,A,B}$ independent of $U$. For every $D\subseteq[m]$ of size $\ell-1$, sum this expression over all $U\supseteq D$. The coefficient sum is over exactly the $\ell$-subsets $C$ of $[m]\setminus F$ with $C\supseteq D\setminus F$. It vanishes because $|D\setminus F|\le\ell-1$. Hence every normalized output vector satisfies $\sum_{U\supseteq D}y_U=0$. This yields $\binom m{\ell-1}$ independent row relations. For $\ell=0$ none are needed.

One setting therefore contributes at most $B_0=\binom mu-\binom m{\ell-1}$ independent real measurements on the chosen space. This bound also holds at a zero polar component. In any fixed input basis, the entries of the **unnormalized** outcome-effect matrix are continuous functions of the local axes. Every minor of size $B_0+1$ vanishes when all $c_i\ne0$. Those axes are dense on the product of Bloch spheres, so the minors vanish for every physical setting. This also covers longitudinal axes with vanishing transverse components.

With $t B_0<D_0$, the measurement map on this space has a nonzero Hermitian kernel element $W$. Let $d=\binom mk$. The distinct states $I_d/d\pm\epsilon W$ give identical outcome probabilities for every setting; both are positive for $0<\epsilon<1/(d\lVert W\rVert_{\mathrm{op}})$. This proves the stated lower bound without assumptions on the subsequent processing.

## The inclusion-matrix rank used twice above

On an $M$-element set, the inclusion matrix from $v$-subsets to $w$-subsets has full row rank $\binom Mv$ over the reals if $v\le\min(w,M-w)$. Here is a short proof. Suppose weights $f$ on $v$-subsets sum to zero inside every $w$-subset. For $v=0$ this directly gives $f=0$. Otherwise fix distinct $i,j$. Subtract the equations for $E\cup\{i\}$ and $E\cup\{j\}$ for every $(w-1)$-set $E$ outside $i,j$. On the remaining $M-2$ points, all sums of the weights $f(D\cup\{i\})-f(D\cup\{j\})$, indexed by $(v-1)$-sets, vanish inside every $(w-1)$-set. The rank condition still holds after reducing $v,w$ by one and $M$ by two. Induction shows the weights agree under any single exchange. Thus $f$ is constant, and its sum inside a $w$-subset forces that constant to be zero. With $m\ge2k$, the rank condition holds both at $(M,v,w)=(m-2r,\ell-1,\ell)$ and at $(m,\ell-1,u)$.

## Consequence at large orbital count

The numerator is $D_0=\binom mu a_u(1-\ell/(m-u+1))$. If $\ell=0$, the lower bound is exactly $a_u=\binom{2k}{k}$ already at $m=2k$. If $\ell>0$ and $m\ge u-1+\ell a_u$, the quantity $D_0/\binom mu$ is at least $a_u-1$. Here $B_0<\binom mu$ and $D_0>0$, so $D_0/B_0>a_u-1$. At least $a_u$ settings are necessary. Applying this at a maximizing $u$ gives the matching large-$m$ lower bound for the union-by-union construction. For $k=3$ this argument already attains 30 settings at $m=34$.

Run `python finite_bound.py 7 3` to inspect the dimensions and individual lower bounds. The script uses integer arithmetic.
