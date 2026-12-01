# Sparse changes to a known quadratic character

Use the notation of the [statement](README.md#statement). All vectors have coordinates in $\mathbb Z/p\mathbb Z$. Write $a^*(x)=a(-x)$, let juxtaposition mean cyclic convolution, and write $C_f=ff^*$ for autocorrelation. Let $\delta$ be the unit mass at zero and $\mathbf1$ the constant-one vector.

### 1. The reference supplies an exact inverse on zero-sum vectors

Because $p\equiv 3\pmod4$, $\chi^*=-\chi$. Also

$$\chi^*\chi=p\delta-\mathbf1.$$

The value of the left side at zero is $p-1$. Its value at a nonzero shift $s$ is $\sum_x\chi(x(x+s))$. For $x\ne-s$ the summand equals $\chi(x/(x+s))$; the map $x\mapsto x/(x+s)$ takes every field value except 1 exactly once. The sum is consequently $-1$. Thus convolution by $\chi^*\chi$ on a zero-sum vector multiplies it by $p$.

### 2. Rounding recovers the two-sided flip count

Put $f=\chi+d$, and let $b(x)$ indicate a flip away from zero. If there are $r\le R$ such flips, then $d(0)=\pm1$ and $d(x)=-2\chi(x)b(x)$ for $x\ne0$. The odd difference $h=d^*-d$ has sum zero and satisfies

$$ h(0)=0,\qquad h(x)=2\chi(x)\bigl(b(x)+b(-x)\bigr)\quad(x\ne0). $$

Expanding the observed autocorrelation and applying the first identity gives

$$
\begin{aligned}
C_f-\chi\chi^*&=\chi h+dd^*,\\
\chi^*\bigl[C_f-\chi\chi^*-(1+4R)\delta\bigr]
 &=p h+\chi^*\bigl[dd^*-(1+4R)\delta\bigr].
\end{aligned}
$$

The diagonal value $dd^*(0)$ is $1+4r$. The total absolute mass of $dd^*$ is at most $\|d\|_1^2=(1+2r)^2$, so its absolute mass off zero is at most $4r^2$. Therefore

$$
\left\|\chi^*\bigl[dd^*-(1+4R)\delta\bigr]\right\|_\infty
\le 4r^2+4(R-r)\le 4R^2<p .
$$

The second inequality holds for integers $0\le r\le R$ (if $R=0$, both sides vanish). Every entry of $h$ is even. Dividing the known left side of the expanded identity by $2p$, rounding to the nearest integer, and doubling thus yields $h$ exactly. The displayed formula for $h(x)$ gives the number of changed signs, 0, 1 or 2, in every pair $\{x,-x\}$.

### 3. The even part has only a global sign ambiguity

Write $u=(d+d^*)/2$ and $v=(d-d^*)/2$. The odd part $v=-h/2$ is known. From the first expansion so is $dd^*$. Since $dd^*=(u+v)(u-v)=u^2-v^2$, the convolution square $u^2$ is known.

Suppose two even parts $u_1,u_2$ from permitted words give that square. Evaluate their coefficient polynomials at a primitive $p$-th root of unity $\zeta$. Evaluation transforms cyclic convolution into multiplication in the field $\mathbb Q(\zeta)$. Hence $u_2(\zeta)=u_1(\zeta)$ or $u_2(\zeta)=-u_1(\zeta)$. In the chosen case the rational polynomial $u_2\mp u_1$ is divisible by the minimal polynomial $1+x+\cdots+x^{p-1}$. Its degree is at most $p-1$, so all its coefficients are equal.

The two supports are contained in the origin and the affected antipodal pairs determined by the common $h$. Together these cover at most $1+2R<p$ sites. At a remaining coordinate both candidates vanish. Their constant difference for the chosen sign therefore vanishes everywhere, so $u_2=u_1$ or $u_2=-u_1$.

Both odd parts were fixed. Thus the two candidate edits are $d$ and $-d^*$; the corresponding sign words are $f$ and $-f^*$. Both satisfy the same radius bound and have the same autocorrelation, which proves the assertion.

### A limited noise guarantee

If an observed autocorrelation differs by a vector $n$, the rounding argument for $h$ remains valid whenever $4R^2+\|n\|_1<p$, since $\|\chi^*n\|_\infty\le\|n\|_1$. This conclusion concerns the number of flips per antipodal pair. The recovery of their remaining orientations and the uniqueness statement above use exact autocorrelation.
