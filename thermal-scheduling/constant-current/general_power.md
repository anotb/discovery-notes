# Other power laws

The endpoint reduction survives replacing squared current with $|I|^p$, for any $p>1$. For the same class of normalized positive exponential kernels, the sharp constant-current ratio is
$$
C_p=(1+k)\left[\frac{p(1-e^{-k/p})}{k}\right]^p,
\qquad
e^{k/p}=1+\frac{k(1+k)}{p+(p-1)k},
$$
where $k$ is the unique positive root. This corollary changes the power-generation law only. The thermal system is still linear in deposited heat.

Let $h=|I|^p$. In the oracle monotonicity proof, stationarity becomes $p I(s)^{p-1}W(s)=1$. Thus $h$ is a strictly decreasing function of $W$. On contacts the same identity $h=E z_\lambda$ and proof via positive variation apply exactly. Existence now uses reflexivity of $L^p$, with the terminal constraint bounding its norm.

For the endpoint spectrum, put $L=p\ln[p/(p-1)]$, $a=\max(0,1-L/k)$ and $c=(1+ka)^{-1/p}$. The peak-one current and charge are
$$
u(t)=c\exp[-k(t-a)_+/p],\quad
Q=\begin{cases}p(1-e^{-k/p})/k& k\le L,\\
(1+k-L)^{1-1/p}/k& k\ge L.
\end{cases}
$$
Write $b=k(p-1)/p$. A normalized dual density vanishes on $t<a$ and elsewhere equals
$$
m(t)=\frac{p\exp[k(t-1)+b(1-a)]-(p-1)\exp[b(t-a)]}{c^{p-1}Q}.
$$
It integrates to one and satisfies $m+k\int_t^1m=u^{1-p}/Q$. It is nonnegative and log-concave, by the same difference-of-exponentials factorization. For any profile $h$ with $\int (m+k\int_t^1m)h\le1$, Hölder gives $(\int h^{1/p})^p\le Q^p$. For a normalized endpoint spectrum this bound gains the factor $1+k$. The prefix comparison and intermediate-value argument pass the bound to every spectrum. The finite-pole lower uses the same initial segment and exponential heat taper $u^p=c^p e^{-k(t-a)_+}$.

On $k\ge L$ the objective is $(1+k)(1+k-L)^{p-1}/k^p$. Its log derivative has numerator $p(L-1)+[(p-1)L-p]k$ over a positive denominator. The coefficient of $k$ is negative. The numerator at $k=L$ is $(p-1)L^2-p<0$, which follows from $\ln x<(x-1)/\sqrt{x}$ for $x=p/(p-1)>1$. Thus this branch decreases.

On the first branch the sign of the derivative reverses the sign of
$$D(k)=[p+(p-1)k]e^{k/p}-[p+pk+k^2].$$
Here $D(0)=D'(0)=0$, $D''(0)=-1/p$, and $D'''(k)>0$. Hence $D$ has exactly one positive zero. Since the two branches have matching slopes at $L$ (or by evaluating $D(L)$), that zero lies strictly below $L$. The displayed formula follows.
