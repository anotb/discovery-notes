# The sharp constant-current penalty for passive thermal spectra

For a nonzero positive mixture of exponential impulse responses on a unit time interval, let the peak for unit charge under constant current be compared to the least peak achievable with any current of unit charge. The supremum of this ratio, over all such spectra, is

$$
C=(1+k)\left[2(1-e^{-k/2})/k\right]^2=1.2441130418\ldots,
\quad e^{k/2}=k+2/(k+2),\quad k=1.22601579\ldots .
$$

The nonzero root is unique. The statement assumes heat generation proportional to squared current, an ambient start and a nonnegative causal exponential mixture. Time constants range over positive values. A mass at rate zero is also allowed. The fast and slow endpoint kernels in the proof can be approached by finite positive cooling rates.

## A current optimized for a finite spectrum decreases in time

First take a finite positive sum $K(r)=\sum a_j e^{-\lambda_j r}$. Maximize charge $\int I$ subject to $T(t)=\int_0^t K(t-s)I(s)^2ds\le1$ for all $t$. Its square is the inverse of the least peak for unit charge. The terminal constraint bounds the $L^2$ norm because $K(1)>0$. The feasible set is convex, weakly closed and bounded in $L^2$, so there is a maximizer. Allow signed currents in this argument. Replacing a negative part by its absolute value only improves charge.

The continuous constraints take values in $C[0,1]$, are convex and continuously differentiable on $L^2$, and admit a strictly feasible point $I=0$. Convex Lagrange duality gives a finite nonnegative measure $\nu$ supported on the contact set $T=1$, with stationarity
$$
2 I(s) W(s)=1\quad\text{a.e.},\qquad W(s)=\int_{[s,1]}K(t-s)\,d\nu(t).
$$
Every terminal interval has positive measure, or stationarity would fail there. Thus $W$ is bounded away from zero on each compact subinterval of $[0,1)$ and has bounded variation there. Choose the corresponding representative of $p=I^2$. At an interior atom of $\nu$, $W$ jumps down and $p$ jumps up. But $T'_+(t)-T'_-(t)=K(0)[p(t+)-p(t-)]$ and, at a contact point, $T'_-(t)\ge0\ge T'_+(t)$. This excludes interior atoms. It makes $W$ and $p$ continuous on $[0,1)$.

On the open set $T<1$ the future dual measure is fixed locally as $s$ increases. Each $K(t-s)$ increases, so $W$ increases and $p'\le0$. Here and below the weak inequalities allow a constant rate-zero kernel. On a compact subinterval the derivatives on these gaps are uniformly bounded by the lower bound on $W$, the finite mass and the bounded derivative of $K$.

Write $E$ for averaging mode quantities with weights $a_j/K(0)$ and $z_\lambda(t)=\lambda\int_0^t e^{-\lambda(t-s)}p(s)ds$. At each interior contact $0=T'(t)=K(0)[p(t)-E z_\lambda(t)]$. Hence $p$ on the closed contact set equals the continuously differentiable function $E z_\lambda$. Together with the uniform Lipschitz bounds in the intervening open gaps this makes $p$ locally Lipschitz on $[0,1)$. Almost everywhere on the contact set the two derivatives agree:
$$p'(t)=E[\lambda(p(t)-z_\lambda(t))].$$

Integration by parts splits $p(t)-z_\lambda(t)=b_\lambda+d_\lambda$, where
$$
b_\lambda=e^{-\lambda t}\left[p(0)+\int_0^t e^{\lambda s}\min(p'(s),0)\,ds\right],
\quad 0\le d_\lambda\le\int_0^t(p'(s))_+\,ds .
$$
The bracket in $b_\lambda$ decreases with $\lambda$. Therefore its sign changes at most once, from positive to negative. On contact $E b_\lambda=-E d_\lambda\le0$, which implies $E[\lambda b_\lambda]\le0$. To see this, subtract a separating rate from $\lambda$; the product with $b_\lambda$ is then nonpositive, and the separating rate times $E b_\lambda$ is nonpositive as well. The constant-sign cases follow immediately. On both the contact and slack sets,
$$ (p'(t))_+\le (\max_j\lambda_j)\int_0^t(p'(s))_+\,ds .$$
Gronwall's inequality gives $p'\le0$ almost everywhere. The informed optimal power, and hence current, is nonincreasing.

## Comparing a finite pole with the two endpoint kernels

Normalize each mode to unit integral over ages $[0,1]$. Write $f_\lambda(r)=(1-e^{-\lambda r})/(1-e^{-\lambda})$ for its age distribution function. A zero-rate mode has $f_0(r)=r$; the instantaneous endpoint has all mass at age zero. Let $m$ be a log-concave probability density on $[0,1]$. Given a power profile, use $m(t)dt$ to average its observed temperatures. The resulting weight on power at time $s$ is $W_\lambda(s)=\int_s^1m(t)f'_\lambda(t-s)dt$, with endpoint weights $W_0(s)=\int_s^1m(t)dt$ and $W_\infty(s)=m(s)$.

Set
$$
q_\lambda=\frac{\int m(t)[f_\lambda(t)-t]dt}{\int m(t)(1-t)dt}.
$$
Concavity of $f_\lambda$ and $f_\lambda(1)=1$ imply $0\le q_\lambda\le1$. Let $G(r)=f_\lambda(r)-q_\lambda-(1-q_\lambda)r$. For $0<\lambda<\infty$, $G$ is strictly concave, starts negative, ends at zero, and has $\int m G=0$. It changes sign once in the interior, from negative to positive. By Fubini the difference of the three kernel weights over the prefix $[0,x]$ is
$$
\int_0^x [W_\lambda-q_\lambda W_\infty-(1-q_\lambda)W_0]ds
=-\int_0^{1-x}m(t+x)G(t)dt\ge0 .
$$
For the last inequality, extend $m$ by zero outside its support. On common positive support, $m(t+x)/m(t)$ decreases in $t$ by log-concavity. Comparing that ratio with its value at the sign change shows that the integral against $G$ cannot increase from its unshifted value zero. If the supports cease to overlap at the crossing, the shifted mass lies wholly on the negative side or its ratio at the crossing is zero. Any new support to the left is also on the negative side. The age-zero and constant age distributions give equality when used as endpoint kernels.

Integration by parts against any nonincreasing $p$ now yields
$$\int W_\lambda p\ge\int[q_\lambda W_\infty+(1-q_\lambda)W_0]p.$$
This is the point for which monotonicity of an informed optimum was necessary.

## The endpoint comparator and the matching parameter

For the unnormalized endpoint kernel $\delta_0+k$ the temperature is $u(t)^2+k\int_0^t u^2$. Define
$$
a=\max(0,1-2\ln 2/k),\quad c=(1+ka)^{-1/2},
\quad u(t)=c\exp[-k(t-a)_+/2].
$$
Its peak is one and its charge is
$$Q(k)=\begin{cases}2(1-e^{-k/2})/k& k\le2\ln2,\\
\sqrt{k+1-2\ln2}/k& k\ge2\ln2.
\end{cases}$$
Use the density $m_k(t)=0$ on $t<a$ and
$$m_k(t)=\frac{2e^{k(t-(1+a)/2)}-e^{k(t-a)/2}}{cQ(k)}\qquad(t\ge a).$$
Direct integration gives $\int m_k=1$ and $m_k(s)+k\int_s^1m_k=1/[Q(k)u(s)]$. This verifies the comparator is optimal by weighted Cauchy-Schwarz. The bracket is the product of an exponential and a positive shifted exponential minus a constant; its logarithm has negative second derivative on its positive support. Extending it by zero yields the log-concave density needed above.

Normalize $K$ by its age integral. The spectral probabilities are proportional to each mode's original weight times its age integral. Use the prefix inequality with $m_k$ and choose $k$ so that the spectral-weighted mean of $q_\lambda(k)$ equals $1/(1+k)$. Such a $k$ exists for every finite spectrum containing a positive rate. As $k\downarrow0$ the density tends to uniform and the finite-rate average is strictly less than one. As $k\to\infty$ the density is supported on an interval shrinking to $1$. The defining quotient for $q_\lambda$ is a weighted average of $[f_\lambda(t)-t]/(1-t)$ and hence tends to $1-f'_\lambda(1)>0$ for any positive finite rate. Continuity of the integrals gives the crossing. A spectrum purely at rate zero has ratio one.

Take the optimal nonincreasing power for $K$ under peak one. Its temperature averaged with $m_k$ is at most one. The prefix inequality bounds this average below by the same average in the normalized endpoint model $(\delta_0+k)/(1+k)$. The endpoint dual identity and Cauchy-Schwarz therefore bound squared charge by $(1+k)Q(k)^2$. Since $K$ is normalized, constant current peaks at one. This proves the universal ratio bound.

Every positive spectrum with finite nonzero age integral is approximated from below in its age integral by finite sums (truncate rates and round up rates on a finite grid). The known-spectrum optimum peak at fixed charge is monotone in the kernel, so the finite-spectrum upper ratio passes to the general case.

## Sharpness and the scalar maximization

For $k\le2\ln2$, maximizing $(1+k)Q(k)^2$ gives $e^{k/2}=k+2/(k+2)$. With $x=k/2$, the function $(1+x)e^x-(2x^2+2x+1)$ and its first derivative vanish at zero. Its second derivative is $(x+3)e^x-4$ and is strictly increasing through zero. The function has exactly one positive zero and is positive at $x=\ln2$. The maximizing root therefore lies on the stated branch. On the other branch the objective is $1+(2-2\ln2)/k+(1-2\ln2)/k^2$, decreasing for $k\ge2\ln2$.

The finite kernel $F e^{-F r}+k e^{-B r}$ witnesses sharpness as $F\to\infty$, $B\downarrow0$. For a constant current its peak tends to $1+k$. Since $u(s)^2\le e^{k(t-s)}u(t)^2$ for $s\le t$, the fast convolution on $u$ is at most $Fu(t)^2/(F-k)$. The remaining contribution is bounded by $k\int_0^t u^2$. Thus the unit-charge comparator $u/Q$ has peak at most $F/[(F-k)Q^2]$. This gives the matching supremum over finite, strictly positive rates.
