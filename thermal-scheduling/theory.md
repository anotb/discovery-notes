# What can be said about the unknown optimal waveform?

Let $H(\lambda)$ denote the best peak temperature for a unit of charge delivered by time one when the cooling rate is known. Write $c=1-\log 2$. Above $\lambda=\log 2$, $H(\lambda)=\lambda/(\lambda+c)^2$. The arguments below use all nonnegative measurable currents. Time is normalized to the length of the charging window.

**There is one optimal waveform, up to equality almost everywhere.** Scale the temperature allowance so that every system must satisfy $T_\lambda(t)\le H(\lambda)$ and maximize the work $Q=\int_0^1 J$. Set $p=J^2$. All the constraints become linear in $p$. Taking $\lambda\to\infty$ gives $p(t)\le1$ at almost every $t$: the one-sided exponential averages $\lambda T_\lambda(t)$ converge to $p(t)$ at its Lebesgue points, and $\lambda H(\lambda)\to1$. The constraint at zero cooling ensures $p$ is integrable. The feasible densities form a weak-star closed subset of the unit ball in $L^\infty$. They are compact in this topology, since the time-and-rate constraints are pairings with integrable kernels.

The objective $\int\sqrt p$ is strictly concave and weak-star upper semicontinuous. For the latter assertion, write it as the infimum of the affine continuous tangent bounds $\tfrac12\int(p/v+v)$ over measurable $v$ bounded and bounded away from zero. Taking $v=\sqrt{p+\epsilon}$ proves equality in the infimum. Consequently a unique feasible density maximizes work. The unique unit-charge minimax current is its square root divided by the maximum work $Q_*$, and the minimax ratio is $Q_*^{-2}$.

**A gap in the objective bounds the error in the waveform.** Let $J_*$ maximize work and $J$ be any feasible cap-normalized current. The interpolated current $S=\sqrt{(1-\theta)J_*^2+\theta J^2}$ is feasible for $0<\theta<1$. The difference between $S$ and the current average $A=(1-\theta)J_*+\theta J$ equals $\theta(1-\theta)(J_*-J)^2/(S+A)$ wherever the denominator is positive, and vanishes elsewhere. Since $S+A\le2$, integration and optimality give $\|J_*-J\|_2^2\le2(Q_*-Q)$ as $\theta\downarrow0$. In particular a unit-charge witness whose worst ratio is at most $U$ and a universal lower bound $L$ give

$$
\|J_*-I/\sqrt U\|_2\;\le\;\sqrt{2/\sqrt L-2/\sqrt U}.
$$

**Uniform time bins approximate the unrestricted optimum.** Write $R_*$ for the unrestricted ratio and $R_N$ for the optimum over $N$ equal constant-current stages. For any $L\ge\log 2$, let $h=1/N$. Then

$$
1\;\le\; \frac{R_N}{R_*}\;\le\;
\max\left\{\left(\frac{\sinh(Lh/2)}{Lh/2}\right)^2,\; (1+c/L)^2\right\}.
$$

Replace an arbitrary unit-charge current by its mean on each stage. At a stage endpoint, write $w=e^{-\lambda(t-s)}$ and apply Cauchy--Schwarz on each contributing bin: $\int w I^2\ge (\int I)^2/(\int 1/w)$. The ratio between the staircase's heat on this bin and the resulting lower bound is at most $(\int w)(\int 1/w)/h^2=(\sinh(\lambda h/2)/(\lambda h/2))^2$. Add the bounds over bins. Within a stage a constant input approaches its thermal equilibrium monotonically, so the staircase reaches its peak at a stage endpoint. For $\lambda>L$, its essential current bound $\sqrt{R_*}$ for an averaged optimal schedule gives temperature at most $R_*/\lambda$; divide by $H(\lambda)$. Taking $L=h^{-2/3}$ gives $R_N/R_*=1+O(N^{-2/3})$. This is an a priori bound. Direct primal/dual certificates can be much sharper.

**The constant-current comparator.** Its ratio is $2(\cosh\lambda-1)/\lambda^2$ up to $\log2$, and $(1-e^{-\lambda})(1+c/\lambda)^2$ thereafter. The former increases by its power series. Above $\log2$ the derivative has sign opposite to $g(\lambda)=2c(e^\lambda-1)-\lambda(\lambda+c)$. The second derivative of $g$ has one zero. Also $g(0)=0$, $g'(0)>0$, $g(\log2)<0$, and $g(\lambda)\to\infty$. Rolle's theorem gives exactly one zero above $\log2$. An interval replay in constant.py locates it at 2.565562540866, giving peak ratio 1.15714916755188.

## Precedents

Bansal, Kimbrel and Pruhs defined cooling-oblivious competitiveness for speed scaling and proved guarantees for general workloads, including multiple release times and deadlines. The single fixed workload used here removes job-arrival uncertainty and uses power proportional to the square of speed. [Speed scaling to manage energy and temperature, JACM 2007](https://research.tue.nl/en/publications/speed-scaling-to-manage-energy-and-temperature/)

Atkins, Aupy, Cole and Pruhs gave optimal batched-job schedules for known cooling. Their exponential work-rate and constant-tail construction specializes to the comparator $H$ above. The published guarantee for the YDS schedule on arbitrary sets of jobs addresses a larger family of instances. [Speed scaling to manage temperature, 2011, section 2 and lemma 4](https://people.bordeaux.inria.fr/gaupy/ressources/pub/confs/tapas11.pdf)
