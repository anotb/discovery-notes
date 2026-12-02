# A pair of thermal modes changes the guarantee

The charging window is $0\le t\le1$. The deadline and charge are fixed, and each thermal model starts at ambient. A positive two-mode response to power $p=I^2$ has kernel $K(t)=a e^{-at}+k e^{-bt}$. With $a=16$, $b=1/4$ and $k=2$, the 1,024-stage single-mode schedule gives a peak at least **12.4566%** larger than a specified feasible 16-stage alternative. Even the unknown exact single-mode optimum gives a peak at least **11.7747%** larger. The upper bound for the single-mode problem is 10.3063%.

The two time constants differ by a factor of 64. For a window of ten minutes they are 37.5 seconds and 40 minutes. A second example uses time constants 75 seconds and 20 minutes, a factor of 16. Its lower bounds are **11.1615%** for the published schedule and **10.5640%** for the exact single-mode optimum. These are counterexamples for mathematical thermal networks. The numbers do not estimate a particular battery's temperature.

## A published silicon-carbide MOSFET model

Infineon's FF6MR12W2M1H_B70 datasheet gives four thermal resistances, 0.0248, 0.0489, 0.143 and 0.0353 K/W, and corresponding time constants of 1.04, 18.2, 189 and 1,250 ms. We used all four as published. For a pulse of duration D, the dimensionless rates are D/τ and the impulse-response gains are rD/τ. The test assumes conduction loss proportional to squared current, a fixed on-resistance and a fixed heatsink temperature. The mean current cancels from the ratios, so this calculation can be read in the small-signal, low-current limit. It concerns the junction-to-heatsink thermal model and contains no hardware temperature measurements. [Infineon datasheet, transient thermal impedance, page 12](https://www.infineon.com/assets/row/public/documents/24/49/infineon-ff6mr12w2m1h-b70-datasheet-en.pdf#page=12)

For a **10 ms pulse**, the single-mode schedule produces **11.37780% to 11.37871%** more peak temperature rise than the best waveform that knows this four-mode model. The single-mode bound is 10.3063%. The exact single-mode minimax waveform, whose shape is known only approximately, still produces between 10.7048% and 12.0513% more rise than this device-specific optimum. We screened several datasheets and durations. The [six durations tested on this module](mosfet.json) and their [16-stage comparators](mosfet.py) are included.

The [known-model certificate](mosfet_oracle.py) checks the 10 ms optimum against every nonnegative measurable unit-charge pulse. A feasible 512-stage current gives an upper bound on the optimum. The lower bound uses a probability distribution over 512 observation times. If its weights are $m_i$ and its times $t_i$, the peak for any profile is at least $\int W I^2$, where $W(s)=\sum_{t_i\ge s}m_i K(t_i-s)$. Cauchy--Schwarz then gives a peak of at least $1/\int(1/W)$. Between observation times, $W$ is a positive sum of exponentials. We bound the reciprocal integral from above using the tangent lower bounds on $\log W$. The optimal peak is between 0.04486848 and 0.04486886 K when the power at the mean current is one watt. The [integer currents and observation weights](mosfet-oracle.json) suffice for the replay.

## Finite rates

The comparison schedule has 16 equal stages. Its integer relative currents are in finite.py. Normalize them to mean one. For duration $h$ and constant $p$, a mode with rate $\lambda$ and gain $g$ updates as $X\gets e^{-\lambda h}X+g(1-e^{-\lambda h})p/\lambda$. The final-time sum for the published schedule lower-bounds its peak.

For the comparator, **any positive finite mixture of exponentials and any decreasing staircase reaches a peak at a stage boundary**. At the start of a plateau, the sign of a single mode's right derivative is the sign of
$$p(0)-\sum_{s\le t}e^{\lambda s}(p(s-)-p(s+)),$$
where the sum includes the drops after time zero. This expression is nonincreasing with rate. For elapsed time $z$ on that plateau, the derivative of the total output is a sum $\sum_j d_j e^{-\lambda_j z}$. The coefficients are positive on the low-rate side and negative on the high-rate side, when both signs occur. With $\lambda_0$ between those two groups, $e^{\lambda_0 z}\sum_j d_j e^{-\lambda_j z}$ is nondecreasing. The derivative can cross from negative to positive only, so checking both stage endpoints suffices.

## How the computed schedule bounds the unknown optimizer

Use the one-mode bounds $L=1.103059$, $U=1.103063$, and denote the normalized witness by $J=I_w/\sqrt U$. A single-mode feasible normalized waveform $J_*$ that maximizes charge satisfies
$$
\|J_*-J\|_2\le d=\sqrt{2/\sqrt L-2/\sqrt U}
$$
by the waveform stability inequality. Both currents lie in $[0,1]$. Write $S_w$ for the mixed-model output of $I_w$ at the deadline and $C$ for the peak of our mixed-model comparator. By Cauchy--Schwarz, the output of $J_*$ at the deadline is at least $S_w/U-2\|K\|_2d$. The optimum unit-charge single-mode schedule has power at least $LJ_*^2$, giving the stated ratio lower bound $L(S_w/U-2\|K\|_2d)/C$.

The larger family's minimax value also increases. Suppose a unit-charge current has ratio $r$ across all single modes and the given pair, and put $J'=I/\sqrt r$. Its pair output at the deadline is at most $C$, so $\|J-J'\|_2\ge G=(S_w/U-C)/(2\|K\|_2)>0$. The midpoint current $\sqrt{(J^2+J'^2)/2}$ is feasible for every single mode. Pointwise it exceeds $(J+J')/2$ by at least $(J-J')^2/8$, since both currents are bounded by one. Its charge is bounded above by $1/\sqrt L$, which gives
$$
r\ge\big(2/\sqrt L-1/\sqrt U-G^2/4\big)^{-2}
$$
when the parenthesis is positive. For rates 16 and 1/4 this exceeds **1.1030749**, strictly above the scalar upper bound. The two-mode optimal value itself is not needed. For the norm use $\|K\|_2^2=\sum_{i,j}g_i g_j(1-e^{-(\lambda_i+\lambda_j)})/(\lambda_i+\lambda_j)$.

## An exactly solvable limiting pair

The normalized fast mode tends to instantaneous power. A lossless slow mode accumulates energy. Their combined output is $S=p+k\int_0^t p$. Cap the output at one, set $y=1-k\int_0^t p$ and use the fraction $u=p/y$ of the remaining power allowance. Feasibility gives $0\le u\le1$ and $y'=-kuy$. The maximum remaining charge for time $s$ and state $y$ is $\sqrt y F(s)$, where
$$F'(s)=\max_{0\le u\le1}\{\sqrt u-\tfrac12 k F(s)u\},\quad F(0)=0.$$
Indeed, for any control the derivative of obtained charge plus $\sqrt y F(1-t)$ is nonpositive, and choosing the maximizing control gives equality throughout. Solving for $F(1)$ gives
$$
F(1)=\begin{cases}2(1-e^{-k/2})/k,&k\le 2\log2,\\
\sqrt{1+k-2\log2}/k,&k\ge 2\log2.\end{cases}
$$
The unit-charge minimum peak is $1/F(1)^2$. For the unit-cap schedule let $t_0=\max(0,1-2\log2/k)$ and $p_0=1/(1+kt_0)$. Its input power is $p_0$ through $t_0$, followed by $p_0e^{-k(t-t_0)}$. Divide the current by $F(1)$ to deliver unit charge.

At $k=1.44$ the 1,024-stage scalar witness already exceeds this exact optimum by 15.7341% at its deadline. For the ordinary rates $a=1000$, $b=0.001$, the same comparator proves excess above 15.5541%. In fact $a T_a\le p+kp_0/a$ by integration by parts and the comparator's bound $|p'|\le kp_0$. Also $kT_b\le k\int_0^t p$. Thus the comparator's peak is at most $(1+kp_0/a)/F(1)^2$ after charge normalization.

In applied models, multiple thermal states and spatially distinct temperatures are established considerations. For example, Perez et al. (2017) used a coupled electrochemical and thermal model for minimum-time charging. The examples here concern fixed-time worst-case ratios with quadratic heat generation and positive exponential modes. [Perez et al., Optimal charging of Li-ion batteries via a single particle model with electrolyte and thermal dynamics](https://ecal.studentorg.berkeley.edu/pubs/SPMeT-OptChg.pdf)
