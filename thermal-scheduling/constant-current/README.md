# How much cooler could a shaped current be?

For a given charge and deadline, compare two currents on the same device. One stays constant. The other knows the complete cooling response and can vary arbitrarily. If heating is proportional to current squared and the device starts at ambient, **constant current raises the peak temperature by at most 24.41130418% above the best achievable peak** across all positive mixtures of exponential cooling modes. This is sharp. Equivalently, shaping the current can save up to **19.62145% of the constant-current peak**. The percentages use different denominators.

Two finite cooling rates approach the limit as one becomes very fast and the other very slow. In the limit the temperature rise is proportional to instantaneous heating plus accumulated heat. The optimal current there decreases exponentially, holding the temperature rise constant. The result concerns a collocated linear thermal response, constant electrical resistance, a fixed charge and unrestricted current. A physical current cap or feedback-dependent resistance changes the optimization.

## Why adding modes cannot raise the worst case

For any finite positive cooling spectrum, a current waveform minimizing the peak can be chosen nonincreasing. The proof uses the dual time distribution of the active temperature constraints. On intervals below the peak the optimized current decreases. At the peak, the derivative identity for the mixture rules out a subsequent increase.

At each cooling rate, compare the amount of past heat still present to two idealized responses: immediate temperature tracking and heat accumulation with no loss. An appropriately chosen time weighting makes the finite-rate average dominate a mixture of these endpoints on every prefix of the time interval. Because the optimal current decreases, that comparison bounds its total charge. A one-variable maximization then gives the exact worst case. The proof passes from finite sums to continuous spectra by approximation. [Derivation](proof.md)

If $k$ is the unique positive solution of $e^{k/2}=k+2/(k+2)$, the sharp factor is

$$
(1+k)\left[\frac{2(1-e^{-k/2})}{k}\right]^2
=1.24411304180419\ldots
$$

The [decimal enclosure](sharp_constant.py) needs only Python's standard library. An [independent interval calculation](independent/endpoint.py) checks the scalar identity, the dual normalization and an example with strictly finite rates. The argument also gives the sharp constant for heat proportional to $|I|^p$ for every $p>1$. [General power law](general_power.md)

## If the specified load is heat energy

There is a different answer when the input itself is power and the task is to deposit a fixed **energy** by the deadline. The sharp factor for constant power is **1.29842560753**, and a single exponential cooling kernel suffices to approach it. Let $L$ be the positive root of $e^L=1+L+L^2$. The factor is $(1+1/L)(1-e^{-L})$.

This follows from the $p>1$ theorem. For any nonnegative power profile $h$ with integral one, use current proportional to $h^{1/p}$. The power-law theorem bounds the constant-input peak divided by the peak for $h$, multiplied by $(\int h^{1/p})^p$. As $p$ decreases to one this multiplier tends to one by dominated convergence ($h^{1/p}\le1+h$). The unique positive roots in the power-law formula converge to $L$: bracket $L$ between two positive points with opposite signs of $e^k-1-k-k^2$ and use continuity in $p$. For sharpness, take the kernel $e^{-Lt}$ and a short initial pulse of unit energy followed by the power needed to maintain its attained temperature. The initial temperature tends to one and total delivered energy tends to $1+L$. Normalizing the input yields the stated ratio.

A second derivation bounds the product of a relaxation kernel’s integrated response and that of its convolution inverse. It includes a computer-assisted proof and the equivalent bound for linear viscoelastic creep and stress relaxation. [Independent derivation and references](energy/) · [Interval certificate](energy/exact.py)

The earlier [unknown-cooling problem](../) asks how well one *chosen* waveform does when the device characteristics are unknown. That problem has a 10.306% sharp penalty for a single unknown cooling rate, and a wider interval when several rates can occur together. The exact 24.4113% result here concerns the familiar constant-current policy.
