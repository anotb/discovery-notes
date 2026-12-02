# The price of an unknown cooling time

Suppose you have a fixed time to deliver a fixed amount of charge. Resistive heating grows with current squared, and the temperature relaxes exponentially toward ambient. If you have to pick the current before you know the cooling time, how close can you get to a controller that knows it?

For a single cooling time, the smallest possible worst-case increase in peak temperature rise is **between 10.305935% and 10.306275%**. The lower bound covers every nonnegative waveform delivering the required charge. The upper bound comes from an explicit schedule with 1,024 equal time steps. A smooth curve you can write in one line comes within **0.070 percentage points** of optimal.

![Left: constant current, a one-switch schedule, and a near-optimal taper delivering equal charge. Right: their excess peak temperature at each cooling rate relative to an informed controller.](cooling.png)

| Current schedule | Worst excess peak rise over the controller that knows the cooling time |
| --- | ---: |
| Constant current | 15.714917% |
| Best choice of two levels and one switch, with any switch time | 12.158% to 12.161% |
| Four equal stages at 1.041, 1.021, 0.991 and 0.947 times average current | Below 10.974% |
| Smooth taper $I(t)=1.05-0.04t-0.09t^2$ | Below 10.376% |
| [1,024-stage schedule](upper/witness1024.json) | Below 10.306275% |

Time runs from zero to one. Current is given as a multiple of its required average. The smooth taper begins 5% above average and ends 8% below. Its integral is exactly one.

## The comparison

At cooling rate $\lambda$, the temperature rise for current $I$ is

$$
T_\lambda(t)=\int_0^t e^{-\lambda(t-s)} I(s)^2\,ds.
$$

Both controllers start at ambient, deliver unit charge by time one and may prescribe any nonnegative measurable current. The fixed schedule receives no temperature feedback. Each rate is compared to the minimum peak $H(\lambda)$ achievable by a controller that knows that rate. The objective is the largest ratio $T_\lambda(t)/H(\lambda)$ over rates and times. A different deadline or average current changes the units and leaves the ratio unchanged. These results assume constant resistance and a single thermal relaxation time. They concern a model of heat transfer. A previous experiment compares related models with [measured battery-can temperatures](../battery-fast-charge/temperature/).

Bansal, Kimbrel and Pruhs studied scheduling with unknown cooling. Atkins, Aupy, Cole and Pruhs derived schedules for known cooling with batched workloads. For this single deadline and quadratic heating, their informed schedule starts with an exponentially decreasing current and, when cooling is fast enough, finishes at a constant rate. The question here is the sharp penalty when a single schedule must serve every cooling rate. [Bansal et al., JACM (2007)](https://research.tue.nl/en/publications/speed-scaling-to-manage-energy-and-temperature/) · [Atkins et al., *Speed Scaling to Manage Temperature*, §2 (2011)](https://people.bordeaux.inria.fr/gaupy/ressources/pub/confs/tapas11.pdf)

## How to bound every waveform

For known cooling, $H(0)=1$. For $0<\lambda\le\log 2$ it is $\lambda/(e^\lambda-1)$, and for faster cooling it is $\lambda/(\lambda+1-\log 2)^2$. The first branch follows from Cauchy–Schwarz at the deadline. Equivalently, put a cap of one on temperature and maximize charge. On the second branch, the optimal current is $\sqrt\lambda e^{\lambda(s-t)}$ until $s=\log(2)/\lambda$, then $\sqrt\lambda$ through the deadline. Its heat reaches the cap at $s$ and stays there. A time distribution supported on that plateau certifies optimality: use a final mass $1/(2\sqrt\lambda)$ and density $\sqrt\lambda/2$ over the plateau. Their backwards exponential average is the tangent slope $1/(2I(t))$ of the charge as a function of squared current. Integrating the tangent bound proves no admissible current carries more charge.

For the unknown rate, take a weighted average of the normalized temperatures at different times and rates. Its value cannot exceed their maximum. The average can also be written as $\int_0^1 W(s)I(s)^2\,ds$ for a positive kernel $W$. If the weights sum to one, Cauchy–Schwarz bounds the peak ratio below by $1/\int_0^1 W(s)^{-1}ds$, since $\int_0^1 I(s)ds=1$. Our witness mixes 256 time intervals and one final observation. Six initial intervals use the fast-cooling limit, which bounds local squared current almost everywhere. Two implementations enclose the reciprocal integral using different local bounds on $W$. [Witness](lower/witness.json) · [Curvature calculation](lower/verify_lower.py) · [Independent tangent calculation](audit/dual.py)

For the upper bound, we chose one current per time step on a trial grid, then checked the resulting rational schedule for **every** cooling rate and time. Between switches the temperature moves monotonically toward its local equilibrium. The two checkers bound the response between sampled rates by different interpolation inequalities. The two-level calculation also ranges over every possible switch time and both current levels. [Upper construction](upper/) · [Independent upper check](audit/independent.py) · [One-switch proof](two_levels.py) · [Uniqueness and approximation results](theory.md)

## When heat escapes on several timescales

Infineon publishes a four-mode thermal impedance for a silicon-carbide power module. On its **10 ms** conduction pulse model, the 1,024-stage single-mode schedule produces **11.3778% to 11.3788%** more peak junction-temperature rise than the best current that knows the network. We used the four datasheet coefficients, fixed on-resistance, fixed charge and a cold start. No hardware pulse was applied. [Module calculation and coefficients](mixture/) · [Infineon datasheet, page 12](https://www.infineon.com/assets/row/public/documents/24/49/infineon-ff6mr12w2m1h-b70-datasheet-en.pdf#page=12)

If the cooling response can be **any positive mixture** of exponential modes, every fixed waveform incurs at least **11.2091%** excess in some finite network. Four equal stages at **1.086, 1.042, 0.989 and 0.883** times the required mean keep the worst-case excess below **23.4222%** across that entire class. Constant current exceeds **24.4094%** on one finite network. This settles which of those two policies has the better worst case. The best possible value for arbitrary mixtures remains between the lower and upper bounds. [Four-stage guarantee](mixture/four-stages/) · [Lower bound](mixture/math.md) · [Independent spectral calculation](audit/mixture/universal_four.py)

For constant current specifically, the exact worst-case excess is **24.41130418%**. A two-rate network approaches it, and no positive spectrum can exceed it. [Sharp bound and extremal network](constant-current/)

## Replay

From this directory, with Python 3, install `python-flint==0.9.0` and `mpmath==1.3.0`. The first two commands also run with the standard library alone.

```sh
python upper/certify.py
python upper/examples.py
python lower/verify_lower.py
python audit/dual.py
python audit/independent.py
python two_levels.py
python constant.py
python mixture/finite.py
python mixture/mosfet_oracle.py
python mixture/verify_mixture.py
python audit/mixture/finite_dual.py mixture/witness.json
```

With NumPy and Matplotlib installed, `python plot.py` rebuilds the figure.
