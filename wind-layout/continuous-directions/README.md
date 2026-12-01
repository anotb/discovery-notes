# A wind-farm layout that improves modeled production at every bearing

For all **real wind directions from 0° through 360°**, this 81-turbine layout produces at least **7.18 MWh/year more** than the original DEBO layout in the IEA Wind Task 37 Case Study 4 model. An exact point check at **266.204638°** gives a gain below **7.185905 MWh/year**. Thus the infimum of the gain over bearings lies between those numbers. The result also holds if any probability distribution over wind direction is used, including a distribution concentrated at one bearing. Wind speeds must follow the conditional distributions specified below. [Coordinates](coordinates.json) · [Coverage receipt](summary.json) · [Point checks](controls.json)

With the 360 frequencies and speed laws in the original benchmark, the published evaluator gives **2,913,255.0291 MWh/year** for this layout and **2,913,220.6042 MWh/year** for DEBO, a gain of **34.4249 MWh/year**. DEBO had the highest modeled production among eight algorithms in the published comparison. The candidate preserves the 30, 10, 15, 13 and 13 turbines in the five parcels. The closest pair is 409.364 m apart against a 396 m limit. The nearest hub lies about 0.015 m inside its parcel. These numbers describe benchmark geometry and modeled energy. Field production and construction tolerances require other evidence. [Original-evaluator and geometry check](benchmark.json) · [Primary study](https://doi.org/10.5194/wes-8-865-2023)

## Which wind distributions are covered?

At bearing $k+f$ degrees, with integer $k$ and $0\le f\le1$, use weights $1-f$ and $f$ for the wind-speed distributions at $k$ and $k+1$. The last sector interpolates toward 0°. This continuous interpolation is an extension of the published integer grid. Each conditional gain is the hypothetical annual energy difference if that bearing occurred for the full 8,760 hours. Integrating it against the annual wind-direction distribution gives the expected gain for that distribution.

The verifier proves the lower bound using **each adjacent speed law separately** at every point of the closed sector. Consequently the result also covers other convex mixtures of those two laws, including discontinuously changing mixture weights. Archived speed-row sums differ from one by at most $5\times10^{-10}$. The summary checks the lower bound after the worst possible row normalization. For the specified linear mixture, the direct upper witness applies to both unnormalized and normalized conventions. Wind-speed distributions outside these restrictions have not been established to preserve the gain. [Archived wind rose](inputs/iea37-windrose-cs4.yaml)

## Why a fine grid was insufficient

- An earlier layout beat DEBO at the 360 benchmark bearings and all 3,600 tenths of a degree. It loses **0.2563 MWh/year at 157.96°** and **0.6510 MWh/year at 157.97°**. The independent Arb routine recomputes both signs from the old coordinates. [Earlier coordinates](inputs/earlier-coordinates.json) · [Independent controls](controls.py)
- For the new layout a sweep over 360,000 bearings in steps of 0.001° gave a smallest sampled gain of about **7.1983 MWh/year**. Direct interval arithmetic at 266.204638° puts the linear-mixture gain in **[7.185903935, 7.185903936] MWh/year** using the archived rows. In this neighborhood DEBO turbine 60 crosses the rated threshold of 11 m/s for the 13.07 m/s speed bin. The sweep missed the bottom of that corner in the power curve. [Controls and threshold crossing](controls.json)

A separate reviewer checked the angular-cover argument and used a second, all-Arb algorithm on the critical interval around 266.20464° and on the earlier layout's negative controls. [Independent review and replay](independent/README.md)

## Reproduce the full proof

From this directory run the following command. The verifier requires Python 3.12 or newer, the packages declared in `replay.py`, and a C++17 compiler. It discovers MSVC x64 Build Tools on Windows, uses a C++ compiler supporting OpenMP on Linux, and runs the C++ loop serially on macOS. The delivered run used MSVC on x64 Windows, at most four CPU threads. The driver regenerates all interval inputs in temporary storage, checks geometry, recomputes the independent point controls and requires the complete closed-circle proof to pass. It verifies the shipped ledger and leaves the files in this directory unchanged. A partial angular cover or any unverified leaf fails the command. [Replay driver](replay.py)

```sh
uv run --python 3.12 replay.py
```

The default proof uses only the bundled numerical inputs once the declared dependencies are installed. For an optional check against the published Python scorer, choose either a local copy or a temporary download. Both commands verify the upstream file hash before executing it and print the annual comparison. [Scorer wrapper](benchmark.py)

```sh
uv run --python 3.12 benchmark.py --original-model /path/to/provided_model.py
uv run --python 3.12 benchmark.py --fetch-original
```

The inputs are the frozen candidate, the archived DEBO coordinates, the turbine specification, five site polygons and the published 360 × 20 wind rose. The generator checks hashes on the original decimal inputs. The numerical reference uses the archived Python implementation pinned separately by its normalized-text SHA-256. The proof uses the mathematical Gaussian-wake and turbine-power formulas from that implementation. [Input generator](prepare.py) · [Archived project revision](https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop/tree/41d7290b8cc9bf3d90b25d844312f4790037806d) · [Original evaluator](https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop/blob/41d7290b8cc9bf3d90b25d844312f4790037806d/src/physics-models/provided_model.py)

## Interval proof

**Pairing the layouts.** Index corresponding turbines and let the coordinates move along the straight segment from the DEBO layout to the candidate, with parameter $t\in[0,1]$. This is a mathematical device for bounding the difference of two nearby wake fields. At any bearing let $u$ and $v$ be the downwind and crosswind projections of a pair's displacement, and write $k=0.0324555$, $\sigma=198/\sqrt8+k|u|$, $h=\sqrt{1-4356/\sigma^2}$ and $A=(4356/\sigma^2)/(1+h)$. The squared wake sent to the downstream turbine is $w=A^2\exp[-(v/\sigma)^2]$. At strictly zero downwind projection the source code sends no wake to either turbine. [Interval implementation](verify.cpp)

**Fixed orientation.** If the interval for $u$ excludes zero over the entire angular cell and coordinate segment, put $z=v/\sigma$. For fixed bearing the fractional derivative of the wake amplitude $\sqrt w$ is

$$ B=\frac{[z^2-(1+h)/h]k\,\partial_t |u|-z\,\partial_t v}{\sigma}. $$

Then $\partial_t w=2wB$. The checker accumulates a bound on the change in each turbine's sum of squared wakes $S$ by integrating this derivative over the unit coordinate segment. It also bounds the squared norm of the vector of individual wake-amplitude changes by summing interval upper bounds on $wB^2$. For the total loss $L=\sqrt S$, the reverse triangle inequality on that vector bounds $|L_1-L_0|$ even at zero total wake. When its denominator is strictly positive, the identity $L_1-L_0=(S_1-S_0)/(L_1+L_0)$ gives a second enclosure. The verifier intersects both.

**Changing orientation.** When $u$ can cross zero, either turbine can receive anything in $[0,\sup w]$ for that pair. Hence the endpoint difference in squared wake is between $-\sup w$ and $\sup w$ and the squared amplitude difference is at most $\sup w$. These are bounds on endpoint values and include the exactly tied, zero-wake state. They hold even at the jump. Two separate direct Arb controls set turbines 39 and 10 exactly crosswind in the candidate and in DEBO using unnormalized rational direction vectors. [Exact tie controls](controls.json)

**The power curve.** Every freestream bin is at most 24.25 m/s and wakes only reduce its speed, so cut-out at 25 m/s is unreachable. The remaining normalized power function is $\operatorname{clip}((V-4)/7,0,1)^3$. Its exact monotonicity and the full range of its one-sided derivatives across cut-in and rated speed bound every secant. For each turbine the checker applies those slopes to the loss change, sums against each of the two nonnegative rows and scales by 87,600 MWh/year. On difficult cells it also encloses both endpoint layouts directly, applies the clipped cubic first, and intersects independently valid change bounds. [Turbine specification](inputs/iea37-10mw.yaml)

**Exhaustiveness.** The 360 closed one-degree ranges are bisected until both conditional gains clear the target. Every successful split produces both children with their common endpoint included. Subdivision endpoints are binary rationals represented exactly. For the frozen inputs 330,944 tested cells produced 165,652 accepted leaves with maximum depth 25 and zero exceptions. The receipt requires every original sector exactly once, a full binary-tree test count of $2L-1$ for $L$ leaves per sector, finite signed bounds, zero unresolved width and zero failures. [Per-sector ledger](final-sectors.txt) · [Ledger checker](summary.py)

## Arithmetic assumptions and truncations

- The native verifier assumes binary64 operations rounded to nearest with correctly rounded addition, subtraction, multiplication, division and square root. The build disables fast math and floating-point contraction. It checks the binary64 format and rounding mode. Model constants, coordinate differences, the half-degree sine/cosine table, and the exponential table come from 128-bit Arb and exact rational inputs. The generator expands them to containing binary64 endpoints, verifies containment in Arb and writes the bit patterns as integers.
- Each ordinary interval arithmetic operation expands both rounded endpoints by $10^{-15}|x|+10^{-299}$, allowing several binary64 ulps and absolute room around zero. Angular trigonometry rotates a tabulated half-degree direction. The midpoint offset is at most 0.5°. The sine and cosine Taylor expansions have degrees seven and six, respectively. The verifier adds $10^{-19}$ for truncation, then allows the angular radius in radians using $|\sin'|,|\cos'|\le1$.
- For $0\le x<80$, the exponential uses an Arb enclosure of $\exp(-n/2)$, where $n=\lfloor2x\rfloor$, and degree-16 Taylor evaluation for $r=x-n/2\in[0,1/2]$. The binary subtraction giving $r$ is exact. The Taylor remainder is at most $(1/2)^{17}/17!$. Each Horner step takes a division, a multiplication and a subtraction; the exact intermediate polynomials lie in $[1/2,1]$. With binary64 unit roundoff $2^{-53}$ the total absolute evaluation error is less than $4\times10^{-14}$, the allowance added before interval multiplication. For $x\ge80$, the code uses $[0,\exp(-80)]$.
- A pair is omitted from the inner loop only if interval arithmetic proves $|v|>10\sigma$ across the whole sector and layout segment. Each such squared wake is below $e^{-100}$. Each turbine has at most 80 partners. The verifier starts the endpoint squared-wake and squared-amplitude-change upper bounds at $10^{-39}$ and the signed change at $[-10^{-39},10^{-39}]$, covering all omitted contributions. [Source and assertions](verify.cpp)
