# Independent review of the continuous-bearing bound

For the fixed candidate and DEBO coordinates, the primary interval proof gives **more than 7.18 MWh per conditional year of improvement at every bearing**, using the stated Gaussian wake model and interpolation of neighboring conditional speed laws. This audit checked the full-tree argument and independently enclosed the difficult bearing intervals with a second algorithm. The second algorithm directly covers the subarcs listed below. Global coverage uses the primary C++ interval kernel. [Primary proof and input data](../)

### Direct Arb controls

The second algorithm reads the pinned decimal inputs as exact rationals. At each angular interval it encloses the sine, cosine, square root and exponential with FLINT/Arb. It evaluates all 3,240 unordered turbine pairs separately for each layout, computes all 20 power bins, subtracts the results, interpolates the speed weights and normalizes their mass. An undecidable upwind comparison admits both assignments as interval alternatives. There is no edge pruning, interpolation in layout space, bespoke exponential approximation or sampled angular evidence in these enclosures.

| Closed bearing interval | Independently certified gain | Direct interval leaves |
| --- | ---: | ---: |
| $[266.20^\circ,266.21^\circ]$ | $>7.0000027194$ MWh | 3,043 |
| $[266.20462^\circ,266.20466^\circ]$ | $>7.1800094842$ MWh | 711 |

These overlapping intervals cover the critical rated-power change near $266.20464^\circ$. The coverage checker uses 112-bit Arb arithmetic and a complete binary subdivision. The two runs took 122.4 and 27.4 seconds on one CPU thread. Five further control neighborhoods use 160-bit arithmetic. The old layout, SHA-256 beginning `2b7db095`, has strictly negative normalized improvements throughout $157.96^\circ\pm2^{-24}$ degrees and $157.97^\circ\pm2^{-24}$ degrees. The candidate, SHA-256 beginning `6ee01842`, exceeds 7 MWh in both. This control distinguishes dense integer-direction success from all-bearing success. [Recorded interval outputs](controls.json) · [Older coordinates](../inputs/earlier-coordinates.json)

### Full-tree argument

The model gives $\sigma=198/\sqrt 8+0.0324555|u|$, $q=4356/\sigma^2$, $h=\sqrt{1-q}$ and $A=q/(1+h)$. Here $u$ and $v$ are downwind and crosswind displacements. The squared wake amplitude is $W=A^2\exp[-(v/\sigma)^2]$. The upwind test is strict. At an exact tie the original model assigns zero to both turbines. The proof bounds this case even when a direction interval or a linear path between the layouts spans the tie. Since $q\le8/9$, divisions by $h$ in the derivative are regular.

For a pair whose orientation stays fixed across the layout path, differentiating its wake amplitude gives $\sqrt W f$, where

$$ f=\big(\big[(v/\sigma)^2-(1+h)/h\big]k\,d|u|-(v/\sigma)\,dv\big)/\sigma .$$

Thus its squared-loss change is bounded by integrating $2Wf$, and its squared **endpoint amplitude change** is at most the supremum of $Wf^2$ on the path. For an ambiguous orientation, both endpoint amplitudes are in $[0,\sqrt{W_{\max}}]$ at each receiver. Their squared changes are bounded by $W_{\max}$, even if the assignment jumps. The inequality $|\|a_1\|_2-\|a_0\|_2|\le\|a_1-a_0\|_2$ then bounds the total loss difference. The complementary bound uses $(S_1-S_0)/(\sqrt{S_1}+\sqrt{S_0})$ wherever the denominator is positive. Neither endpoint argument requires differentiability at an upwind switch.

The normalized power curve is the cube of the interval-clipped fraction $(v_{\rm eff}-4)/7$. It is continuous at cut-in and rated speed. A slope interval spanning either threshold includes zero and the full possible cubic slope. All 20 freestream speeds are below cut-out and wakes can only decrease them. These properties validate the mean-value enclosure even across the rated-power kink.

Pairs pruned over a complete one-degree sector satisfy $|v|/\sigma>10$ for every relevant bearing and intermediate layout. Each squared wake is below $e^{-100}$. At most 80 such pairs reach any turbine, so their combined squared loss, absolute endpoint change in squared loss, and squared norm of endpoint amplitude changes are each below $80 e^{-100}<2.98\times10^{-42}$. The kernel's $10^{-39}$ tail allowance encloses all three.

### Rounding and scope

The primary kernel requires IEEE binary64 round-to-nearest, correctly rounded basic operations and square root, strict evaluation order and finite intermediates. The audited Windows build uses `/fp:strict` and an x86-64 hardware square-root instruction. The ordinary interval primitives expand each rounded endpoint $z$ by $10^{-15}|z|+10^{-299}$. With unit roundoff $2^{-53}$ this exceeds both the rounded operation's possible inward error and error from forming and applying the expansion. The absolute part dominates loss at the subnormal boundary. This relies on the stated arithmetic environment.

The production tree's sector subdivisions have exact binary midpoints. Arb encloses the dominant trigonometric and exponential table values before their endpoints are serialized as exact binary64 bit patterns. The sine/cosine rotation has $|d|<0.009$ radians. Its sine and cosine truncation remainders are below $1.07\times10^{-24}$ and $1.07\times10^{-21}$ respectively, covered by $10^{-19}$ plus ordinary interval arithmetic. For $\exp(-r)$ with $0\le r\le1/2$, the degree-16 Taylor remainder is below $2.15\times10^{-20}$. The 16-step Horner evaluation has at most 48 rounded operations along a coefficient path, with absolute error bounded by $\gamma_{48}\exp(1/2)<8.79\times10^{-15}$, where $\gamma_n=nu/(1-nu)$ and $u=2^{-53}$. The $4\times10^{-14}$ allowance also covers endpoint rounding. At arguments greater than 80 the enclosure uses monotonicity. These are analytic error bounds.

We separately rebuilt the primary arithmetic kernel with MSVC, replayed all sectors using at most two cores, and reproduced all 360 numerical rows byte-for-byte after sorting. That run took 198.45 seconds. This full replay uses the primary algorithm; the independent Arb implementation covers the subarcs above. The sector file has 360 unique rows, 330,944 cell tests, 165,652 accepted leaves and maximum depth 25. Both neighboring speed laws are bounded for each leaf. The linear mixture is a convex combination, including the seam between 359 and 0 degrees. Raw conditional row masses lie between 0.9999999995 and 1.0000000005. Dividing each sector's raw lower bound by the larger adjacent mass gives a normalized global lower bound above **7.18000063 MWh**, with the minimizing certified sector at 266 degrees. The conclusion concerns this input, interpolation convention and ideal wake model; field performance requires physical evidence.

### Reproduce

From this directory, run

```sh
uv run --python 3.12 --script direct.py
uv run --python 3.12 --script cover.py 266.20 266.21 --target 7
uv run --python 3.12 --script cover.py 266.20462 266.20466 --target 7.18
```

To test native rejection, use `old_input.py NEW_INPUT_BITS OLD_OUTPUT_BITS` after generating the primary bit file. This checks all candidate pair rows before replacing them with the old layout. Run the primary executable as `verify OLD_OUTPUT_BITS 157 158 12 0`. The rebuilt checker returned status 2, with 221 unresolved leaves. This rejection alone is inconclusive about a true loss; the separate Arb controls prove the old layout loses there.
