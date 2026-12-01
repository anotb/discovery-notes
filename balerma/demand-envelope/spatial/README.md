# Same total water, different parts of the network

We asked for 25% more water in the Balerma benchmark, concentrating the increase in an area containing half the original demand. Imagine sweeping a straight line across the district until it has passed half the water use. Outlets on that side request 50% more. The junction that crosses the halfway mark takes a proportional increase. The test uses the archived map coordinates and orders ties by junction ID. It compares the two previously frozen designs near €2.5 million. [Original designs](../../) · [Protocol](protocol.txt)

The earlier design optimized for uniform demand growth had a worst shortfall of **3.09 L/s**. The design optimized for the Exeter resilience index had a worst shortfall of **31.47 L/s**. Some layouts of the extra demand favored the higher-index design, which met the entire request in 40 of the 610 distinct profiles. Across a full rotation, the growth design delivered more water over 298.31° and the higher-index design over 61.69°. Angular coverage is a geometric sensitivity measure. The experiment uses hypothetical demands. [Results](angular-summary.json)

The 442 demand-carrying junctions change their projected order only when two projections tie. Integer coordinates give **194,604 distinct tie directions**. Checking every such direction and one direction inside every intervening arc yields **610 demand profiles**, each requesting 1,379.86875 L/s. A second enumeration sorts tied coordinates by their one-sided directional derivatives and recovers the same 610 profiles.

We used pressure-dependent delivery with zero service at 0 m, full service at 20 m, and a square-root response between them. The reported shortfall uses this capped physical response evaluated at EPANET 2.2’s solved pressures. On 24 profiles per design, a fixed-point iteration around the older EPANET 2.0 demand-driven solver agreed to within 0.00035 L/s in total shortage. This is a cross-version check with shared pipe physics. [Independent results](independent-results.json) · [EPA pressure-dependent demand model](https://usepa.github.io/EPANET2.2/12_analysis_algorithms.html)

Run `replay.py`, `angular.py`, then `independent.py` in this directory. Each uses the environment below. The first checks the original sixteen directions. The second writes the full hydraulic output used by the third.

```sh
uv run --python 3.12 --with wntr==1.5.0 --with six==1.17.0 --with setuptools==75.8.2 python angular.py
```
