# An unavoidable wake loss on the 81-turbine Borssele benchmark

Every legal arrangement of the 81 turbines in IEA Wind Task 37 Case Study 4 loses **at least 50,966 MWh a year** to wakes under the benchmark model. At least 42 turbines each see a wind-speed deficit of 12% or more at seven consecutive one-degree wind bearings. The seven bearings can differ from one turbine to the next.

The result covers continuous positions, every allocation across the five Borssele parcels and the published 396 m minimum spacing. The calculations use the original Gaussian wake law, 360 wind directions and 20 speed bins. They describe the reference model and wind rose. [Original evaluator and data](https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop/tree/41d7290b8cc9bf3d90b25d844312f4790037806d) · [Thomas et al., 2023](https://doi.org/10.5194/wes-8-865-2023)

| Annual modeled energy | MWh |
| --- | ---: |
| No wakes | 3,446,535.44 |
| Certified upper bound for any layout, rounded up | 3,395,569 |
| Feasible layout in this repository | 2,915,071.67 |
| DEBO, best of eight methods in Thomas et al. | 2,913,220.60 |

The certificate accounts for at least 9.55% of the wake loss in DEBO. The upper bound is still 16.48% above the feasible layout here. The global optimum remains open. The earlier layout experiments compared individual designs with DEBO. Other mathematical programming work has given optimality guarantees for selected sites or approximations to the wake law. Quan and Kim, for example, allow continuous positions and use piecewise-linear approximations. [Layout and benchmark comparison](../) · [Quan and Kim, unrestricted layout optimization](https://esol.ise.illinois.edu/static2/pdf/JMD_Quan_2016.pdf)

## How much wind can reach the back of a row?

Take a wind-aligned rectangle of crosswind height $h<396$ and downwind length $L$. Any turbines inside are strictly ordered along the wind axis. Centers on the same crosswind plane would be less than 396 m apart. For each upstream pair in the rectangle the downwind separation lies between $\sqrt{396^2-h^2}$ and $L$, and the lateral offset has magnitude at most $h$.

The reference model gives a velocity deficit $A(x)\exp[-y^2/(2\sigma(x)^2)]$, where $\sigma(x)=198/\sqrt8+0.0324555x$ and $A(x)=1-\sqrt{1-(66/\sigma(x))^2}$. Over each 25 m downwind interval we lower-bound the amplitude with the largest separation and lower-bound the exponential with the smallest separation and maximum lateral offset. This gives a conservative pair deficit $w$. The model adds upstream deficits in quadrature, so turbine $k$ in the rectangle's downwind order has deficit at least $w\sqrt{k-1}$. At most $\lceil(t/w)^2\rceil$ turbines can have a deficit strictly less than $t$. A rectangle too short for two turbines holds at most one.

For each of 100 thresholds the program covers the allowed polygons with such rectangles. It sums their weak-turbine capacities and finds the tightest cover among the strip heights, groups of projected parcels and longitudinal subdivisions considered. The search is over covers. Turbines may sit anywhere inside the polygons. Intersections are rounded outward and overlapping covers can only overcount the weak turbines.

For every official direction this gives 81 lower bounds on the ordered turbine deficits. Reversing the wind reverses the order inside a rectangle and preserves the capacity argument. We apply the resulting vector to each direction's own frequency and speed distribution. All wind speeds have support below cut-out, where the benchmark power curve is monotone. The strip calculation alone guarantees a loss of 41,662.77 MWh/year. [Strip verifier](cover.py) · [Certified ranks](strip-ranks.json)

## The larger losses behind a nearby turbine

Suppose a turbine's closest neighbor is farther than $R$. All turbines with that property lie more than $R$ from each other. Oler's planar packing inequality bounds how many can fit in a convex region of area $A$ and perimeter $P$ by $2A/(\sqrt3 R^2)+P/(2R)+1$. We compute the convex hulls of all nonempty subsets of parcels and take the smallest sum over partitions. For $R=1,500$ m this leaves at least 42 turbines with a neighbor within range. [Packing inequality and proof](https://doi.org/10.4153/CMB-1969-096-7)

For a fixed offset angle from the neighbor's wake centerline, the single-wake deficit decreases with separation. The amplitude decreases and lateral offset divided by wake width increases. We place the unknown centerline within half a degree of a tabulated bearing, bound its contributions at each of the next 30 bearings either side, and take the minimum over all 360 possible center bearings. At 1,500 m the central seven bins each retain a deficit above 12%. The same argument gives an energy bound for every distance checked.

To add the two calculations, let $c$ be the largest of the 81 strip rank bounds in a direction. The strip proof lower-bounds losses even after every actual deficit is clipped to $c$. The neighbor calculation counts only power lost **above** $c$, using the same speed bins. We group receivers by their certified distance bounds and count each receiver once. Rounding the hours, power and wake estimates outward gives another 8,489.811 MWh/year. Together the two pieces guarantee an annual loss above 50,152.58 MWh, or 1.45515% of no-wake energy. [Neighbor verifier](neighbors.py) · [Distance and energy details](wake-loss.json)

A second implementation reconstructed the covering from the original polygons and checked all 14,580 rank bounds. Finer distance and angular intervals raised its guarantee to **50,966.545 MWh/year**, or **1.47877% of no-wake energy**. This is the bound in the table. [Independent computation](independent/) · [Exact rational result](independent/neighbors.json)

## Replay

From this directory, with Python 3.12:

```sh
python -m pip install numpy numba pyyaml python-flint
python cover.py
python neighbors.py
```

The scripts read the hash-pinned IEA inputs already in the neighboring benchmark folder. Both support `--inputs` for a different copy. The strip checker reproduces all 14,580 stored ranks. The angular and geometry calculations use Arb enclosures, integer arithmetic and explicit outward rounding. [Original input files](../continuous-directions/inputs/) · [Independent reconstruction and controls](independent/)

Rahil Banthia
