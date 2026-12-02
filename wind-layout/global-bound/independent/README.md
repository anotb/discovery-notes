# Independent check of the CS4 energy ceiling

Even with arbitrary placement of all 81 turbine centers inside the five permitted polygons, the reference wind-farm model loses at least **50,966 MWh/year** to wakes. The wake-free reference gives 3,446,535.440 MWh/year. The computed upper bound on feasible annual generation is 3,395,568.895 MWh/year, rounded up. The best of the eight layout methods in Thomas et al. gave a 15.48% wake loss. This certificate gives a lower limit of 1.4787%. [Benchmark and results](https://wes.copernicus.org/articles/8/865/2023/)

The verifier reads the published boundary, wind-speed and turbine specifications by their SHA-256 hashes. For each wind bearing it rotates the parcel vertices and encloses them to one millimetre along each axis. A straight edge is within one millimetre of its rounded counterpart at the same interpolation fraction. To bound the downwind extent of a polygon in a strip we intersect its rounded edges with the expanded strip, then grow the resulting horizontal interval by one millimetre. All intersections use integer arithmetic with outward rounding.

Within a strip of height less than 396 m, two turbines must be strictly ordered by their downwind coordinate because of the minimum center separation. In an individual rectangle, every earlier turbine contributes at least a fixed single-wake deficit to every later one. If that single-wake floor is $w$, the turbine with $j$ predecessors has total deficit at least $w\sqrt{j}$ under the benchmark's root-sum-square model. At most $\lceil t^2/w^2\rceil$ turbines can have deficit strictly less than $t$ in this rectangle. The function `kernel_table` encloses the two factors of the Gaussian wake on 5 m distance intervals, using the smaller possible exponential and amplitude on each interval. No monotonicity assumption about their product is needed.

The program splits downwind intervals into equal pieces, minimizes the sum of rectangle capacities on each strip, then minimizes over strip heights by backward dynamic programming. An overlap between covering rectangles may count points twice and remains a valid upper bound. Each threshold has its own cover. If at most $k$ turbines can have losses below $t$, then each ranked turbine from $k+1$ through 81 has deficit at least $t$. Reversing the wind swaps the upstream and downstream ends of a cell but preserves this count. The model uses 360 direction weights and direction-specific distributions over 20 free wind speeds, all below the cut-out threshold. Power is nondecreasing over the range of effective speeds encountered. The final energy sums are evaluated as exact fractions.

This verifier also checks the directional order statistics against two feasible layouts. Those floating-point comparisons exercise all 360 bearings and complement the layout-independent certificate.

The strip calculation certifies 41,793.1186 MWh/year. A nearest-neighbor calculation adds another 9,173.4263 MWh/year. The turbines whose nearest neighbor lies farther than a distance R are mutually R-separated. Oler’s plane-packing bound, applied to the convex hulls of groups of parcels, limits how many such turbines fit. We test all 52 partitions of the five parcels. The hull vertices and areas are exact, and each perimeter is rounded up. At R = 1,500 m at least 42 turbines have a neighbor within R. For each such turbine, the wake of that neighbor causes at least a 12% speed deficit at seven consecutive 1° wind bearings. Those seven bearings may differ for different turbines. [Packing inequality, Folkman and Graham](https://doi.org/10.4153/CMB-1969-096-7)

For each allowed nearest-neighbor distance we cover the unknown direction to that neighbor with 1,440 angular intervals. Inside each interval we bound the single-pair wake in the 61 wind bins nearest alignment. We only count the extra power loss beyond the largest deficit credited by the strip calculation at a given bearing. The integer calculation rounds each joint wind probability down and rounds the two modeled power levels in opposite directions. The resulting nonnegative loss can be added to the strip total without counting the same production loss twice.

Run from this directory, supplying the benchmark inputs directory.

```sh
python -m pip install numpy numba python-flint pyyaml
python verify.py ../../continuous-directions/inputs --output replay.json
python neighbor.py ../../continuous-directions/inputs replay.json --output nearest.json
```

Pass `--compare FILE` for a JSON file with `deficits_ppm` holding 180 rows of 81 order-statistic lower bounds. The verifier checks each against its own cover and evaluates the energy ceiling from that file exactly.
