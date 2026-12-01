# Wind layout with added physical setbacks

This supplement compares buffered layouts with the **as-published DEBO** coordinates using the original, hash-pinned IEA Gaussian-wake evaluator. It is separate from [`siting.py`](../siting.py), which applies the same geometry-only displacement rule to both layouts as a paired comparison.

The IEA case requires centers within the land polygons and minimum center spacing of 396 m (twice the 198 m rotor diameter). The 1 m and 5 m reserves here are stricter, ad hoc robustness scenarios requested for this check; they are not additional IEA requirements.

## Results

The best tested layout that retains a score above DEBO has an independently checked **5.0375 m minimum polygon-edge clearance** and **401.0375 m minimum pair spacing**, which is 5.0375 m beyond the 396 m threshold. It produces 2,913,225.284 MWh/year, 4.680 MWh/year above DEBO's 2,913,220.604 MWh/year. This small positive difference is reproducible with the pinned evaluator and backed by per-turbine and all-pairs certificates.

| Layout | Minimum edge clearance | Minimum pair distance | AEP (MWh/year) | Delta vs DEBO |
|---|---:|---:|---:|---:|
| 1.1 m physical buffer | 1.1000 m | 397.0996 m | 2,914,561.080 | +1,340.476 |
| 4.1 m physical buffer | 4.1000 m | 400.1000 m | 2,913,533.748 | +313.144 |
| 5.0375 m physical buffer | 5.0375 m | 401.0375 m | 2,913,225.284 | +4.680 |
| 5.1 m physical buffer, failed score test | 5.1000 m | 401.1000 m | 2,913,183.114 | −37.490 |

The 5.0375 m candidate used an optimizer request of 4.9375 m with an extra 0.10 m numerical safety pad. It passes the requested 5 m physical checks. The more conservative 5.1 m candidate is feasible geometrically but falls 37.490 MWh/year below DEBO. The tested performance crossing lies between these candidates; this does not prove the maximum achievable buffered AEP.

The joint physical margin is the smaller of the edge clearance and the pair-spacing excess over 396 m. For the rounded “1.1 m” layout that joint margin is 1.099611119 m; it still clears the requested 1 m reserve. The reported 5.0375 m layout clears 5 m on both measures.

`results.json` records the exact values and hashes. Each compressed certificate contains all 81 turbine clearances and all 3,240 pair distances. `verify.py` replays the pinned original evaluator and checks the inward polygon buffers, spacing, hashes, and AEP values against those certificates.

## Reproduce

From this directory, run:

```sh
uv run --script verify.py
```

The script imports the sibling `upstream.py`, which fetches the original IEA evaluator and inputs at a pinned commit and verifies their SHA-256 hashes before use. It separately evaluates DEBO and each saved layout. The buffers are checked against Shapely's true inward-buffered polygons, which preserves the nonconvex parcel shapes.
