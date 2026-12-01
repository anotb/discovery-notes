# Independent Case 4 score

The frozen coordinates score **2,915.071673 GWh/year** using the authors’ unchanged Python calculator. The published DEBO coordinates score **2,913.220604 GWh/year** in the same checkout. The gain is **1.851069 GWh/year, or 0.06354%**. The candidate satisfies every hub-boundary and turbine-spacing constraint at the supplied decimal precision. [Frozen coordinates](../coordinates.json) · [Audit results](results.json) · [Published comparison](https://doi.org/10.5194/wes-8-865-2023)

| Quantity | Published DEBO | Frozen candidate |
| --- | ---: | ---: |
| Turbines | 81 | 81 |
| Annual energy, MWh | 2,913,220.604 | 2,915,071.673 |
| Turbines in IIIa / IIIb / IVa / IVb / IVc | 30 / 10 / 15 / 13 / 13 | 30 / 10 / 15 / 12 / 14 |
| Closest hub pair, metres | 407.547215 | 396.015000 |
| Closest-pair clearance above 396 m | +11.547215 m | +0.015000 m |
| Smallest signed clearance inside a permitted polygon | +0.0000114 m | +0.015000 m |
| Out-of-bounds hubs / spacing violations | 0 / 0 | 0 / 0 |

The boundary rule applies to turbine hubs. The five parcels admit different turbine counts as long as the total remains 81. The required pair spacing is twice the 198 m rotor diameter. The candidate’s tightest boundary and spacing margins are both about **1.5 cm**. Rounding every coordinate to the nearest centimetre keeps all hubs inside and the closest pair above 396 m. Rounding to the nearest decimetre moves 16 hubs outside their allowed parcels, with a maximum violation of 4.30 cm. The energy result uses the full coordinate file. [Original Case 4 rules, §2](https://github.com/byuflowlab/iea37-wflo-casestudies/blob/af88908d22795030ac2dfbe37bc38e912aee8ed6/cs3-4/iea37-cs3-announcement.pdf)

## Baseline and scope

Thomas et al. (2023) report DEBO at **2,913.221 GWh/year**, the highest value among their eight optimization methods. Re-evaluating its coordinates reproduces that rounded result. The DEBO YAML also contains a stored AEP of 2,861,182.50569 MWh and twenty legacy directional entries. The paper’s calculator instead evaluates the coordinates across 360 wind directions with twenty speed bins per direction. Use that recomputed score for the comparison. [Archived DEBO coordinates and metadata](https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop/blob/5e06b812a9855cd4ee5ea536b49a0463157e6733/results/optimization-results/debo.yaml) · [Archived Python calculator](https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop/blob/5e06b812a9855cd4ee5ea536b49a0463157e6733/src/physics-models/provided_model.py)

An October 2026 comparison on this 81-turbine case reports 2,911.2 GWh/year for its best Bayesian-optimization run and cites DEBO at 2,913.2. A 2025 study of a different, alignment-constrained version reports 2,866.697 GWh/year for 81 turbines. The 2023 DEBO layout was the strongest published comparator with retrievable coordinates located in this audit. The historical benchmark has published results. We found no live organizer-adjudicated ranking or certificate of global optimality. The original Case 4 announcement proposed cross-evaluation with participant-specific wake models. This comparison uses the simplified Gaussian model adopted in the 2023 paper, with fixed thrust and a specified wind resource. AEP here is a model output. [2026 comparison, Table 3](https://arxiv.org/abs/2610.35975) · [2025 alignment-constrained study, Table 4](https://doi.org/10.5194/wes-10-1611-2025) · [Original evaluation plan, §3.3](https://github.com/byuflowlab/iea37-wflo-casestudies/blob/af88908d22795030ac2dfbe37bc38e912aee8ed6/cs3-4/iea37-cs3-announcement.pdf)

## Replay

The audit parses coordinates and polygon vertices as exact decimal rationals, computes membership by ray crossing, and computes squared distances to every boundary segment and turbine pair. It takes square roots only to report metres. The boundary file lists all five signed parcel distances for each point, with positive values inside. The spacing file lists all 3,240 signed clearances per layout. Indices start at one and follow each coordinate file. [All boundary clearances](boundaries.csv.gz) · [All spacing clearances](pair-spacing.csv.gz)

From this directory, use the authors’ pinned release and run the verifier. It checks the hashes of the calculator, inputs and layouts before evaluation and writes all directional energies and geometry margins to the named output directory. The candidate SHA-256 is `2e32180de5c90f8bff6d9c89487ac1d86b27d2ec7a7364f6825908ec2dba15c7`. [Release archive](https://doi.org/10.5281/zenodo.7125349)

```sh
git clone https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop.git case4-reference
git -C case4-reference checkout 5e06b812a9855cd4ee5ea536b49a0463157e6733
uv run --script audit.py --archive case4-reference --out replay
```
