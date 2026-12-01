# The 360-bin result and two losses between bins

This frozen layout beats the published DEBO layout at **all 360 whole-degree wind directions** when each direction keeps its published mix of wind speeds. Its weakest direction is **273°**, with a **1.2564 kW conditional mean power gain**, equivalent to 11.006076 MWh if that direction prevailed for an entire year. Under the original wind rose, the aggregate gain is **34.716216 MWh/year**, from 2,913,220.604170 to 2,913,255.320386 MWh/year. These values belong to the specific layout identified below. [Frozen coordinates](coordinates-2b7db095.json) · [DEBO coordinates](https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop/blob/5e06b812a9855cd4ee5ea536b49a0463157e6733/results/optimization-results/debo.yaml)

For any probability distribution over the same 360 directions, the gain is a weighted average of the 360 conditional gains. All are positive, so changing the direction probabilities alone preserves the advantage. This result depends on the specified conditional speed distributions, wake model and angle grid.

| Direction test | Positive conditional gains | Smallest gain, MWh per conditional year |
|---|---:|---:|
| Published integer directions | 360 / 360 | +11.006076 at 273° |
| Midpoints between all adjacent directions | 360 / 360 | +4.709751 at 352.5° |
| Separate 0.01° numerical scan | 35,998 / 36,000 | −0.651012 at 157.97° |

Between adjacent degree bins, the test linearly mixes their tabulated speed frequencies and normalizes the result, including across 359°/0°. The finer scan found losses at **157.96° and 157.97°**. We independently verified both with the original calculator and with interval arithmetic. The conditional annual losses are **0.256263 and 0.651012 MWh**, respectively. This is a direct counterexample to continuous-angle dominance for these frozen coordinates. Interpolation defines a model sensitivity test, without additional wind measurements. [Fine-grid scan summary](fine-grid-summary.json) · [Independent calculator results](official-results.json)

## Numerical and geometry checks

The independent implementation reads the source coordinates and probabilities as exact decimal rationals and evaluates the analytic model with 120-bit Arb real intervals. It constructs the simplified Gaussian wake for each potentially downwind pair, combines squared deficits, and applies the benchmark power curve at all 20 published speeds. The signed gain is the difference between the two conditional yields after dividing by the speed weights' sum. Every one of the 360 gain intervals has a strictly positive lower endpoint. The largest discrepancy between the upstream floating-point calculator and the interval midpoints on those 360 directions was **2.46 × 10⁻⁹ MWh per conditional year**. The enclosure proves the signs for this mathematical model; it does not estimate physical model error. [All certified intervals](intervals.json) · [Original calculator](https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop/blob/5e06b812a9855cd4ee5ea536b49a0463157e6733/src/physics-models/provided_model.py)

Exact rational point-in-polygon tests and squared-distance comparisons found all 81 hubs inside the permitted regions and all 3,240 turbine pairs above the 396 m spacing minimum. The closest pair, turbines 1 and 75, is 409.197244 m apart. Hub 55 has the smallest boundary clearance, about **1.5 cm**. The allocation across IIIa, IIIb, IVa, IVb and IVc is 30, 10, 15, 13 and 13. The file SHA-256 is `2b7db095169e3bfce44381c1af987c5ba8575deadb83f5999773a7a951472255`.

## Replay

Run from this directory. Both checks pin their input hashes. In the interval output, `[lo,hi,e]` means the closed interval $[lo,hi]\times 10^e$.

```sh
git clone https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop.git case4-reference
git -C case4-reference checkout 5e06b812a9855cd4ee5ea536b49a0463157e6733
uv run --script official.py --archive case4-reference --out replay-official.json
uv run --script certify.py --archive case4-reference --out replay-intervals.json
```
