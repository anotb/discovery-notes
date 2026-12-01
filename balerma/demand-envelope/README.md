# What if every irrigation outlet asks for 50% more water?

One set of commercial pipe sizes keeps every junction in the Balerma irrigation model above its 20 m pressure requirement when local withdrawals rise independently by up to 50%. An outlet can take all, some, or none of its increase. If all 442 outlets take the full amount together, the four existing reservoirs supply **1,655.8425 L/s**, an extra **551.9475 L/s** over the original demand. This is a steady-state model with the reservoir heads fixed. [All 454 pipe sizes](pipe-sizes.csv) · [University of Exeter benchmark](https://www.exeter.ac.uk/research/centres/cws/resources/benchmarks/pareto/)

The pipes cost **€2,565,554.152** at the benchmark’s historical prices. That is **€65,648.940 more (2.626%)** than our earlier design optimized for uniform growth. Sixty of its 454 diameter choices changed. At the new peak withdrawal the earlier design misses the pressure requirement at 79 junctions. The pipe costs compare two plans for building the network. An installed network would have different replacement costs. [Earlier designs and cost schedule](../README.md)

| At 150% of the base demand everywhere | Earlier growth design | New design |
| --- | ---: | ---: |
| Pipe cost | €2,499,905.212 | €2,565,554.152 |
| Minimum pressure, EPANET 2.0 | 14.021105 m | 20.024307 m |
| Minimum pressure, EPANET 2.2 | 14.021101 m | 20.024307 m |
| Junctions below 20 m, both engines | 79 of 443 | 0 of 443 |
| Independently certified minimum-pressure bound | At most 14.035128 m | At least 20.017956 m |

Juan Reca and Juan Martínez introduced the Sol Poniente irrigation benchmark. Qi Wang, Michele Guidolin, Dragan Savić and Zoran Kapelan published the Exeter comparison model. The design here changes pipe diameters and keeps their topology, elevations, pipe roughness and source heads. Global minimum cost is open. The roughly two centimetres of spare pressure are specific to these model inputs. [Original network paper](https://doi.org/10.1029/2005WR004383) · [Exeter comparison](https://doi.org/10.1061/(ASCE)WR.1943-5452.0000460)

## How one pressure calculation covers every demand combination

A passive pipe carries more water from one end to the other as the difference in hydraulic head increases. Fix the head at each reservoir. Increasing withdrawals can then only lower junction heads. The largest demand vector is consequently the worst case for the minimum pressure. This monotonicity argument is established in the literature on dissipative networks. [Vuffray, Misra and Chertkov](https://arxiv.org/abs/1504.00910)

The certificate supplies a trial head at every junction and holds the reservoir heads at their published values. At those heads each junction receives more net water than even its maximum withdrawal. Suppose a nonempty set of junctions had true heads below the trial heads. On every edge leaving that set, the trial head difference is larger than the true head difference. The net inflow into the set would be smaller at the trial heads, contradicting the trial’s excess inflow. Every true junction pressure therefore lies above its trial pressure. Reversing the inequalities gives the upper bound for the earlier design.

Each pipe has a lower and an upper flow in the certificate. The checker evaluates its Darcy–Weisbach head-loss law at both ends with ball arithmetic and brackets the trial head difference. The worst combination of these flow intervals still leaves every junction at least **0.0003499499 L/s** above its maximum withdrawal. The lowest trial pressure is **20.01795605668 m**. A second certificate establishes that the earlier design has a junction at or below **14.0351272607 m** at peak demand. [New design certificate](corner-certificate.json) · [Earlier design certificate](reference-upper.json)

The hydraulic checker uses the continuous EPANET Darcy–Weisbach equations and EPANET’s unit conversions. It checks increasing head loss for every pipe diameter, including the interpolated transition between laminar and turbulent flow. The two native EPANET versions separately solve the original network with the submitted diameters. [EPA hydraulic equations](https://usepa.github.io/EPANET2.2/12_analysis_algorithms.html) · [Pinned EPA implementation](https://github.com/USEPA/EPANET2.2/blob/598ee6cd214de07a0d62e7dafc1bdbf09173645a/SRC_engines/src/solver/hydcoeffs.c) · [Native results](epanet-corner.json)

## Where the design came from

We first concentrated 25% more irrigation on one side of the network and rotated the dividing line. The two earlier designs traded places as that line moved. Improving the weakest pressures across those loads gave a starting design for the simultaneous 50% increase. We estimated pressure changes for one commercial pipe-size step, selected groups of edits with an integer program, and kept improvements after solving the full nonlinear hydraulics. A final pass repriced the terminal branches at the peak demand. [Spatial experiment](spatial/)

## Reproduce

Run these commands from this directory. The first two require Python and python-flint and do not call EPANET. They fetch the original network by its pinned SHA-256 and also accept `--network /path/to/BIN.inp`. The third command runs both hydraulic engines.

```sh
uv run --with python-flint python verify_corner.py
uv run --with python-flint python verify_corner.py --reference
uv run --python 3.12 --with wntr==1.5.0 --with six==1.17.0 --with setuptools==75.8.2 python check_epanet.py
```
