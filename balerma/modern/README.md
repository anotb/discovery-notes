# Improving a published Balerma pipe design

Changing 19 of the 454 pipe diameters in Batmaz and Uğur's Balerma design reduces its benchmark cost by **€489.920** and increases its network-resilience index from **0.289651990 to 0.289777130**. Both designs satisfy the benchmark's 20 m pressure requirement at all 443 junctions in EPANET 2.0 and 2.2. The comparison starts with the authors' downloadable pipe selections. Their article appeared online in February 2024, and they published the supporting file on 28 February 2025. [Article](https://doi.org/10.1080/0305215X.2024.2319302) · [Authors' data and certificate](https://doi.org/10.6084/m9.figshare.28511978.v1)

Batmaz and Uğur searched for minimum cost subject to pressure constraints. We also scored their published design on the resilience objective from Exeter's separate two-objective benchmark.

| Design | Benchmark cost | Exeter resilience index | Minimum junction pressure, EPANET 2.0 | Minimum junction pressure, EPANET 2.2 |
|---|---:|---:|---:|---:|
| Published Batmaz–Uğur design | €1,921,802.922 | 0.289651990 | 20.000858 m | 20.000879 m |
| Four changes to that design | €1,921,665.602 | 0.289734662 | 20.000858 m | 20.000879 m |
| Nineteen changes to that design | €1,921,313.002 | 0.289777130 | 20.000948 m | 20.000970 m |
| Separate €2 million design with additional pressure margin | €1,999,978.812 | 0.429268569 | 20.125414 m | 20.125522 m |

The four-change version is the shortest independently testable result. Increase pipe 13 from 144.6 to 162.8 mm, decrease pipe 17 from 144.6 to 126.6 mm, increase pipe 579 from 113 to 126.6 mm, and decrease pipe 580 from 126.6 to 113 mm. The resulting €137.320 saving and higher index come from resizing terminal branches while preserving the supply network. The 19-change result also uses a local search over commercial sizes. The comparison concerns this named published design. A global optimum has not been established.

The €2 million result starts with the `pareto_point_mm` column in the parent directory's [certificate](../certificate.csv). Twelve diameter changes keep it below €2 million and give it at least **0.1254 m of spare pressure** on either EPANET version. The original 19-change comparison has less than a millimetre of spare pressure. These are steady-state benchmark computations using historical pipe costs.

## Reproduce

Run the command below from this directory in a checkout that includes the [parent verification scripts](../). It requires Python 3.12, uv and a compatible C compiler. The checker downloads the two networks and Exeter's original Balerma objective function and verifies their SHA-256 digests. The published designs remain available at their original source. [Exeter benchmark and evaluation code](https://www.exeter.ac.uk/research/centres/cws/resources/benchmarks/pareto/)

```sh
uv run --python 3.12 --with wntr==1.5.0 --with six==1.17.0 --with setuptools==75.8.2 python replay.py
```

[changes.csv](changes.csv) lists every changed pipe ID, original diameter and replacement diameter. The checker reconstructs the full designs, recomputes costs from all 454 pipe lengths, runs the original Exeter C objective function against EPANET 2.0 and checks all 443 junction pressures. It also runs both EPANET versions on each author's model. The pressure minima agree at the digits shown on both models.

Du et al.'s September 2025 study includes additional solutions in this cost range. We could not establish a ranking against the unreconstructed numerical points in its Figure 4c. The figure's line thickness includes our original €2 million point. [Du et al. study](https://doi.org/10.1016/j.ress.2025.111136) · [Figure 4](https://ars.els-cdn.com/content/image/1-s2.0-S0951832025003370-gr4_lrg.jpg)
