# Connected paths in Google's string-breaking data

At the final time and strongest matter–gauge coupling, **20.51%** of accepted measurements contained a continuous route between the attachment sites of the prepared string. Only **1.68%** had all five links of the original route. A matched preparation without an inserted string gave **7.36%** connectivity between the same sites. These are measurements from the public Fig. 5b/c bitstrings of Cochran and colleagues’ superconducting-processor experiment. [Nature paper](https://doi.org/10.1038/s41586-025-08999-9) · [Authors’ dataset](https://doi.org/10.5281/zenodo.15008487)

![Measured connectivity and original-route occupation over time and across the three matter–gauge couplings.](google-hardware-connectivity.png)

## What went into the count

The internal grid has 12 vertices and 17 measured links. Two fixed exterior links attach at physical vertex labels 2 and 32. The prepared route uses links 7, 13, 19, 23 and 27. For each measured link configuration we tested whether a path of occupied links joins the attachment vertices. A shot with two possible routes counts once. We applied the authors’ selection requiring all 18 Trotter ancillas to read zero and weighted the 30 randomized compilations equally. We kept every charge sector. [Qubit map and published-observable checks](geometry/) · [Analysis choices](analysis-plan.md)

| Fig. 5b/c final time, $t=2.7$ | Prepared string, any route | Prepared string, original route | No-string preparation, any route |
| ---: | ---: | ---: | ---: |
| $\lambda=0$ | 52.59% | 9.27% | 6.52% |
| $\lambda=0.25$ | 37.49% | 5.21% | 6.54% |
| $\lambda=0.50$ | 20.51% | 1.68% | 7.36% |

At $\lambda=0.50$, the 95% t intervals across compilations are **19.83%–21.19%** for the prepared arm and **6.70%–8.02%** for its control. The observed gap is **13.15 percentage points**. Each arm supplied 19,979,940 raw shots at this setting; 12,416 and 8,263, respectively, survived the ancilla selection. Including *all* raw shots gives **23.25%** and **16.12%**, a smaller gap of **7.13 points**. Selection matters. These uncertainties describe the spread across compilations and do not correct systematic device or readout errors.

A noiseless 17-link simulation using the ReCirq gate sequence gives **19.34%** and **0.98%** at the same setting. The alternative gate ordering written in the Methods is compared separately. The difference between measured and simulated control rates is one reason to retain the no-string preparation. A snapshot establishes connectivity at measurement time; it cannot identify which string an occupied link belonged to at an earlier time. [Ideal circuit, gate-order checks and results](ideal/)

## Replay

From this directory:

```sh
uv run replay.py --csv my-series.csv --report compiled.json
uv run --with matplotlib plot_hardware_connectivity.py
```

The first command reads compact histograms derived from 254,184,510 raw shots over both preparations, three couplings and ten depths. It checks that the retained counts sum to 658,268 and reproduces the final-time values. [All 60 conditions](series.csv) · [Input hashes, credit and replay from the raw device shots](data/)

The link occupations also allow an independence check. At the strongest final setting, preserving each link's measured occupation rate but making links independent gives **11.91%** connectivity in the prepared arm, compared with the measured **20.51%**. The calculation builds a separate product distribution for each compilation. Shared preparation, dynamics and device effects can all contribute to these spatial correlations.
