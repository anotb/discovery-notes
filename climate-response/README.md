# How far apart can two warming curves get after 150 nearly identical years?

In ten LongRunMIP climate simulations, we constructed pairs of simple temperature responses that **differ from each other by less than 0.01 K in each of the first 150 annual means**. Each pair also reaches exactly the same eventual temperature. Yet the two curves give different warming in years 951–1,000: **0.83 to 1.70 K apart**, depending on the model. Seven of ten pairs differ by more than 1 K.

The underlying experiment abruptly quadruples CO₂ and holds it there. Maria Rugenstein and colleagues archived the subsequent centuries of simulated global mean surface temperature. Each constructed response tracks all 150 early annual observations to within 0.50 K and all six 25-year means to within 0.10 K. The 0.01 K bound describes the difference **between the two constructed curves**. These tolerances are modeling choices. The construction illustrates how the timing of slow warming can remain uncertain even when eventual warming is fixed. [LongRunMIP data](https://doi.org/10.25675/10217/232176) · [Rugenstein and Armour](https://doi.org/10.1029/2021GL092983) · [Positive-mode pairs and independent check](independent/annual_replay.py)

![Two response curves lie almost on top of each other for the first 150 years in CNRM-CM6-1, then separate by about 1.69 K near year 1,000. The archived simulation is also plotted.](cnrm.png)

The left panel shows the early data used for fitting. The right panel shows the archived 25-year means and the two fitted responses out to year 1,000. Both fitted curves approach the same equilibrium beyond the displayed window. The grey band marks the first 150 years and the gold band marks the evaluation window.

## What the withheld simulations did

Before reading later temperatures, we published the protocol and the fitted ranges for years 551–600 and 951–1,000. All ten simulations landed inside both ranges. The year-1,000 ranges were broad, with a **median width of 7.39 K**. Restricting all component time constants to 1–5,000 years still left a median width of **6.76 K**. Coverage is easy to achieve with ranges this wide. The more informative test is how far two explicit responses can separate while agreeing early. [Protocol](https://github.com/anotb/discovery-notes/blob/6cea0dc/climate-response/protocol.md) · [Early fits frozen on GitHub](https://github.com/anotb/discovery-notes/tree/db7f26c/climate-response) · [All held-out values and point predictions](holdout.json)

| Archived model | Compatible warming in years 951–1,000 from first six blocks (K) | Held-out simulation (K) | Gap between annual-matched, same-equilibrium pair (K) |
| --- | ---: | ---: | ---: |
| CCSM3 | 3.90–9.59 | 4.90 | 0.95 |
| CESM104 | 4.71–13.95 | 6.08 | 1.22 |
| CNRMCM61 | 6.52–15.65 | 8.77 | 1.69 |
| ECHAM5MPIOM | 6.82–13.73 | 10.17 | 1.61 |
| GISSE2R | 3.35–9.99 | 4.38 | 0.83 |
| HadCM3L | 4.55–9.11 | 5.82 | 0.89 |
| HadGEM2 | 6.49–17.57 | 8.07 | 1.70 |
| IPSLCM5A | 5.73–14.65 | 7.28 | 1.56 |
| MPIESM11 | 4.88–12.00 | 6.29 | 1.15 |
| MPIESM12 | 4.87–12.53 | 6.25 | 1.22 |

The second column gives the endpoints rounded to 0.01 K for the prespecified positive-mode class. The final column is a *constructed* separation under additional constraints. It need not be the largest possible gap, and the two members need not bracket the archived future. The intervals describe temperature-only information in these simulations. They do not incorporate radiative imbalance, ocean observations, or a probability distribution on response times, and do not give a forecast for Earth.

At ±0.05 K, nine of ten early records admitted a positive-mode fit; their unrestricted ranges covered the two held-out windows. HadCM3L's early means violated the required concavity beyond that tolerance. In a further check combining the tighter tolerance with 1–5,000-year timescales, ECHAM5MPIOM reached 9.3545 K in years 551–600, above the certified 9.2747 K ceiling. At ±0.20 K all ten early fits and both held-out periods were compatible. On the year-1,000 target, persisting the last early mean had a median absolute error of 1.38 K and linear extrapolation 3.75 K across all ten. A single-exponential extrapolation from the last two increments was defined in six cases and had median absolute error 1.07 K on those six. [Sensitivity certificate](independent/sensitivity.py) · [Scoring code](holdout.py)

## How the construction works

Each decaying contribution to the warming rate has a retention factor $z$ over 25 years. Its successive contributions to the **increments** between equal-length block means are proportional to $1,z,z^2,\ldots$. Adding positive contributions gives the six-moment problem in the protocol, with the first block mean fitted freely. The extremal search allows arbitrary positive mixtures, including limiting modes. A grid produces attainable spectra. Bounds valid between grid points come from polynomial inequalities; a second implementation verifies them with Bernstein coefficients. [First checker and spectra](envelopes.py) · [Independent checker](independent/check.py)

For the paired examples, both spectra have positive amplitudes, time constants from 1 to 5,000 years and nonnegative warming immediately after the forcing step. Their six block means and their equilibrium are *exactly* equal to each other by rational arithmetic. We cap the common equilibrium at twice the last observed early block mean. That cap is a sensitivity choice, not an equilibrium estimate.

The before-unblinding pairs meet these conditions and diverge by 0.89–1.85 K. After opening the held-out periods, we ran a stricter identifiability check that also constrained all 150 annual differences and both curves’ annual fit. Only the years 1–150 enter this second optimization. Its constructive result is the final column above; it is distinct from the blinded forecast test. Independent interval arithmetic integrated each continuous response over every reporting year. [Before-unblinding pairs](independent/shared.json) · [Annual-pair generator](independent/find_annual.py) · [Annual-pair coefficients](independent/annual-pairs.json)

Slow modes and difficulty inferring long-run warming from short records have an extensive history. Proistosescu and Huybers modeled fast and slow climate responses, and Rugenstein and colleagues studied the evolution of radiative feedback in long integrations. The calculation here gives attainable pairs and certified finite-horizon envelopes for the published records. [Proistosescu and Huybers](https://phuybers.sites.fas.harvard.edu/Doc/Proistosescu_ScienceAdvances2017.pdf) · [LongRunMIP](https://www.longrunmip.org/)

## Replay

From this directory use Python 3 with NumPy, SciPy and python-flint 0.9.0. The preserved source archive is CC0. Its checksum and the original authors’ treatment of control drift are in the [source notes](source/).

```sh
python envelopes.py
python independent/check.py
python independent/shared.py
python holdout.py
python independent/sensitivity.py
python independent/annual_replay.py
```

The first three commands use the frozen early inputs. The latter three check held-out temperatures, added sensitivities or the annual-pair construction. To rebuild the figure, install Matplotlib and run `python plot.py`.
