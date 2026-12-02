# Choosing a ten-minute charge when cell cooling is uncertain

Which of 224 fast-charging schedules gives the smallest worst-case temperature penalty if the cell’s cooling time is unknown? In the design space of Attia and colleagues, the unique answer is **5.2C, 4.8C, 4.8C, then 4.45714…C**, one stage per 20% state of charge. In a linear model with constant electrical resistance and a single thermal time constant, its peak temperature rise stays within **8.04%** of the best schedule for each possible cooling time. Every other schedule has a worst case above **12.90%**. The same schedule wins for any positive mixture of cooling time constants, with a worst-case excess below **8.79%**. These are bounds on modeled temperature rise during the first ten minutes. The paper’s 45-cell validation experiment contains no end-of-life measurement for this schedule. [Original study](https://doi.org/10.1038/s41586-020-1994-5) · [Authors’ protocol generator](https://github.com/chueh-ermon/battery-fast-charging-optimization/blob/0068fd0136bcd65884f5cd94b2b967c1ba73a668/policies.py)

![Three charge schedules with identical integrated heating have different peak temperature penalties as cooling time changes. The adjacent panel plots the 45 measured lifetimes from the original validation experiment.](protocols.png)

The result depends on the comparison set. The authors explicitly removed constant 4.8C from their 224 candidates. Put it back and the constant schedule wins under the same criterion, including for mixtures of cooling times. The table gives excess peak temperature rise above the best member of the **same menu under the same thermal response**. [Single-time verification](verify.py) · [Positive-mixture verification](independent/)

| Menu | Schedule minimizing worst-case excess | One cooling time | Any positive mixture |
| --- | --- | ---: | ---: |
| Published 224 | 5.2 → 4.8 → 4.8 → 156/35 C | 8.03960–8.03965% | 8.757–8.790% |
| Add constant 4.8C | Constant 4.8C | 12.89255–12.89265% | 14.909–14.990% |

Adding an option can raise the reported percentage because it improves the comparator too. In the expanded menu, every nonconstant schedule has a stage of at least 5.2C. In the rapid-cooling limit that forces a relative penalty of at least $(5.2/4.8)^2-1$, or 17.36%, against constant 4.8C.

## The charging model

A rate of 1C delivers one nominal cell capacity in an hour. The four stages transfer equal amounts of charge. A stage at rate $I_j$ lasts $720/I_j$ seconds. The fourth rate satisfies $\sum_{j=1}^4 720/I_j=600$. The experiments subsequently use a shared top-off procedure. This calculation ends at 80% state of charge and starts each schedule at ambient temperature. It omits reversible heat, temperature- or charge-dependent resistance, plating kinetics and cell ageing.

Attia and colleagues already observed that their best estimated lifetimes tended to occur near constant current. Their Extended Data Fig. 3e compares these estimates with the sum of squared stage currents. They also used radial heat conduction and an Arrhenius model of solid-electrolyte-interphase growth for simulated cycle life. Here the question is which peak-temperature guarantee can be proved across all cooling times. [Paper and Methods](https://web.mit.edu/braatzgroup/Attia_Nature_2020.pdf)

For a single time constant $\tau$, take the temperature rise proportional to

$$q_\tau(t)=\int_0^t I(s)^2 e^{-(t-s)/\tau}\,ds.$$

A common scale factor cancels in all ratios. A first-order thermal response is monotone within each constant-current stage, so its peak occurs at a stage endpoint. The checker evaluates the four endpoint temperatures for every candidate. For an interval $[a,b]$ of possible cooling times, the winner’s largest endpoint at $b$ bounds its peak from above throughout the interval. The smallest candidate peak at $a$ bounds the optimum from below. This works because the integral for each endpoint increases with $\tau$.

The verifier bisects the interval from 20 to 10,000 seconds using outward-rounded arithmetic. For smaller $\tau$ every schedule includes a stage at least as strong as the winner’s peak current for at least 90 seconds. For larger $\tau$, the final integral is at least $e^{-600/\tau}\int I^2dt$, and every endpoint is at most $\int I^2dt$. Those bounds cover both open tails. Specific cooling times certify a lower bound on the winner’s worst case and exclude each competitor. [Exact menu and enclosure receipts](receipt.json)

For a mixture, each endpoint is a positive weighted sum of these integrals. A set of fixed convex weights on a competitor’s endpoints bounds each winning endpoint for every cooling rate simultaneously. Integrating the same inequality against any positive mixture preserves it. A separate argument shows that the two nonincreasing winning schedules still attain their peaks at endpoints, even when a competitor’s temperature trace has interior extrema. A two-mode example gives each lower bound in the table. This includes passive linear thermal networks with a source-weighted temperature readout at the same locations that receive heat. Other sensor locations can have response coefficients of either sign. [Mixture proof and witnesses](independent/) · [Second check of the comparison weights](mixture_check.py)

## Three schedules minimize every convex instantaneous current cost

Ignore the order of the stages momentarily. All 224 time-weighted current distributions have the same mass (600 seconds) and mean (4.8C). Among their 91 distinct distributions there is a single least one in **convex order**. The three permutations of 5.2C, 4.8C and 4.8C followed by $156/35$ C minimize $\int\phi(I(t))dt$ for *every* convex current penalty $\phi$. For any strictly convex penalty, every other distribution has higher cost.

To check this, compare $\int (I(t)-k)_+dt$ for all candidates. As a function of $k$ the result is piecewise linear, so it suffices to check every breakpoint, the 82 distinct C-rates. Every convex function restricted to these knots is an affine function plus a nonnegative sum of these hinges. All affine contributions are identical. Strict convexity gives positive slope increments at every interior knot, and every competing distribution has at least one strict hinge gap. The checker performs every comparison as a rational number. Reinserting constant 4.8C yields the unique least distribution by Jensen’s inequality.

The exact 600-second constraint matters for this result. The published CSV rounds the fourth C-rate to three decimal places. If those printed commands transfer exactly 20% per stage, elapsed times range from 599.9586 to 600.0406 seconds. The longest schedule then minimizes $\int(I-1)_+dt$, while three different schedules minimize $\int I^2dt$. The simultaneous optimum for all convex costs disappears. The single-time-constant temperature optimum survives this rounding on both menus. [Printed schedules](https://github.com/chueh-ermon/battery-fast-charging-optimization/blob/0068fd0136bcd65884f5cd94b2b967c1ba73a668/data/policies_all.csv)

## What the measured lifetimes show

With constant electrical resistance, the four equal-charge stages give $\int I^2dt=720\sum I_j$ in C-rate-squared seconds. Before examining the validation cells, we fixed that score and a second score weighting the stages 1:2:3:4. Among the nine validation protocols, the simple heating score orders 34 of 36 protocol-mean pairs correctly, reverses one, and ties the two longest-lived sample means. The original closed-loop estimate orders 33 pairs correctly. The paper’s unweighted squared-current score gives the same nine-protocol ordering as integrated heat here. The stage-weighted alternative scores 20 of 36 with half credit for ties.

Across 900 individual cross-protocol cell pairs, integrated heat gets 722 correct with half credit for ties; the closed-loop estimate gets 700.5. Of the 36 protocol pairs, 28 are strictly comparable in convex order and all 28 sample means point in the predicted direction. Seven pairs are incomparable and one has the same current distribution. The nine protocols were selected for validation. Reused cells make the 900 comparisons dependent. These figures do not establish that a heat-only search would choose a longer-lived cell. [Validation cells](https://github.com/chueh-ermon/battery-fast-charging-optimization/blob/0068fd0136bcd65884f5cd94b2b967c1ba73a668/figures/SI/validation_plots/final_results.csv)

We also applied the fixed heat score to the 124 end-of-life records in Severson and colleagues’ Supplementary Table 9. Within each batch we compared the mean lifetimes of two-stage protocols whose nominal charging times differed by at most nine seconds. The heat score earned 14/22, 529.5/780 and 16.5/21 concordant pairs in the May 2017, June 2017 and April 2018 batches. Simply preferring the slower charge earned 11/22, 487/780 and 9/21. The last batch was the primary external check. These are separate cells from the nine-protocol experiment. Some earlier Severson cells trained Attia’s early-life predictor. Both sets of measurements concern A123 LFP/graphite cells; neither validates a peak-temperature guarantee for a physical cell. [Severson et al.](https://doi.org/10.1038/s41560-019-0356-8) · [Authors’ Table 9](https://github.com/petermattia/revisit-severson-et-al/blob/3a77c7d513126e921896315038d0f8f2645e440d/lifetime_charging_time/severson_et_al_SI_table9.csv) · [Results and matching sensitivities](validation.json)

## Measured can temperatures

We also extracted the actual can-temperature measurements from the authors’ validation archive. The two equal-integrated-heat schedules had sample mean peak rises ordered opposite to the ambient-start thermal model on both checked cycles, with substantial overlap among the five cells per schedule. The three minimum-heat schedules only received short tests, for which the authors collected no thermocouple data. [Measured temperature traces and limitations](temperature/)

## Replay

Run from this directory. The two thermal checks use local inputs. The lifetime replay downloads four hash-pinned source files. It parses the numerical buffers from the legacy pickle without executing it.

```sh
python -m pip install python-flint
python verify.py
python mixture_check.py
python validation.py
```

The [independent implementation](independent/) has separate replay commands. To regenerate the figure, install NumPy and Matplotlib and run `python plot.py`.

Rahil Banthia
