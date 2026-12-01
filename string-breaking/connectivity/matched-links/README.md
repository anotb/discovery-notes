# How much connectivity comes from the correlations between links?

After four steps of the first-resonance circuit, the estimated chance of a measured flux path between the two static charges is **25.64%**. Making the links independent while keeping *each link's own occupation probability* gives **3.19%**. The point-estimate ratio is **8.03**. These are calculations on a reconstructed noiseless circuit. [Circuit and experiment](../../)

![Any-path, original-path and independent-link probabilities across eight time steps, alongside the zero-hopping control.](connectivity-trajectories.png)

We computed all 49 single-link probabilities by moving the center of the matrix product state to each physical link. In a second measurement, each link is sampled independently at its recorded probability. A graph decision diagram evaluates endpoint connectivity in that product distribution and in the original correlated state. Both calculations sum all accepted outcomes for the specified state. Connectivity alone cannot distinguish classical from quantum correlations.

The bond-128 run includes a forward state-error analysis. If the norm error of an unnormalized trial state is at most ε, the sine of the angle from the exact state to the normalized trial is at most ε because the distance to the span of the trial cannot exceed the distance to the trial itself. For any projector, this bounds its exact probability between the squared cosines at the two extreme angles, clipped at zero and one. We apply this to each link and to the connectivity event. Under independent links, opening an additional edge cannot destroy connectivity. Evaluating the graph law with all link probabilities at their lower or upper bounds therefore brackets the matched product. This gives **23.91%–27.42%** for connectivity in the evolving state and **2.42%–4.15%** for the matched independent links, with a ratio greater than **5.76** from the unrounded bounds. These truncation calculations use double precision without a certified rounding bound. [Numerical endpoints](t4-range.json)

As a separate check, we took 12,000 simulated snapshots at bond dimension 64 and shuffled each link independently across the shots. Connectivity fell from 26.24% to an average of 3.13% across ten shuffles; all measured one-link frequencies stayed exactly fixed. [Seed and counts](control-link-shuffle.json) · [Sampling replay](../sampling/)

With the NumPy/SciPy environment from the parent simulation, run these commands from this directory.

```sh
python compare.py --cap 128 --steps 4 --order column --evaluate-error --output cap128-column.json
python uncertainty.py
python compare.py --cap 192 --steps 8 --order order-none --output cap192.json
```

The trajectory figure can be regenerated with `uv run --with matplotlib plot_connectivity.py`. The separate complete-sector calculation at zero hopping includes all 1,048,576 states accessible from the initial string. [Zero-hopping control](../../no-matter/)
