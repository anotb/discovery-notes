# Where the four- and eight-step curves cross

In this 49-link noiseless circuit, increasing the matter coupling changes whether a path connecting the two corner charges becomes more or less probable from step four to step eight. The difference is negative at $J_s=2$, positive at 4 and negative at 5. The exact-circuit probabilities vary continuously with the coupling, so equality must occur at least once in $(2,4)$ and again in $(4,5)$. The [roundoff-aware calculation](../graph-certified/) proves the three signs. An [independent graph audit](../graph-audit/) checks the definition on all $2^{49}$ possible link patterns.

![Four- and eight-step connectivity probabilities and their difference, with verified signs at couplings 2, 4 and 5.](crossings.png)

The plot uses a coarse sweep at bond dimension 48 and additional evaluations near each crossing at dimensions 128 and 192. Linear interpolation between the closest dimension-192 samples with opposite signs places the crossings near **3.294** and **4.497**. These are numerical locations. The guaranteed intervals are the wider ones above. A comparison of two fixed times on a finite grid does not determine a thermodynamic phase boundary.

## A full period

For this preparation and measurement, increasing $J_s$ by $5\pi$ leaves the probability unchanged. Across one such period the exact four- and eight-step curves cross **at least six times**. The signs alternate at $0,2,4,5,8,14,5\pi$. That gives six disjoint open intervals, each containing a crossing. The figure connects bond-dimension-32 estimates. The sign certificates are separate higher-rank calculations. [Period identity and six-crossing verifier](../period/)

![Change in corner connectivity from four to eight steps, showing the seven certified sign anchors within one period.](full-period.png)

The four- and eight-step circuits share $h_E=4$, $J_p=h_M=1$, time step 0.1 and the same initial nine-link staircase. Only the magnitude of the 30 signed star terms varies. Multiple connected paths in the same final measurement outcome count once.

To reproduce the two local estimates, run the following from this folder with NumPy and SciPy installed. The plot additionally requires Matplotlib and reads the supplied JSON files.

```sh
python sweep.py --cap 192 --nodes 3.29 3.30 4.48 4.51 --output repeat.json
python plot.py
python plot_period.py
```
