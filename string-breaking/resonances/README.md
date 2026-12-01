# The same charges can stay connected after the original string disappears

At eight steps, the chance of a continuous occupied path between the charge sites is approximately **0.42%** at the first resonance and **70.8%** at the second. The original staircase is rare in both settings. The calculation uses the 49-link noiseless reconstruction with all other parameters and the gate partition held fixed. Xu and colleagues already reported faster breaking and more matter creation at the first resonance. Here we count the event that *any* route connects the endpoints in a snapshot, allowing longer detours and counting each snapshot once. [Original comparison, Fig. 3](https://arxiv.org/abs/2604.07435) · [Graph observable](../connectivity/frontier-method.md)

| Steps | First resonance, any path | Second resonance, any path | First resonance, original | Second resonance, original |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 25.64% | 56.26% | 6.19% | 14.55% |
| 6 | 4.18% | 68.99% | 0.0428% | 3.00% |
| 8 | 0.417% | 70.78% | 0.000960% | 0.0897% |

The reconstruction starts from the published Fig. 3a parameters $h_E=4$, $J_s=2$, and $h_M=J_p=1$ with step size 0.1. To reach the paper's second resonance, we set $J_s=4$ by doubling precisely the 30 signed star rotations; the single-link electric field, hopping, plaquette rotations, initial string, and operator order are identical. The table uses the same physical-link ordering at bond dimension 192. It is a comparison of ideal circuits. No hardware shot counts enter it.

A separate calculation bounded the truncation error. Even using opposite ends of the eight-step intervals, the separation exceeds **61.44 percentage points**. The second-resonance lower endpoint is 62.64%, and the first-resonance upper endpoint is 1.203%. They use ordinary floating point. The graph decision calculation, a separate sampling experiment in different coordinates and the gate-by-gate controls can all be replayed. [Error analysis](error/) · [Independent samples](sampling/)

A higher-rank calculation that includes floating-point roundoff proves that the eight-step gap exceeds **66.24 percentage points**. Between steps four and eight connectivity falls at $J_s=2$, rises at 4 and falls again at 5. These strict signs prove that the two time curves cross at least twice. Numerical sweeps put two crossings near 3.294 and 4.497. [Verified intervals](graph-certified/) · [Crossover plot and data](crossover/) · [Independent check of all possible measured configurations](graph-audit/)

The second-resonance point calculation uses `python resonances.py --cap 192 --order order-none --output my-run.json` from this directory in the same [NumPy/SciPy environment](../). [All second-resonance steps](js4-cap192.json) · [First-resonance comparison](../connectivity/matched-links/cap192.json)

Halving the step size at fixed physical time 0.8 changes the estimated any-path gap between the two resonances from **70.38 to 69.52 percentage points**. The original-route probabilities are more sensitive. At coupling 4, halving the step lowers that rare event by about 17%. This comparison uses numerical matrix-product states at four bond dimensions and a ten-link dense control. [Fixed-time step refinement](step-refinement/)
