# A guaranteed 31-fold decline in original-string occupation

At step four the probability that all nine links of the original string are occupied is at least **0.061852631992**. At step six it lies in **[0.000402859846, 0.001990812752]**. The four-to-six ratio is consequently at least **31.0690**, a decrease of more than **96.78%**. Upper and lower endpoints together put the ratio between 31.0690 and 154.6431. [Four-step enclosure](../hybrid-4-128.json) · [Six-step enclosure](six-step-pruned.json)

The two additional steps repeat the same unitary beyond the four-step QArena instance. This result concerns probabilities under the extended noiseless circuit. It describes neither the progression of individual measured strings nor hardware noise. Numerical MPS convergence suggests about a **145-fold** decrease between four and six steps and a further **44-fold** decrease between six and eight. The certificate establishes the weaker four-to-six guarantee above. The six-to-eight decline remains a numerical estimate. [Numerical trajectory and controls](../../late/README.md)

| Six-step calculation | Outward enclosing interval |
|---|---:|
| Full layers | [0.000396190120, 0.002699407065] |
| Omit rotations outside backwards observable support | [0.000402859846, 0.001990812752] |

The full calculation took 133 seconds at bond cap 128. A separate clean one-thread replay of the pruned calculation took 111 seconds elapsed and peaked at 597 MiB of sampled process-tree working set. Both bounds include MPS truncation and floating-point roundoff under the [binary64/Arb verifier assumptions](../README.md). The numerical estimate near 0.000428 is consistent with both intervals. The bounds establish the magnitude of the decline but leave appreciable uncertainty in its precise size. [Full-layer output](six-step-full.json)

To simplify the last layers, start with the nine measured sites as the support of the projector P. In backwards order retain rotations touching the incoming support. Each discarded rotation commutes with the current observable by disjointness and with every other gate in that layer, so it cancels from U† O U. Enlarge the support by the retained gates only after the complete layer is selected. The last four retained layers have **73, 55, 43 and 17** gates, versus **79, 69, 79 and 69** before simplification. This is an algebraic simplification of the exact observable; the two MPS calculations may have different residual bounds. The control script also checks the implementation using an exact six-qubit calculation with Gaussian-integer gate numerators.

From this directory:

```text
uv run --python 3.12 --script ../control.py
uv run --python 3.12 --script ../fast.py --steps 6 --cap 128 --order order-none
uv run --python 3.12 --script ../fast.py --steps 6 --cap 128 --order order-none --prune
```

The six-step run uses the [fixed ordering](../../order-none.json) and [circuit](../../inputs/lgt49-t4-cap33.json), both SHA-256 checked before calculation. The pruned configuration asserts its newly certified upper endpoint establishes the 31-fold decline when paired with the coarsened four-step lower endpoint of 0.06185. The more precise ratio quoted above uses the archived outward endpoints.
