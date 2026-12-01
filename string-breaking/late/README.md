# The original nine-link string at steps five through eight

In the noiseless 49-link reconstruction, the initial staircase is occupied about **428 times per million at step six** and **9.6 times per million at step eight**. Two matrix-product-state calculations using different encodings both put the step-eight probability at about 2.25% of the step-six value. They also predict a smaller decrease from step seven to eight. These probabilities require all nine staircase links to be occupied. The other 40 links may have any occupations. [Circuit, parameters and four-step controls](../README.md) · [Xu et al., Fig. 3 and Supplement S IV](https://arxiv.org/html/2604.07435v1)

![Log-scale probability trajectory. Both one- and two-step controls agree with the predicted curve. The remaining original string falls from 428 events per million at step six to 9.6 at step eight.](trajectory.png)

| Trotter step | Estimated events per million ideal samples | Physical-link probability, χ = 256 | Plaquette-plus-tree probability, χ = 256 |
|---:|---:|---:|---:|
| 5 | 9,010 | 0.00900656 | 0.00900651 |
| 6 | 428 | 0.000427733 | 0.000427693 |
| 7 | 11.2 | 0.0000112372 | 0.0000112719 |
| 8 | 9.6 | 0.00000961922 | 0.00000959791 |

The extra digits in the last two columns show the numerical differences between runs. At step eight the two estimates differ by 0.22%, and the ratio of the step-eight to step-seven estimates is 0.856 or 0.851, respectively. The agreement is empirical. A small relative error in a probability of order 10⁻⁵ does not follow from a near-unit state norm. [Complete bond-dimension sweeps and per-run metadata](results/sweeps.json)

## What 200 shots could resolve

Xu et al. describe 200-shot sampling, hardware measurements at even steps, and a leakage-detection gadget at steps six and eight. Their Fig. 3 Trotterized tensor-network comparison reached two steps. For a hypothetical experiment with 200 independent noiseless shots per depth, the estimated chance of seeing the original string even once is **8.2% at step six** and **0.19% at step eight**, using `1 − (1 − p)^200`. Two independent batches of that size would both return zero roughly 92% of the time. This calculation illustrates the sampling resolution. Hardware noise, leakage and postselection change the observation process, and we did not use raw hardware counts or assume the number of retained shots. [Fig. 3 and Supplements S II, S IV and S V](https://arxiv.org/html/2604.07435v1)

## Reproduce

Run the following command from this directory.

```sh
uv run --python 3.13 replay.py
```

The default replays both bond-dimension-192 calculations in parallel, with one CPU thread each. It checks the input hash, one-step and two-step published values, four-step control, rare-event refinements and two small dense simulations. Use `uv run --python 3.13 replay.py --cap 256` for both highest-resolution runs. Add `--report my-run.json` to save the result. The two archived dimension-256 runs took 387 and 461 seconds on a Ryzen 9 9950X3D and reached peak process working sets of 301 MB and 280 MB.

We repeat the [same gate list](../inputs/lgt49-t4-cap33.json) eight times. QArena's distributed instance specifies four steps. Extending it uses the time-independent Trotter unitary at the same couplings, with no added gates or noise. The physical-link and invertible plaquette-plus-tree encodings retain all matter sectors. Both use the [49-link simulator](../simulate.py) with different archived orderings. An additional physical-link run uses a simple geometric column ordering. The archive records the original launcher, simulator and input hashes, dependency versions, timings, memory and per-step truncation diagnostics. The package launcher uses paths relative to this repository. [QArena reconstruction](https://qarena.ai/b/tnc)

## Checks on the rare probability

* The physical-link step-eight estimate progresses through 8.94, 9.53, 9.60 and 9.62 events per million at bond dimensions 48, 96, 192 and 256. The tree encoding gives 9.03, 9.61, 9.63, 9.59 and 9.60 at dimensions 48, 96, 144, 192 and 256. A held-out geometric ordering gives 9.53 at dimension 160.
* A separate final-layer calculation removes the X rotations that commute with the occupation projector and applies all 17 remaining rotations without truncation. For the dimension-192 physical-link state it gives 9.5903 per million at step eight, compared with 9.5975 for the ordinary last layer. The tree-basis dimension-144 check gives 9.6248 compared with 9.6262. Earlier layers retain their finite-rank approximation in both tests.
* On a 3-by-3-site lattice, dense statevector evolution in the paper's six-part partition order agrees with the regrouped MPS calculation at every step through eight. A five-qubit dense control also tests the parity projector and final-layer removal directly. [Dense and final-layer results](results/controls.json)

To repeat the final-layer test, run `uv run --python 3.13 --with numpy==2.5.2 --with scipy==1.18.1 terminal.py --tree none --cap 192 --folder my-check`.
