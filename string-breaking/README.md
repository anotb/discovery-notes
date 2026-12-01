# A four-step estimate for the 49-link string-breaking circuit

After four Trotter steps, the estimated probability that **all nine links of the original string are occupied is 0.06188, or about 6.19%**. The other 40 links can have any occupation. This is a classical approximation for QArena's noiseless reconstruction of Fig. 3a of the Quantinuum H2 experiment. The experimentally measured probability and the exact four-step value of the reconstruction are separate quantities. [Original paper](https://arxiv.org/abs/2604.07435v1) · [QArena circuit and gate conventions](https://qarena.ai/b/tnc)

A subsequent roundoff-aware calculation certifies **0.061852631992 ≤ P₄ ≤ 0.062299466583** under the checker's stated arithmetic assumptions. At step six, **0.000402859846 ≤ P₆ ≤ 0.001990812752**. That establishes at least a 31-fold decrease between steps four and six. The eight-step estimate is about 0.0000096. [Certified four-step result](certified/) · [Certified six-step result](certified/late/) · [Five- through eight-step estimates](late/)

The original route can disappear even while the charges remain connected. We also computed the probability of *any* continuous occupied path, including detours. At step four it is 25.64%; the same one-link occupation rates taken independently give 3.19%. At step eight the graph calculation makes a particularly sharp distinction between the first and second resonances. [Graph observable and controls](connectivity/frontier-method.md) · [Matched independent links](connectivity/matched-links/) · [Two-resonance comparison](resonances/)

## Reproduce

The strongest run gave 0.06187652. A separate calculation using forward and backward truncation errors gives a range of 0.06185 to 0.06230. That range accounts for approximating the state with a finite bond dimension. The contractions use ordinary double precision, so the endpoints do not include a formal floating-point rounding proof. [Error analysis and replay](adjoint/)

Run this command from this directory.

```sh
uv run --python 3.13 replay.py
```

The default replay runs two four-step calculations with different representations of all 49 qubits. It also checks a dense five-qubit control, an independent one-step calculation, both published control values and the archived outputs. The two bond-dimension-192 runs took 66 and 81 seconds on a Ryzen 9 9950X3D with one CPU thread per run. Allow time for the first dependency installation. To add the highest bond dimension, use `uv run --python 3.13 replay.py --full`. The archived dimension-384 run took 398 seconds with three BLAS threads and a sampled peak process working set of 598 MB. The replay uses one thread per run, so timing can differ. Add `--report my-run.json` to save every time step.

The [instance JSON](inputs/lgt49-t4-cap33.json) is QArena's CC0 reconstruction, with its original notice intact. Its SHA-256 is `0527cb5090dd5420a6169f0fc7b34394f0aac0c7aac686534ba9847ad7538541`. The checker verifies the hash before simulation. [Instance catalog](https://qarena.ai/b/tnc/files)

## Controls and convergence

QArena reports the first two exact-contraction values to six decimal places, **0.843432** and **0.506267**. At bond dimension 192, both encodings reproduced these digits. The numerical one-step value also agrees with **0.8434321181122** from a 512-term expression that uses neither a wavefunction truncation nor a tensor contraction. The expression expands the nine occupation projectors into products of Z operators. For each product, the code checks linear independence of the X gate supports that anticommute with it, so only the product of cosine factors contributes on the initial basis state. [QArena's published checks](https://qarena.ai/b/tnc) · [Control implementation](replay.py)

| Representation and wire order | Bond dimension | Four-step estimate |
|---|---:|---:|
| Physical links, geometric column order | 32 | 0.06218295 |
| Physical links, geometric column order | 64 | 0.06191551 |
| Physical links, geometric column order | 128 | 0.06188299 |
| Physical links, geometric column order | 256 | 0.06187722 |
| Physical links, reordered | 96 | 0.06188589 |
| Physical links, reordered | 192 | 0.06187736 |
| Physical links, reordered | 384 | 0.06187652 |
| Plaquette and tree bits, reordered | 96 | 0.06187750 |
| Plaquette and tree bits, reordered | 192 | 0.06187622 |

The four highest-resolution estimates across representations and orders span 0.00000114. This measures sensitivity to bond dimension, coordinates and wire order. The unknown error can exceed that spread. The geometric column order supplies a comparison independent of the optimized orders, which were selected using the gate supports before the four-step probabilities were compared. [Per-step outputs, norms and discarded weights](results/)

## Simulation and scope

The input has 49 link qubits on a 6-by-5-site square lattice, with static charges at opposite corners. Each input step has 128 two-qubit gates and duration 0.1, with `J_p=1`, `J_s=2`, `h_E=4`, and `h_M=1`. The initial state occupies the nine staircase links listed in the JSON. The operation measured at the end is their joint occupation projector. [QArena reconstruction](https://qarena.ai/b/tnc) · [Xu et al.](https://arxiv.org/abs/2604.07435v1)

[simulate.py](simulate.py) reads the ordered gate list, conjugates each rotation by its enclosing CNOT layer, and recovers all 20 X plaquettes, 30 Z stars and both single-link rotation layers. Each X plaquette commutes with every Z star. The input and projector are diagonal in Z, so the initial and final Z phases cancel from the probability. The four-step calculation uses four commuting X layers separated by three commuting Z layers. Every single-link matter rotation is retained.

One simulation uses the physical link bits. The second uses 20 elementary plaquette cycles and 29 independent link vectors of a spanning tree as its coordinates. Together they span the entire 49-bit space, including all matter sectors. In these coordinates, final link occupations are parity measurements, which are accumulated directly during the MPS contraction.

Each Pauli exponential is applied as a sum of two product operators and the MPS is recompressed using singular-value decomposition. The reported probability divides the measured projector weight by the remaining state norm. Each output also records the unnormalized projector weight, state norm, sum of discarded gate norms and the largest single-gate discarded norm. The simulation uses complex128 arithmetic for these diagnostics.

The dimension-384 run had unnormalized projector weight 0.0618764567 and squared state norm 0.9999989112. In exact arithmetic, each canonical sweep's state error is the square root of its total discarded squared singular values. Unitary evolution and the triangle inequality bound the final state error by their sum, 0.0060256. The square root of the true projector probability can differ from the square root of the unnormalized weight by at most that amount. This gives a deliberately wide truncation interval of approximately **0.058915 to 0.064911**. Floating-point rounding was not enclosed in interval arithmetic. [Highest-resolution run](results/ordered-none-384.json)
