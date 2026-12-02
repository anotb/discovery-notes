# Independent spin-population check

Averaged over tetrahedra in the bulk ground state, the triplet probability is at least **27.065395%** and the quintet probability is at most **9.573239%**. Both roundings are outward. The result applies to each ground state and to mixtures in a degenerate ground space. Zero quintet weight remains possible under these bounds.

Run from the repository root with Python, NumPy and SciPy installed.

```sh
python pyrochlore/spin-populations/independent/verify_population.py
```

The script reads the two frozen coefficient files from the parent directory. It constructs each tetrahedron's Casimir $M$ by summing the six spin swaps, then builds the triplet projector $M(6I-M)/8$ and the quintet projector $M(M-2I)/24$. It checks their ranks and projector identities, the lattice covering and cancellation of all 28 auxiliary terms. For each tilt it rebuilds 13 symmetry sectors and verifies positivity with the residual enclosure in the [independent energy calculation](../../independent/README.md).

Each lattice tetrahedron occurs twelve times across the crowns and twice in its crown's seven-spin terms. Giving each projector in one such term weight $\sigma/24$ yields $s e+\sigma p_k/2\ge b$, where $e$ is the energy per spin. Substituting the exact twelve-spin trial energy $U$ gives $p_1\ge2(b-sU)$ for the positive tilt and $p_2\le2(sU-b)$ for the negative tilt. The script recomputes $U$ by integer arithmetic. [Twelve-spin trial](../../entanglement-depth/upper/README.md)

The [receipt](receipt.json) records the exact rational bounds and positivity margins. Pass `--output path.json` to write a fresh copy. The residuals can vary across CPU math libraries. The checker assumes classical binary64 dot products with rounding to nearest and verifies their error allowances during each run.
