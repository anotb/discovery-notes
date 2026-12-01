# Independent check of the first subpercent checkpoint

For the IEEE 118-bus PGLib API case, the verified minimum generation cost lies between **$247,179.779095 and $249,615.004913 per hour**. The width is **0.975593%** of the upper endpoint. This check covers the frozen December 1, 2026 tree at 06:16:31 UTC. [Frozen tree](../tree.json) · [Per-leaf results and file hashes](report.json)

The replay independently checks the three reactive-power bounds that define the four starting regions for costs up to $249,616/h$. A more expensive dispatch already exceeds the certified lower endpoint. It then reconstructs all nine splits from the native generator limits, verifies that both children contain the dividing point, and accounts for every one of the 13 leaves. At bus 15 the tree’s integer outer range is [−68, 68] MVAr. The actual generator range is [−67.2, 67.2] MVAr. Both children are intersected with those native limits before their cost bounds are computed. [Starting-region proof](../../independent/README.md)

Every leaf has a separate hash-matched dual witness. The checker rebuilds the complex Hermitian voltage form, minimizes its generator terms over that leaf’s physical bounds, and uses 384-bit directed interval LDL factorization. Each recomputed floor exceeds the corresponding rational claim in the tree. Leaf `r00.0.0.1` sets the global floor. A separate contraction proof checks the feasible upper endpoint against the original AC constraints. [Feasible dispatch and model provenance](../../../independent/README.md)

Run `uv run check.py` from this directory. It reads the existing [witness archive](../witnesses.zip), checks both frozen-file hashes and writes [report.json](report.json). The replay requires python-flint 0.9.0 and no numerical optimization solver.
