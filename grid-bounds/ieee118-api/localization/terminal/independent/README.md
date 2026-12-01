# Independent check of all 292 terminal regions

For the IEEE 118-bus PGLib API benchmark, the minimum generation cost lies between **$247,922.213584 and $249,615.004913 per hour**. The remaining width is **$1,692.791329/h**, or **0.678161%** of the feasible upper bound. The first subpercent checkpoint had a verified width of $2,435.225818/h (0.975593%). The terminal tree removed another $742.434489/h, or 30.49% of that width. [Audited leaf bounds](report.json) · [First checkpoint](../../subpercent/independent/README.md)

The October 2026 catalogue interval was $25,751.18/h wide. Relative to that earlier baseline, these bounds close 93.43% of the uncertainty. [Catalogue inputs and fractions](../../../independent/inputs/claims.json)

We checked the terminal worker checkpoint directly after its two-hour run ended and replayed the frozen public tree separately. The three verified reactive-power limits cover all dispatches costing at most $249,616/h$. Any more expensive dispatch already clears the lower bound. From those limits the checker reconstructs the four starting regions and follows all 288 splits on nine generator buses. Both children include each split point. When a generator is split for the first time, the checker intersects the displayed rounded region with the original generator’s exact physical limits. [Starting-region proof](../../independent/README.md) · [Frozen terminal tree](../tree.json)

For each leaf, the checker rebuilds its complex Hermitian form, eliminates ten zero-current buses, independently minimizes the generator terms over the effective box, and uses 384-bit directed interval LDL factorization. All 292 recomputed floors exceed their corresponding rational tree claims. Leaf `r10.0.0.0.0.1.1.0.0.0.1` sets the minimum. The feasible upper comes from an independent interval check of the physical power-flow equations, voltages, generator limits, phase angles and thermal limits. [AC equations and upper-bound check](../../../independent/README.md)

## Replay

From this directory, run `uv run check.py`. The default uses the included 2,273,144-byte compressed input and requires no separate witness download. Once python-flint 0.9.0 is installed, the replay works offline. `--output PATH` writes the report to a different file.

The compact file retains the supplied multipliers, shift and domain for each leaf. The checker proves matrix positivity directly, so it can omit the original Cholesky factors. It checks the SHA-256 of both the compressed file and its decompressed JSON, verifies the full set of 292 leaf IDs, and matches each witness domain to the reconstructed tree. The compact input can be regenerated from the complete release archive. [Deterministic transformation](../compact/make.py)

To check the full archive in place, run `uv run check.py --archive /path/to/ieee118-api-terminal-witnesses.zip`. This path checks the complete archive hash and the original witness hash of every leaf. Both input paths use the same numerical and coverage checks. The per-leaf hashes recorded in [report.json](report.json) identify the original full witnesses. [Full archive metadata](../asset.json)
