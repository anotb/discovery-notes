# Independent check of the four-region bound

The seven supplied witnesses give an **unconditional lower bound of $246,556.934031/h** for the IEEE 118-bus API case. A joint minimization over generator outputs improves this slightly to $246,556.934490/h. Together with the independently verified feasible upper endpoint of $249,615.004913/h, this leaves about $3,058.07/h, or 1.2251% of the upper endpoint. [Computed fractions](report.json) · [Feasible upper and source data](../../independent/README.md)

## Why the four regions suffice

Let $C$ be the generation cost. Each of three auxiliary witnesses bounds $sQ$ at one generator for dispatches with $C\le249616$. Here $Q$ is in MVAr and $s$ selects a lower or upper limit. The checker first proves these outward-rounded inequalities while keeping the original generator limits everywhere.

| Bus | Original MVAr range | Proved restriction at the cost ceiling |
|---:|---:|---:|
| 8 | [−300, 300] | $Q_8\ge -283.141213$ |
| 69 | [−300, 300] | $Q_{69}\le 137.258209$ |
| 113 | [−168, 200] | $Q_{113}\le 161.037857$ |

The producer widens these intervals outwards to $[-284,300]$, $[-300,138]$ and $[-168,162]$. Cutting the first at 12 and the second at −125 yields the four closed boxes below, including their common boundaries. Each row uses its own generator limits when minimizing the generator Lagrangian and bounding current over its injection box.

| $Q_8$ range | $Q_{69}$ range | Lower cost, rounded down ($/h) |
|---|---|---:|
| [−284, 12] | [−300, −125] | 246,658.205041 |
| [−284, 12] | [−125, 138] | 247,101.429299 |
| [12, 300] | [−300, −125] | 246,556.934031 |
| [12, 300] | [−125, 138] | 246,976.638022 |

Every dispatch costing at most $249,616/h$ lies in one of these four boxes. Every more expensive dispatch already exceeds the smallest of the four lower bounds. This argument also applies if a dispatch attains the cost ceiling or lies exactly on either reactive-power cut.

## Arithmetic

The verifier reuses the independent AC model parser and complex interval LDL routine. For each of the seven multiplier files it builds a Hermitian form directly from the admittances, current inequalities, voltage and angle bounds, and generator cost. It removes the ten zero-current buses and proves positive definiteness after the certified shift with 384-bit directed rounding. It does not use the producer’s Cholesky factors. All generator and box optimizations use rational arithmetic. [Shared network reader and interval factorization](../../independent/check.py) · [Parent certificate](../README.md)

For the auxiliary problem, the scaled Lagrangian includes $sQ/\mathrm{baseMVA}+\mu(C-249616)/\mathrm{scale}$ with $\mu\ge0$. Thus a recomputed lower value $B$ in MVAr gives the valid inequality $sQ\ge B+(\mu\,\mathrm{baseMVA}/\mathrm{scale})(249616-C)$. To prove a trial lower cost $T$, restrict the branch where $C\le T$ using these sharper rational limits. If all surviving leaves give lower bounds at least $T$, the complementary branch $C>T$ completes the proof. With the original affine envelopes this gives $246,556.934167/h$.

For the optional joint check, fix the physical generator outputs $p_g,q_g$ before taking the worst-case voltage endpoint for each current term. With per-unit net injections $p,q$ the quantity $(p^2+q^2)/w-cw$ is convex in squared voltage $w>0$. Its maximum is at a box endpoint. Enumerating the endpoint choices leaves a quadratic in $p_g$ and a separate concave quadratic in $q_g$. The first reaches its minimum at an endpoint or an interior stationary point, the second at an endpoint. This preserves the shared generator outputs across all current terms at a bus. The same trial-cost check then gives $246,556.934490/h$.

## Replay

Run `uv run check.py` in this directory. The script pins python-flint 0.9.0, hashes all [seven multiplier files](../witnesses), and writes [report.json](report.json). Its input network and feasibility evidence have the provenance and licences documented in the [independent endpoint check](../../independent/README.md).
