# Measuring occupied paths in a 49-link quantum state

An occupied link has measurement bit one. Two terminals are connected if the occupied links contain any path between the two static charges. A shortest path on the full 6-by-5 lattice uses nine links. There are 126 such paths, including the initially occupied staircase. These probabilities refer to a single simultaneous measurement of every link.

The deterministic calculation gives the following eight-step trajectory for a physical-link matrix product state with maximum bond dimension 256. Eight steps repeat the four-step benchmark's unitary. The initial staircase can disappear while a different occupied path connects the two corners. Subtracting the nine-link column from the unrestricted-path column counts snapshots in which the corners are connected exclusively by a path longer than nine.

| Trotter steps | Original staircase | At least one nine-link path | Any occupied path |
|---:|---:|---:|---:|
| 1 | 0.84343212 | 0.91219645 | 0.91380309 |
| 2 | 0.50626727 | 0.69561999 | 0.70081524 |
| 3 | 0.21695991 | 0.45425352 | 0.46251658 |
| 4 | 0.06187673 | 0.24954420 | 0.25644358 |
| 5 | 0.00900656 | 0.11100491 | 0.11464251 |
| 6 | 0.00042773 | 0.04084453 | 0.04179582 |
| 7 | 0.00001124 | 0.01323250 | 0.01365235 |
| 8 | 0.00000962 | 0.00390021 | 0.00417377 |

At four steps the approximate state assigns probability 0.19456685 to a connection with the original staircase absent. Of all its connected snapshots, 75.87% lack that staircase. The analogous probabilities at eight steps are 0.00416415 and 99.77%. The direction of a flux line through a junction and its history over time are unobserved. [Raw results and controls](frontier-results.json)

At four steps a bond-256 run gives 0.25644358 for any path. Its layerwise state-error bound places the physical circuit's probability from 0.25265808 to 0.26025464, subject to floating-point error. For a connection with the original staircase absent, the corresponding interval spans 0.19127148 to 0.19788840. The event that **only paths longer than nine** connect the corners has probability between 0.00629039 and 0.00753642. Each bound uses the raw projector weight for the corresponding event.

The unrestricted-path intervals at six and eight steps are 0.03506550–0.04911114 and 0.00038076–0.01202924. These intervals establish a decline from step four to step six and from step six to step eight under the numerical truncation analysis. The eighth-step interval is wider than the changes between the high-bond-dimension estimates.

## Deterministic contraction

Process the physical link bits in their MPS order. Each prefix of bits induces a partition of the active boundary vertices and the two terminals into occupied connected components. An occupied new edge joins its two components. Once a vertex has no unexamined incident edges, discard its label. Record a success when the two terminals join.

Then reduce this binary decision diagram from the final layer backwards. Two nodes at a common cut can be combined if the same two child decisions follow their empty and occupied branches. For the optimized physical ordering the largest layer has 90 distinct future decisions. For the shortest-path event, begin with all 126 monotone paths and track which sets of suffix edges can still complete one. A missing edge deletes every path requiring it; an occupied edge removes that requirement. Subsumed suffix requirements can be discarded. The reduced diagram for this event has at most 35 nodes at any cut.

Maintain an MPS bond environment for each node. For an edge tensor with occupation-bit slice $A_b$, propagate the environment as $A_b^\dagger E A_b$ and sum at the destination node. Different bit strings are distinct projective measurement outcomes, so their weights add. The terminal scalar is the unnormalized probability of the event. Dividing by the retained MPS norm squared produces the table above. This contraction exhausts the measurement outcomes for the chosen MPS; finite bond dimension approximates the evolving quantum state.

## Checks

The dense control tests both diagrams over every one of the 4,096 bit strings of a nine-vertex graph, in each of four shuffled edge orderings. For each ordering it also compares both probabilities on a dense random complex state against the exact MPS transfer.

At the first time step, at most four X plaquette rotations cross any cut of the optimized link order. Each is the sum of two product operators, while the single-link gates preserve Schmidt rank. Starting from a product state, bond dimension $2^4=16$ therefore suffices at this step. The fast control checks this rank bound and both one-step probabilities without measurable truncation.

With the matter rotations disabled, vertex parity forces the two corners into one occupied component. The eight-step bond-64 control recovered unit connectivity within $1.0\times 10^{-14}$ and agreed with a full $2^{20}$-configuration calculation of the shortest-path probability within $7.2\times10^{-6}$. [Independent no-matter calculation](../no-matter/)

With matter rotations enabled, geometric wire order and bond dimension 96 give eight-step estimates 0.00414675 for unrestricted connectivity and 0.00387618 for shortest paths. The optimized ordering at bond dimension 192 gives 0.00417068 and 0.00389729. Agreement across these runs gauges numerical sensitivity. The archive also records independent Monte Carlo comparisons with their sampling intervals.

## Replay

Use the NumPy and SciPy environment in the [simulation instructions](../README.md). From this directory run:

```sh
OPENBLAS_NUM_THREADS=1 python check_transfer.py
python probe.py --cap 192 --steps 8 --order order-none --output paths.json
python probe.py --cap 256 --steps 8 --order order-none --layer-bound --output bounded-paths.json
python probe.py --cap 64 --steps 8 --order order-none --no-matter --output no-matter.json
```

The bond-192 run took 231 seconds on one CPU thread and reached a peak working set of 438 MiB. The bond-256 run with bounds took 538 seconds and peaked at 462 MiB. The `--layer-bound` option evaluates independent overlaps of consecutive approximate states with each exact unitary layer. The sum of the layer residual norms bounds the final state-vector error. For raw projector weight $w$ and state error $\epsilon$, the exact circuit weight lies between $\max(0,\sqrt w-\epsilon)^2$ and $\min(1,(\sqrt w+\epsilon)^2)$. The computation uses ordinary double precision and the same residual safeguards as the [original error analysis](../adjoint/).
