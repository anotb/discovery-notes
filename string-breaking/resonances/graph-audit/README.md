# Independent corner-connectivity checks

**74,568,672,196,498 of the 562,949,953,421,312 possible link configurations connect the two corners.** The production decision diagram and an independent graph-minor implementation agree on every configuration of the 49-link open lattice. The fraction, about 0.132460570861, gives a numerical control when all measurement words are equally probable. It is separate from the evolved-state probabilities. [Replay code](replay.py) · [Recorded results](results.json)

The inputs are the edge geometry and terminal labels in instance `lgt49-t4-cap33`, together with the pinned edge ordering. The replay checks the SHA-256 digests of both inputs before constructing the graphs. [Circuit instance](../../inputs/lgt49-t4-cap33.json) · [Edge order](../../order-none.json) · [QArena reconstruction of Xu et al., Fig. 3a](https://qarena.ai/b/tnc)

The production method represents the components of occupied edges on an advancing frontier. The independent method deletes a zero-bit edge or contracts a one-bit edge in the remaining graph. When contraction merges the marked terminals, every remaining suffix is accepted. Canonical vertex names allow identical residual problems to share a computation. Traversing both diagrams together checks the verdict for both branches at every reachable pair of decision nodes. This required 3,659 residual graph states and 2,481 reachable node pairs. [Production frontier construction](../../connectivity/transfer.py)

The contraction is also checked on two states with known exact event weights. The 49-link fair product state gives the graph fraction above. On a seven-link graph a dense enumeration builds the complex amplitude of each connected word using integer arithmetic and sums its squared magnitude. The resulting unnormalized mass is exactly 32,428,112,165 / 1,099,511,627,776. The numerical enclosures contained both exact fractions, with absolute radii below 1.5×10⁻¹³ and 1.1×10⁻¹², respectively.

Run from this directory:

```sh
uv run replay.py
uv run replay.py --kernel
```

The first command performs the graph-equivalence and exact counting tests. The second also runs the adjacent [certified graph contraction](../graph-certified/) against both exact controls.
