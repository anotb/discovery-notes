# How much of the connectivity difference can truncation explain?

At step eight, the calculated truncation ranges are **62.64%–78.34%** for $J_s=4$ and **0.038%–1.203%** for $J_s=2$. The lower endpoint for the former exceeds the upper endpoint for the latter by more than **61.44 percentage points**. The comparison counts any occupied path connecting the two corner charges in a single measurement, including detours of any length. [Definition of the event and graph calculation](../../connectivity/frontier-method.md)

The calculation starts from QArena’s noiseless 49-link circuit. Both cases use $h_E=4$, $h_M=1$, $J_p=1$, $\delta t=0.1$ and the same initial string and charge signs. The $J_s=4$ variation doubles all 30 signed star coefficients in each Trotter step. The two intervals separate at every step from two through eight. At step one the star gates only contribute diagonal phases at the boundaries of this observable, so the exact values agree. [Frozen circuit](../../inputs/lgt49-t4-cap33.json) · [Per-step results](intervals.json)

## Bound for the changed coupling

The $J_s=4$ run uses a matrix-product state (MPS) of bond dimension 128. After each commuting layer $U_j$, we contract the mixed overlap of its approximate input state $f_{j-1}$ and its compressed output $f_j$ across the full layer. Define the angle

$$
a_j=\arccos\frac{|\langle f_j,U_j f_{j-1}\rangle|}{\|f_j\|\,\|f_{j-1}\|}.
$$

Unitaries preserve the angle between normalized state rays. The triangle inequality gives $d(\psi,f_N)\le A=\sum_j a_j$ for the exact state $\psi$ and final MPS. For any projector, its probability $p$ on the exact state and $q$ on the normalized MPS then obey $|\arcsin\sqrt p-\arcsin\sqrt q|\le A$. This follows by taking the distance of each ray to the subspace orthogonal to the event. Clipping the angular interval to $[0,\pi/2]$ and taking its squared sine gives the reported endpoints. The method covers the entire state, so it does not depend on estimating the likelihood of a particular path.

At step eight $q=0.70800036$ and $A=0.08669250$ radians, rounded upwards. The $J_s=2$ comparison uses the separately computed cap-256 state-norm interval. Both calculations classify the event with the same frontier algorithm. Both evaluate their mathematical bounds in floating-point arithmetic. The $J_s=4$ replay subtracts $4\times10^{-12}$ from each normalized overlap and adds $10^{-8}$ radians to the total as numerical safeguards. Neither interval has a directed-rounding certificate. [First-resonance audit](../../connectivity/frontier-results.json) · [Full-layer overlap method](../../adjoint/README.md)

## Replay

From this directory, run the following command to calculate the $J_s=4$ intervals for steps one through eight and compare them to the saved $J_s=2$ results.

```sh
uv run --python 3.13 replay.py
```

The optional `--output filename.json` saves the paired results. The script checks the SHA-256 of the frozen input. The cap-256 reference run is stored under `opt256-bounds` and can be regenerated with the connectivity verifier.
