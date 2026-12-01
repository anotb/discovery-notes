# A 0.6782% global cost interval for the congested IEEE 118-bus benchmark

On PGLib-OPF v23.07’s 118-bus Active Power Increase case, the global minimum generation cost lies between **$247,922.212020067 and $249,615.004919327 per hour**, with both endpoints rounded outwards. The interval is **$1,692.79/h wide**, or **0.678162%** of the feasible upper endpoint. The lower bound comes from 292 regional certificates. The feasible dispatch comes from the October 2026 catalogue by Bryan W. Daugherty, Gregory Ward and Shawn Ryan. The exact optimum remains open. [Original network](https://github.com/power-grid-lib/pglib-opf/blob/v23.07/api/pglib_opf_case118_ieee__api.m) · [October certificates](https://doi.org/10.5281/zenodo.23592205)

| Certificate | Global lower bound (USD/h, rounded down) | Remaining width (USD/h) |
| --- | ---: | ---: |
| October 2026 catalogue | 223,863.825761754 | 25,751.18 |
| First checkpoint below 1%, 13 regions | 247,179.777443693 | 2,435.23 |
| Final checkpoint, 292 regions | **247,922.212020067** | **1,692.79** |

All three rows use the same exact feasible upper endpoint. The final certificate raises the 13-region lower bound by **$742.43/h**, removing **30.49%** of its remaining uncertainty. Relative to October, the lower bound rose **$24,058.39/h** and the uncertainty fell **93.43%**. These figures measure how tightly the global cost of this synthetic benchmark is known. [13-region certificate](../subpercent/README.md) · [Exact endpoints and partition](tree.json)

## How the certificate covers the grid

Any optimal dispatch costs less than $249,616/h because the catalogue supplies a feasible dispatch below that threshold. Three checked inequalities at that cost restrict the reactive outputs at buses 8, 69 and 113. Four closed boxes cover these initial ranges. Each subsequent split divides one box at an integer reactive-power value and includes the dividing point in both children. The search accepted 288 splits before its two-hour deadline on December 1, 2026 at 08:08 UTC. [Initial range proofs](../README.md)

For each of the resulting 292 boxes, the verifier intersects its limits with the original generator limits, rebuilds the AC network constraints and current inequalities, and checks the lower bound with rational arithmetic. Taking the weakest of those bounds gives the global lower endpoint. The manifest records each split, each terminal box, the SHA-256 of its witness and its exact rational lower bound. [Tree and witness hashes](tree.json) · [Leaf arithmetic](../subpercent/verify.py)

## Replay

The independent checker uses a 2.27 MB input included in this repository. It verifies all 292 regions plus the feasible upper bound offline, giving **$247,922.213584/h** and **$249,615.004913/h** as outward endpoints. From this directory run `uv run --with python-flint==0.9.0 python independent/check.py`. [Independent checker](independent/) · [Compact proof inputs](compact/)

From this directory in a checkout of the repository, run the command below with Python 3.10 or newer. The checker downloads the witness archive on its first run, verifies its length and SHA-256, then reads the individual witnesses directly from the ZIP. A single-process replay took 130 seconds with the local archive.

```sh
uv run --with python-flint==0.9.0 python verify.py
```

To use a previously downloaded archive, pass its path. With `python-flint==0.9.0` installed, this command runs offline.

```sh
python verify.py --archive /path/to/ieee118-api-terminal-witnesses.zip
```

The archive contains only the 292 terminal witness JSON files. It is **28,890,160 bytes** with SHA-256 `cca935806f2ae2e1008ad0252795b27a9bb3ec96638b4e9e748d4c6c2dac93bc`. [Witness archive](https://github.com/anotb/discovery-notes/releases/download/ieee118-api-terminal-2026-12-01/ieee118-api-terminal-witnesses.zip) · [Machine-readable release metadata](asset.json)

To verify the upper endpoint separately, follow the parent package’s instructions for the October authors’ Rust checker and angle-lift test. The parent package also records the sources and licenses for the network and the original feasible witness. [Feasible upper replay and attribution](../../README.md)
