# When does doubling IBM’s 72-qubit memory give distance twelve?

**Among all two-sheet covers of the published half-Gross check graph, only IBM’s Gross code reaches distance twelve, up to relabeling. Every other cover has an undetectable logical error on eight or fewer qubits.** The construction keeps the six couplings of every check and allows each coupling to cross between the two sheets independently, subject to the quantum checks commuting. We measured static Pauli distance with ideal checks. [IBM code and construction](https://doi.org/10.1038/s41586-024-07107-7) · [All 512 witnesses](direct-distances.json) · [Permutations identifying Gross](gross-maps.json)

| Logical qubits | Distance | Covers over the labeled base | Check-graph classes |
| ---: | ---: | ---: | ---: |
| 12 | 6 | 174 | 5 |
| 12 | 8 | 228 | 7 |
| 12 | 12 | 6 | 1 |
| 14 | 6 | 36 | 1 |
| 16 | 6 | 31 | 4 |
| 16 | 8 | 27 | 1 |
| 18 | 6 | 9 | 1 |
| 24 | 6 | 1 | 1 |

All entries use 144 physical qubits. The last row consists of two disconnected copies of the base. The 511 other covers are connected. Both Pauli sectors attain the listed distance on every cover.

### What was enumerated

Take Bravyi and colleagues’ 6-by-6 torus with the terms A = x³ + y + y² and B = y³ + x + x². Use both full sets of translated checks, including their redundant rows. Replace each of the 144 Tanner vertices (72 qubits and 72 checks) by a pair. On each of 432 edges choose either the straight or crossed perfect matching between its endpoint pairs. This describes every graph double cover over this fixed base.

An X check and a Z check in the base overlap on either zero or two qubits. For a pair with two shared qubits, the two length-two paths must have the same sheet parity. Otherwise some lifted checks anticommute. All 324 such requirements are homogeneous binary equations. Swapping the names of the two sheets at a vertex toggles its incident bits and leaves the covering unchanged over the base. Set every edge on a spanning tree to zero to fix this freedom. The resulting linear system has nine free bits, hence 512 solutions. The labels count covers after these local swaps, with the base sites still distinguished.

For the last column, forget which downstairs site each lifted vertex came from. Allow permutations of data sites, of X checks, and of Z checks that preserve incidences and the three vertex types. Graph canonization gives 21 classes. Their sizes refer to the chosen check presentation. An independent run evaluated the distances of **all 512 covers directly**, so the distance table and the Gross uniqueness result do not need the graph classification. For each of the six winning labelings the short verifier gives an explicit data-site permutation, takes every X and Z check through it, and obtains exactly the check lists of the published 12-by-6 Gross code. [Class representatives and memberships](classes.json) · [Witness checker](verify.py)

### Reproduce the result

```sh
python verify.py
```

This standard-library check rebuilds all cover matrices, counts their encoded qubits, validates a nontrivial logical error in both sectors of each cover, and checks all six Gross permutations. The explicit witnesses alone exclude distance nine or greater on all 506 other covers. The next commands independently establish the lower bounds for the entire table, including Gross itself. They took about a minute on two CPU threads in our run.

```sh
cc -O3 -std=c11 distance.c -o distance.exe
python direct_replay.py
```

Use GCC or Clang. On Windows with uv, the compile command can also be run as `uv run --with ziglang==0.14.1 python -m ziglang cc -O3 distance.c -o distance.exe`. Independently regenerating the check-graph classes requires `python-igraph`, available from PyPI as `igraph`. Run `python enumerate_lifts.py` and `python identify_gross.py` after installing it.

The distance search tracks the fired checks and logical parity of a partial error. Every completion has to touch each fired check. The solver uses that fact to branch, rules out impossible branches using disjoint check neighborhoods, and completes the last three sites by exact syndrome matching. A zero-syndrome partial word with a trivial logical label can be discarded when searching for a minimum logical error because any nontrivial completion would contain a smaller nontrivial error. Every data column touches three checks of each opposite type, so a zero-syndrome word has even weight. The program checks planted instances with distances 2, 4, 6, 8, 10 and 12 as well as the original IBM 72- and 144-qubit examples. [Distance search](distance.c) · [Full replay and controls](direct_replay.py)

A second calculation projects candidate errors onto the 72-qubit base and solves binary equations for their possible lifts. It reproduced all 42 sector distances on the 21 graph representatives, including both distance-twelve lower bounds. Run `python independent/fibres.py` to check those representative distances from the saved base-word list. The independent directory also contains the exhaustive meet-in-the-middle program that regenerates the list. [Fibre proof and controls](independent/)

### Earlier work

Bravyi and colleagues introduced the two codes. Symons, Rajput and Browne described the covering relation between them and searched polynomially defined covers, crediting Guemard for an earlier observation of this double cover. Guemard developed the broader Tanner cone-complex construction for CSS codes. Nourozi, Mitchell and Koike-Akino examined affine or monomial voltage assignments, including a distance-six descendant of the same half-Gross base. Lee’s two-block census provides a separate comparison within group-algebra constructions. Here the finite question is what happens if *every edge* of this particular published base can independently cross sheets. Larger covers, different base graphs, and syndrome-extraction circuit performance remain open to separate study. [Covering graphs](https://arxiv.org/abs/2511.13560) · [Tanner cone-complex lifts](https://arxiv.org/abs/2404.16736) · [MERL affine lifts](https://www.merl.com/publications/TR2026-129) · [MERL monomial shift search](https://www.merl.com/publications/TR2026-132) · [Bicycle Race census](https://arxiv.org/abs/2610.13880)
