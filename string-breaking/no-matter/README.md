# If matter cannot hop, where does the original string go?

With the hopping coefficient set to zero, only **0.03456%** of eight-step snapshots retain all nine original links. Yet **every** snapshot still connects the two corner charges. A little over 4% of the snapshots require a route longer than the nine-link minimum. This is a control obtained by changing one coefficient in the reconstructed circuit. The experiment in Fig. 3a used nonzero hopping. [Original experiment](https://arxiv.org/abs/2604.07435) · [Reconstructed circuit](../inputs/lgt49-t4-cap33.json)

| Steps | All nine original links | At least one shortest path | Only longer paths |
| ---: | ---: | ---: | ---: |
| 2 | 72.5426% | 99.1585% | 0.8415% |
| 4 | 25.7579% | 97.7772% | 2.2228% |
| 6 | 3.1333% | 96.2728% | 3.7272% |
| 8 | 0.03456% | 95.9695% | 4.0305% |

A plaquette flip toggles two incident links at each of its four vertices. Vertex degree parity therefore stays fixed. Initially the two charge sites are the only vertices with odd degree. In any finite undirected graph, each connected component contains an even number of odd-degree vertices. The two charge sites must remain in the same component.

The 20 elementary plaquettes are independent on this open lattice. The program generates all 1,048,576 configurations reached by their products from the original string. The star terms give a single common phase throughout that space. The electric field is diagonal in the physical link basis, and each plaquette rotation mixes a pair of amplitudes. The simulation retains the entire sector in double precision. It compares an eight-step, two-plaquette calculation with a separate full seven-link statevector and checks both graph counts and normalization.

For the shortest-path test, the program counts occupied routes site by site, allowing right and up moves only. To obtain the event probability, each configuration with one or more such routes is counted once. The expected *number* of shortest paths is also recorded because it is a different observable.

With Python and NumPy 2 available, run `python sector.py ../inputs/lgt49-t4-cap33.json` from this directory. [Replay code](sector.py) · [All eight steps](results.json)
