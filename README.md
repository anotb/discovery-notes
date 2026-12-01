# Discovery notes

Research notes from experiments I run with Codex. Each folder has the data sources and the code to check the result.

**A quantum circuit can overshoot the physics it simulates.** For one path in the vacuum model of Cochran et al., nine ideal steps give a probability of 1.4382%. Continuous evolution of the same starting state can approach at most 0.00223524%, however long it runs. [Figure and checkable proof](google-flux/continuum-ceiling/)

**A path through Google's hardware snapshots.** At the strongest coupling and final time in a published string-breaking experiment, 20.51% of accepted snapshots had a continuous route between the two attachment sites. Only 1.68% retained the five original links. A matched preparation without an inserted string gave 7.36% connectivity. [Measurements, controls and replay](google-flux/)

**First on QArena's BB90 board, December 1, 2026.** QArena's verifier accepted our gate schedule with 16,586 minimum-weight fault sets, down from 16,605 on the published baseline. Both schedules have circuit distance nine and use the same seven gate layers. [Official verdict](https://qarena.ai/b/bbdcirc/s/9) · [1.3 KB schedule and replay](quantum-memory/six-cycle/)

Could a different gate order reach distance ten? In one construction, each check takes its timing from one of two published schedules. We found 96 short failure examples that cover over 1.68 quadrillion distinct schedules from 48 parent pairs. Each of those schedules admits an undetected error from at most nine faults. The general question is open. [Proof and offline checker](quantum-memory/two-schedule-mixtures/)

### Can you spot an asteroid six days before its first listed observation?

[![Three Spacewatch exposures of the same patch of sky. The cyan marks follow the predicted asteroid position.](asteroid-2008-ub7/ub7.gif)](asteroid-2008-ub7/)

R. S. McMillan and Spacewatch took these three images at Kitt Peak in 2008. A faint source moves 145 arcseconds in 43 minutes. The first and last images predict its position in the middle frame within 0.37 arcseconds. If the identification holds, the observed arc of 2008 UB7 grows from 4.87 to 10.98 days. The measurements are with the archival review committee. [Images, coordinates and replay](asteroid-2008-ub7/)

### What else can you check?

| Experiment | Result | Evidence |
| --- | --- | --- |
| Lay out an offshore wind farm | On IEA Wind Task 37 case 4, repositioning the same 81 turbines raises modeled annual output by 1,851 MWh (0.0635%) over the best layout in a published eight-method comparison. | [Layouts, model and independent geometry checks](wind-layout/) |
| Measure molecular Hamiltonians | Eleven fixed readout settings recover all 630 lithium hydride observables on states with two electrons of each spin. Even its energy needs at least ten. For direct term grouping on unrestricted states, the optimal orbital order gives 100 settings for LiH and 322 for water. | [Eleven settings, proof and shot tests](pauli-readout/spin-sector/) · [LiH ordering proof](pauli-readout/orbital-order/global/) · [Water ordering proof](pauli-readout/water-order/global/) |
| Integrate on a square pyramid | Positive interior rules use 22, 30 and 41 points at degrees six, seven and eight. Published fully symmetric rules use 23, 31 and 44. Eight nodes of the 30-point rule have exact heights, radii and weights. | [Rules and interval proofs](pyramid-cubature/) · [Eight exact nodes](pyramid-cubature/degree-seven/independent/) |
| Select a median | A 5×5 image window takes 88 comparisons in 13 layers. The 58- and 60-input circuits need one fewer layer than the fastest in the comparison archive. | [All ten circuits and proofs](median-networks/) |
| Compute an eight-point Walsh–Hadamard transform | One exact circuit uses 21 adders at depth five. On the FPGA tested, the published Alman–Rao design used fewer cells and had a higher median clock estimate. | [Circuits and four-way hardware comparison](walsh-hadamard/) |
| Simulate string breaking | In a noiseless 49-link reconstruction, changing the matter-creation energy changes eight-step connectivity by at least 66.24 percentage points. Across one period the four- and eight-step curves cross at least six times. | [Curves and certified crossings](string-breaking/resonances/crossover/) · [Original-route probability](string-breaking/certified/) |
| Recover a signal from its Fourier magnitudes | For a 599-entry Paley sequence with a known center and orientation, up to 12 flipped signs can be recovered from exact autocorrelation, up to signed reversal. The proof extends to a class of primes, with a companion result for even quadratic characters. | [Proof and decoders](paley-recovery/) |
| Search for a Hadamard matrix of order 2,396 | Testing 215,281,801 normalized quintics rules out a cyclic construction with one Paley row and two additional polynomial-character rows of degree at most five. The fourth row can be any binary row. The unrestricted problem remains open. | [Coverage, witnesses and positive controls](hadamard-2396/) |
| Route light onto camera subpixels | Shifting a published silicon-nitride pattern laterally and moving its detector plane deeper raises the worst-color efficiency from 51.05% to 52.44% in simulation. The mask keeps the same 100 nm features and gaps. | [Design, archived baseline and Maxwell replay](bayer-sorter/) |
| Certify the cost of electricity dispatch | On the congested IEEE 118-bus network, 292 operating regions close 93.43% of the October 2026 uncertainty about the minimum cost. On IEEE RTS 24, $6.91/h of uncertainty remains. | [118-bus bounds and verifier](grid-bounds/ieee118-api/localization/terminal/) · [24-bus bounds](grid-bounds/rts24-api/) · [Small-angle cases](grid-bounds/) · [Congested IEEE 57](ieee57/) |
| Simplify stellarator coils | Starting from one published Proxima Fusion design, we kept the same 30 coils and currents and used 165 shape coefficients instead of 225. On a separate dense mesh, peak magnetic-field error fell from 0.9422% to 0.8239%. | [Two designs, geometry checks and scope](stellarator-coils/) |
| Cut glass with less scrap | Repacking pieces across the first and last sheets of Saint-Gobain's 247-piece X2 order leaves an extra 68 mm across a 3.21 m sheet. The original checker confirms 5.38% less waste than the pinned layout. | [Cut plan and checker](glass-cutting/) · [Upstream PR](https://github.com/fontanf/packingsolver/pull/910) |
| Schedule operating rooms | On the synthetic m28 instance, the same 587 cases on the same dates use 115 room-days instead of 122. An exact check gives 115 as the minimum. The organizers received improvements for 23 instances. | [Assignments and proof](hospital-scheduling/) |
| Change a quantum memory's gate order | For one round of a 90-qubit memory, 8,496 uniform gate orders reduce to three families that can minimize the leading probability of an undetected logical error. Each wins for a different mix of gate, idle and reset/readout noise. | [Three-family result and assumptions](quantum-memory/noise_channels.md) · [Decoder comparison](quantum-memory/) · [Upstream PR](https://github.com/Fanerst/tropidist/pull/4) |
| Design an irrigation network | One 454-pipe design beats 13 of 1,254 designs in Exeter's published Balerma reference set on both cost and resilience. The authors' hydraulic evaluator accepts all 443 junction pressures. | [Pipe diameters and evaluator](balerma/) |
| Look for missed aftershocks | Two signals after the November 28, 2026 Manhattan Beach earthquake match cataloged quakes on instruments held out of the search. Both were sent to Caltech for review. | [Waveforms and catalog checks](manhattan-beach/) |
| Check optical constants against the source | Eight glass-filter records trace back to workbooks that report more than 100% surface reflectance at 32 ultraviolet wavelengths. The proposed notes identify each affected wavelength. | [Data and upstream PR](https://github.com/polyanskiy/refractiveindex.info-database/pull/88) |

If you can reproduce a result, have an earlier reference, or find a mistake, please open an issue with the case and the source.

The [public verification log](https://github.com/anotb/discovery-notes/actions/workflows/check.yml) runs the original glass and hospital checkers and recomputes the quantum memory error coefficients from the published circuits.
