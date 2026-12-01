# Experiments with agents

I’ve been seeing how far I can get with research agents, a GPU at home, and the data people publish alongside their papers. I like giving the agents different jobs. On the asteroid search, one followed a faint dot through old telescope images. Another tried thousands of deliberately wrong tracks across the same sky to see what else could pass for an asteroid.

## Five experiments I’d start with

- **Can you spot an asteroid six days before its first listed observation?** R. S. McMillan and the Spacewatch team photographed this patch of sky in 2008. We found a candidate for asteroid 2008 UB7 in three of their exposures. The first and last positions predicted where the dot would be in the middle image. If the identification holds, its observed history grows from five days to eleven. The measurements are with the Minor Planet Center’s archival review committee. [The three images](asteroid-2008-ub7/)

- **Two quantum states that look exactly alike.** In Bravyi and colleagues’ lithium hydride model, we found two states with different energies that give identical odds for every possible outcome in ten ways of measuring the qubits. Switch to one particular four-qubit measurement and a single ideal shot tells you which state you have. There’s a short circuit for preparing both. [The states and the circuit](pauli-readout/spin-sector/energy/approximate/) · [Original paper](https://arxiv.org/abs/1701.08213)

- **Where did the string go on Google’s quantum chip?** Cochran and colleagues released the individual measurements from their string-breaking experiment. We traced paths through those snapshots. At the strongest coupling in their final snapshot, the original five-link route survived in about one in sixty accepted shots. The ends were still connected by some route in about one in five. [Paths through the data](google-flux/) · [The team’s Nature paper](https://doi.org/10.1038/s41586-025-08999-9)

- **Can one more patient get an operating slot this month?** Uran Lajçi and Kadri Sylejmani’s schedule for a four-week synthetic hospital fit 588 operations. We kept every patient and found room for one more using the same 114 operating-room days. Ten people’s dates moved. Three gaps in one surgeon’s calendar explain why a 590th operation is impossible, however you rearrange the cases. [The schedule and the argument](hospital-scheduling/m28-589/) · [Organizers’ results](https://ihtc2024.github.io/ihtp/index.html)

- **What happens to the winning wind farm when you use the local weather?** Moving the same 81 turbines around gave us a layout that beat the best of eight in Thomas and colleagues’ IEA wind study. Then we fed their model wind measurements from two Borssele buoys published by the Netherlands Enterprise Agency. Our layout lost on the longer record. On the dates both buoys sampled, it won at both sites. [The buoy experiment](wind-layout/observed-winds/) · [Original wind study](https://doi.org/10.5194/wes-8-865-2023)

[![Three Spacewatch images blink in sequence. A faint dot moves between the cyan marks while the stars stay put.](asteroid-2008-ub7/ub7.gif)](asteroid-2008-ub7/)

*The Spacewatch exposures span 43 minutes. The cyan marks follow the predicted position of 2008 UB7. The lower panel subtracts the stationary sky. Images by R. S. McMillan and Spacewatch.*

## The rest of the notebook

| Experiment | What came out of it |
| --- | --- |
| Quantum memory | Changing the gate order in Bin Cheng, Naixu Guo and Feng Pan’s 90-qubit memory schedule removed 19 of its smallest undetected failure patterns. The schedule took first on QArena’s BB90 board on December 1, 2026. [Official entry](https://qarena.ai/b/bbdcirc/s/9) · [Gate schedule](quantum-memory/six-cycle/) |
| Reading molecular energies | In the LiH model’s fixed electron sector, ten measurement settings suffice at the usual numerical target for chemistry. Exact energies take eleven. A separate 32-setting design beat a 131-setting reference on sampling precision across all 42 bond lengths in PennyLane’s archive. [Why ten and eleven](pauli-readout/spin-sector/energy/approximate/) · [Bond-length sweep](pauli-readout/spin-sector/energy/variance-design/geometries/shot-allocation/) |
| Quantum simulation | Nine digital steps in one ideal version of the Google experiment made a connection over 600 times as likely as continuous evolution could ever make it. A second experiment followed a string across a 49-link model. [Digital versus continuous evolution](google-flux/continuum-ceiling/) · [49-link model](string-breaking/resonances/crossover/) |
| Fusion magnets | We simplified the shapes of 30 coils in a Proxima Fusion design. The currents stayed the same, and the simpler coils reproduced the target field a little more closely on a separate simulation grid. [Coil shapes and fields](stellarator-coils/) |
| Cutting glass | Saint-Gobain’s order called for 247 pieces. Repacking three sheets left a reusable strip 68 mm wider across the full last sheet. [Cut diagrams](glass-cutting/) · [PackingSolver submission](https://github.com/fontanf/packingsolver/pull/910) |
| Camera pixels | A small sideways shift of the silicon-nitride mask and a deeper detector improved the weakest color channel in a published INVRS camera simulation. [Mask and optical simulation](bayer-sorter/) |
| Power grids | How much cheaper could dispatching power possibly get? On the congested IEEE 118-bus case, we brought the provable floor to within 0.68% of the cost of a feasible dispatch. [Grid and cost bounds](grid-bounds/ieee118-api/localization/terminal/) |
| Aftershocks | Two signals after the Manhattan Beach earthquake resembled known aftershocks, including on instruments held out of the search. We sent both to the Southern California Earthquake Data Center for review. [Waveforms](manhattan-beach/) |
| Numerical integration | Diallo and Worku published formulas for integrating over a pyramid. Giving up some symmetry let us do the same integrals with fewer sample points at three polynomial degrees. [Formulas and sample points](pyramid-cubature/) · [Quadrature Rules submission](https://github.com/quadraturerules/quadraturerules/pull/137) |
| Median filters | A 5×5 image filter can pick its median in 88 comparisons. We also shortened two of the fastest circuits in Bert Dobbelaere’s median-network archive by one layer. [Circuits and comparisons](median-networks/) |
| Fast transforms | We built a five-layer Walsh–Hadamard circuit and compared it on an FPGA design tool. Alman and Rao’s published design used fewer cells and had the better clock estimate. [Circuit and hardware comparison](walsh-hadamard/) |
| Signals and symmetry | We recovered flipped signs from the Fourier magnitudes of a 599-entry sequence. A related search ruled out one family of constructions for the open Hadamard matrix of order 2,396. [Signal recovery](paley-recovery/) · [Matrix search](hadamard-2396/) |
| Irrigation | What if every grower needs more water on the same day? One pipe design for the Balerma benchmark keeps all the outlets above their required pressure even when each asks for 50% more. [Pipe choices and hydraulics](balerma/demand-envelope/) · [Earlier Exeter comparison](balerma/) |
| Optical data | Following eight filter-glass entries back to their source workbooks turned up ultraviolet reflectance values above 100%. We proposed notes on the affected wavelengths. [Source comparison and proposed corrections](https://github.com/polyanskiy/refractiveindex.info-database/pull/88) |
