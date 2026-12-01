# Experiments with agents

I’ve been giving research agents papers I like and a follow-up question I’d like answered. The setup is a GPU at home, some CPU time, and whatever the authors put online. One of my favorite runs started with three old telescope images.

## Can you spot the asteroid?

[![Three Spacewatch exposures play in sequence. A faint dot moves between the cyan marks while the stars stay put.](asteroid-2008-ub7/ub7.gif)](asteroid-2008-ub7/)

R. S. McMillan and the Spacewatch team took these images at Kitt Peak in 2008. They span 43 minutes. Watch the dot between the cyan marks. It could be asteroid **2008 UB7**, six days before its first listed observation.

One agent followed the predicted track. Another tried thousands of deliberately wrong tracks in the same patch of sky to see how often an ordinary speck could pass for an asteroid. We left the middle image out of the fit. The positions on either side predicted where the dot would show up in that frame to within half an arcsecond. If the identification holds, the asteroid’s observed history goes from five days to eleven. The Minor Planet Center’s archival committee has the measurements. [Images and measurements](asteroid-2008-ub7/)

## Four more I’d start with

- **Where did the string go on Google’s quantum chip?** Cochran and colleagues released the individual measurements from their string-breaking experiment. We looked for paths between the two ends, including ones that wandered off the original string. In the final snapshot at the strongest coupling, the original route was intact about once in sixty accepted shots. Let the path take a detour and the ends were still connected about once in five. [Paths through the chip](google-flux/) · [The team’s paper](https://doi.org/10.1038/s41586-025-08999-9)

- **Could one more patient get surgery this month?** Uran Lajçi and Kadri Sylejmani had fit 588 operations into the competition’s four-week simulated hospital. We moved ten patients’ dates and found room for one more, with the same number of operating-room days. The surprise was that we could explain why the next patient couldn’t fit. It came down to three gaps in one surgeon’s calendar. [The schedule and the three gaps](hospital-scheduling/m28-589/) · [Organizers’ results](https://ihtc2024.github.io/ihtp/index.html)

- **How does a shell of 32 charges buckle?** David Wales and Sidika Ulker catalogued a particularly symmetric arrangement. Fowler and colleagues had worked out five ways its shortest links could flex. We let all the charges repel each other and gradually shortened the reach of the force. The shell went unstable in five directions at once. We pinned down where that happens for two different force laws. [The shell and the calculation](charged-shell/)

- **Would the wind farm still win in Dutch weather?** We moved the turbines in Thomas and colleagues’ offshore wind benchmark and edged out the best of their eight layouts. Then we ran the same model with wind measured by two buoys at Borssele. Our layout lost on the longer record. Restrict both buoys to dates they sampled together and it won at both. [The buoy experiment](wind-layout/observed-winds/) · [Original wind study](https://doi.org/10.5194/wes-8-865-2023)

## Elsewhere in the notebook

| Experiment | What we tried |
| --- | --- |
| Molecular energies | Built two lithium hydride states with different energies that look identical in ten measurement settings. One four-qubit measurement tells them apart in a single ideal shot. [States and preparation circuit](pauli-readout/spin-sector/energy/approximate/) · [Bravyi and colleagues’ model](https://arxiv.org/abs/1701.08213) · [PennyLane bond-length sweep](pauli-readout/spin-sector/energy/variance-design/geometries/shot-allocation/) |
| Quantum memory | Rearranged gates in Bin Cheng, Naixu Guo and Feng Pan’s 90-qubit memory schedule. Our schedule had 19 fewer minimum-size undetected fault patterns and took first place on QArena’s BB90 board on December 1, 2026. [Board entry](https://qarena.ai/b/bbdcirc/s/9) · [Gate order](quantum-memory/six-cycle/) |
| Quantum simulation | Found a case in the ideal model of Google’s experiment where nine digital steps make a connection over 600 times as likely as continuous evolution ever can. [Digital steps and continuous time](google-flux/continuum-ceiling/) · [A longer string](string-breaking/resonances/crossover/) |
| Fusion magnets | Simplified the shapes of 30 coils in a Proxima Fusion design. At the same currents, the simpler coils reproduced the target field a little more closely on a separate simulation grid. [Coil shapes and fields](stellarator-coils/) |
| Finite elements | Found six places to sample inside a five-node pyramid to integrate its mass and stiffness exactly, for constant material on an affine cell. Preserving every symmetry of the square base takes eight positive-weight points. [Drawing and derivation](pyramid-cubature/rational-element/) · [FEniCS demo submission](https://github.com/FEniCS/basix/pull/1141) · [Related polynomial rules](pyramid-cubature/) |
| Cutting glass | Repacked three sheets in a Saint-Gobain order for 247 pieces. The leftover strip on the last sheet came out 68 mm wider along its whole length. [Cut diagrams](glass-cutting/) · [PackingSolver submission](https://github.com/fontanf/packingsolver/pull/910) |
| Camera sensors | Shifted a silicon-nitride mask sideways and moved the detector deeper. More light reached the weakest color channel in the INVRS simulation. [Mask and optical model](bayer-sorter/) |
| Power grids | Proved the cheapest dispatch on a congested IEEE test grid rounds to $36,242 an hour, the figure PGLib had reported. On a larger grid we narrowed the remaining gap to 0.68%. [57-bus grid](ieee57/) · [118-bus grid](grid-bounds/ieee118-api/localization/terminal/) |
| Aftershocks | Picked out two signals after the Manhattan Beach earthquake that resembled known aftershocks, including on instruments we’d held out of the search. We sent them to the Southern California Earthquake Data Center for review. [Waveforms side by side](manhattan-beach/) |
| Image filters | Removed one comparison from Alexander Lehmann’s circuit for finding the median of 25 pixels. We also shortened two circuits in Bert Dobbelaere’s archive by one layer. [Circuit diagrams](median-networks/) |
| Fast transforms | Built a five-layer Walsh–Hadamard circuit. Alman and Rao’s design used fewer cells and had the better clock estimate in the FPGA tool. [Hardware comparison](walsh-hadamard/) |
| Signals and symmetry | Recovered sign flips in a 599-entry sequence from its Fourier magnitudes. The same family of sequences let us rule out one approach to an open Hadamard matrix problem. [Signal recovery](paley-recovery/) · [Matrix search](hadamard-2396/) |
| Irrigation | Sized the pipes in the Balerma network so that every grower could draw half again as much water on the same day and still have the required pressure. [Pipe layout and hydraulics](balerma/demand-envelope/) · [Exeter benchmark](balerma/) |
| Optical glass | Traced ultraviolet reflectance values above 100% back to eight entries in the source workbooks. We proposed notes identifying the affected wavelengths. [Source data and proposed edits](https://github.com/polyanskiy/refractiveindex.info-database/pull/88) |
