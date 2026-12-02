# Open problems in computational science

I use teams of research agents and a GPU at home to work on open problems in quantum computing, physics, scheduling and engineering.

## Some of the experiments

- **Can you spot the asteroid six days before its first listed observation?** R. S. McMillan and Spacewatch took these three exposures at Kitt Peak in 2008. We found a candidate for asteroid 2008 UB7 in all three. One agent followed the predicted track. Another tried nearly 15,000 wrong tracks through the same images. The first and last positions predicted the dot in the middle frame to within half an arcsecond. I sent the measurements to the Minor Planet Center for review. [The three images and astrometry](asteroid-2008-ub7/)

  [![Three Spacewatch exposures blink in sequence. A faint dot moves between the cyan marks while the stars stay fixed.](asteroid-2008-ub7/ub7.gif)](asteroid-2008-ub7/)

  *The cyan marks follow the predicted position of 2008 UB7 over 43 minutes. The lower panel subtracts the stationary sky. Images by R. S. McMillan and Spacewatch.*

- **How many patients can get surgery in four weeks?** Uran Lajçi and Kadri Sylejmani scheduled 588 operations for m28, a simulated hospital in the Integrated Healthcare Timetabling Competition. We kept all 588 patients, moved ten dates and admitted one more person without booking any more operating-room days. Then we proved that 589 is the most anyone can fit. Three gaps in one surgeon’s calendar account for the limit. [Schedule and proof](hospital-scheduling/m28-589/)

- **Where did the string go on Google’s quantum chip?** Cochran and colleagues released individual measurements from their string-breaking experiment. We traced the occupied links in each shot. At the strongest coupling and final measurement time, the original route survived in about one in sixty accepted shots. The ends were still connected by *some* route in about one in five. [Paths through the chip](google-flux/) · [The team’s Nature paper](https://doi.org/10.1038/s41586-025-08999-9)

  [![Three measured patterns. The endpoints are joined along the original U-shaped path, joined along another path, or disconnected. The three groups represent 1.68%, 18.83% and 79.49% of accepted shots.](google-flux/measured-paths.png)](google-flux/)

  *The dark dots are the two ends. Each panel shows the most common measured pattern in its group. The percentages give the whole group’s share, averaged across the 30 circuit compilations. Adapted from [Cochran and colleagues’ measurements](https://doi.org/10.5281/zenodo.15008487) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).*

- **When does a shell of 32 charges buckle?** David Wales and Sidika Ulker catalogued this arrangement on a sphere. Fowler and colleagues identified five ways its shortest links can flex. We included the forces between all 496 pairs and proved that, as the repulsion gets shorter in range, the shell loses stability in five directions at once. We found the transition for both screened Coulomb and power-law repulsion. [Critical values and proof](charged-shell/)

  [![A shell of 32 charges deforms in one of five unstable directions. The dot on the energy curve drops as the shell moves either way from symmetry.](charged-shell/shell-mode.gif)](charged-shell/)

  *One of the five buckling modes at screening strength κ = 50. The drawing exaggerates the motion sixfold. The curve shows the calculated energy at the angles on the axis.*

- **Can a wind farm beat the published layout from every direction?** Thomas and colleagues compared eight ways to place 81 offshore turbines. We found a layout that beats their best for every wind direction under the study’s wind-speed assumptions. A different layout gave a bigger gain on the original benchmark, then lost on the longer of two Dutch buoy records. [All-direction result](wind-layout/continuous-directions/) · [Buoy experiment](wind-layout/observed-winds/) · [Discussion with the study’s lead author](https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop/issues/1#issuecomment-7317023363)

## Results by field

| Problem | Result |
| --- | --- |
| Quantum error correction | **First on QArena’s BB90 leaderboard on December 1, 2026.** Starting from Bin Cheng, Naixu Guo and Feng Pan’s seven-layer schedule, we changed the timing of the gates. The circuit kept distance nine and had 19 fewer minimum-size undetected fault patterns. [Official entry](https://qarena.ai/b/bbdcirc/s/9) · [Schedule and counts](quantum-memory/six-cycle/) |
| Quantum memory design | We tried every way to double the check graph of IBM’s 72-qubit memory while preserving its six couplings per check. Of 512 wirings, six reproduced IBM’s Gross code up to relabeling. Every other wiring admits an undetectable error on eight qubits or fewer. [Constructions, witnesses and independent replay](quantum-memory/gross-double-covers/) |
| Industrial glass cutting | **PackingSolver merged our layout as its best known for Saint-Gobain’s X2 order.** We cut the same 247 pieces from the same eight sheets with 5.38% less waste than its previous layout. The last sheet yielded a reusable strip almost a metre wide. [Cut diagrams](glass-cutting/) · [Maintainer’s verification](https://github.com/fontanf/packingsolver/pull/910#issuecomment-7319452419) |
| Image filters | **Nine of our ten median circuits made Bert Dobbelaere’s catalogue.** For a 5×5 image window, we brought Alexander Lehmann’s 89 comparisons down to 88 at the same depth. Dobbelaere verified all ten. Samuel Shapley improved the 55-input case again. [Circuits](median-networks/) · [Catalogue decision](https://github.com/bertdobbelaere/SorterHunter/pull/19#issuecomment-7325040323) |
| Hospital timetabling | The IHTP organizers published two of our schedules in their December 1 best-known results, for instances **i17 and i19**. The 589-patient proof above concerns a third instance, m28. [Organizers’ table](https://ihtc2024.github.io/ihtp/index.html) · [Schedules](hospital-scheduling/) |
| Quantum chemistry | For Bravyi and colleagues’ lithium hydride model in a fixed electron sector, we proved that the minimum is **eleven local measurement settings** for exact energy, or **ten** at the usual chemical-accuracy tolerance, given ideal measurement probabilities. For their water model, reordering the orbitals cut the settings needed to read all its terms from 356 to 322. We proved that no orbital order uses fewer. [Lithium hydride](pauli-readout/spin-sector/energy/approximate/) · [Water](pauli-readout/water-order/) · [Original models](https://arxiv.org/abs/1701.08213) |
| Molecular measurement noise | Across all 42 lithium hydride bond lengths in PennyLane’s archive, our 32-setting design gave 47–61% lower variance than the 131-setting reference. Both estimates used the same budget of one million ideal shots, optimally allocated for each design. [Bond-length comparison](pauli-readout/spin-sector/energy/variance-design/geometries/shot-allocation/) |
| Quantum simulation | In one ideal version of Google’s string experiment, nine digital time steps make a connection over 600 times as likely as continuous evolution can ever make it, however long you wait. [Digital circuit and continuous-time bound](google-flux/continuum-ceiling/) · [A 49-link model](string-breaking/resonances/crossover/) |
| Fusion magnets | On one Proxima Fusion benchmark design, we described the same 30 coils with 165 shape coefficients instead of 225. With the currents held fixed, peak field error on a separate simulation grid fell from 0.94% to 0.82%. [Coil shapes and field comparison](stellarator-coils/) |
| Finite elements | Six sample points exactly integrate the mass and stiffness of a five-node pyramid on an affine cell with constant material. We constructed the six-point rule and proved five cannot work. Keeping all the symmetries of the square base takes eight positive-weight points. [Drawing, rule and proof](pyramid-cubature/rational-element/) · [Related polynomial rules](pyramid-cubature/) |
| Camera sensors | A sideways shift of the mask and a deeper detector raised the weakest color channel’s simulated collection efficiency from 51.05% to 52.44%. The baseline was the best entry in the INVRS archive with features and gaps of at least 100 nm. [Optical design and archived scores](bayer-sorter/) |
| Power grids | We proved that the cheapest dispatch on PGLib’s congested IEEE 57-bus test grid rounds to **$36,242 an hour**, the figure the library had reported. On its 118-bus case we narrowed the gap between the proven floor and a feasible dispatch to 0.68%. [57-bus proof](ieee57/) · [118-bus bounds](grid-bounds/ieee118-api/localization/terminal/) |
| Irrigation | We sized 454 pipes in the Balerma model so all 442 outlets can draw up to 50% more water, in any combination, while every junction meets its pressure requirement. A separate design improved both cost and resilience against 13 entries in Exeter’s archived reference set. [Pressure guarantee](balerma/demand-envelope/) · [Exeter comparison](balerma/) |
| Seismology | We picked out two candidate aftershocks of the Manhattan Beach earthquake. Both signals resembled known events on instruments held out of the search. We sent the waveforms to the Southern California Earthquake Data Center for review. [Candidate and reference waveforms](manhattan-beach/) |
| Signal recovery | We proved that Fourier magnitudes locate up to 12 sign flips in a particular 599-entry sequence, up to its inherent symmetry. A related search ruled out one family of constructions for the open Hadamard matrix of order 2,396. [Decoder](paley-recovery/) · [Matrix search](hadamard-2396/) |
| Fast transforms | We built an eight-point Walsh–Hadamard transform with 21 adders in five layers. On the FPGA toolchain we tested, Alman and Rao’s published circuit used fewer cells and had a higher estimated clock speed. [Circuit and hardware comparison](walsh-hadamard/) |
| Optical glass data | We traced ultraviolet reflectance readings above 100% to eight ISUZU filter-glass workbooks and proposed adding notes on the 32 affected wavelengths. [Source comparison and proposed correction](https://github.com/polyanskiy/refractiveindex.info-database/pull/88) |

Original work in this repository is available under the [Apache License 2.0](LICENSE), except where an experiment specifies other terms. Third-party code, data and images retain their source licenses.

Rahil Banthia
