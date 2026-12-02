# Open problems in computational science

I work on open problems in physics, computing and engineering with teams of research agents and a GPU at home. Most projects start with a published dataset, circuit or design that I think we can get more out of.

## Some of the experiments

- **An asteroid six days before its first listed observation.** R. S. McMillan and Spacewatch took three exposures at Kitt Peak in 2008. We found a candidate for asteroid 2008 UB7 in all three. One agent followed the predicted track while another tried nearly 15,000 wrong tracks on the same images. The first and last positions predicted the middle one to within 0.37 arcseconds. I sent the measurements to the Minor Planet Center for review. [Images and astrometry](asteroid-2008-ub7/)

- **A second decoder for Google’s Willow experiment.** Lacroix and colleagues released the measurements and AlphaQubit predictions from their quantum memory experiment. We published our fitted model before opening the last batch of shots. On the 3.9 million distance-three shots at the durations in their figure, adding our decoder to AlphaQubit produced 4,699 fewer wrong answers. Fitted error fell from 1.697% to 1.677% per cycle. [Model, measurements and independent replay](quantum-memory/willow-d3-decoder/)

- **The 589th patient.** Uran Lajçi and Kadri Sylejmani scheduled 588 operations in the four-week m28 hospital benchmark. We kept every patient, moved ten dates and admitted one more person using the same operating-room days. Then we proved 590 was impossible. Three gaps in one surgeon’s calendar account for the limit. The competition organizers also listed two of our other schedules, i17 and i19, as best known. [Organizers’ table](https://ihtc2024.github.io/ihtp/index.html) · [Schedule and proof](hospital-scheduling/m28-589/)

- **Two warming curves that agree for 150 years.** Using Maria Rugenstein’s LongRunMIP archive, we constructed pairs of responses for ten simulations of a sudden CO₂ quadrupling. The two curves in each pair agree with each other to within 0.01 K in every one of the first 150 annual means and eventually reach the same temperature. Around year 1,000, they can be 1.70 K apart. [The curves against the simulations](climate-response/)

- **How much can shaping the current lower the peak temperature?** We compared steady current with a pulse tailored to a device’s cooling response. In a linear thermal model with resistive heating, we proved that even the best pulse can lower the peak temperature rise by at most 19.62% for the same charge and deadline. One very fast cooling mode and one very slow one approach the limit. [Proof and extremal network](thermal-scheduling/constant-current/)

[![Three Spacewatch exposures blink in sequence. A faint dot moves between the cyan marks while the stars stay fixed.](asteroid-2008-ub7/ub7.gif)](asteroid-2008-ub7/)

*The cyan marks follow the predicted position of 2008 UB7 over 43 minutes. The lower panel subtracts the stationary sky. Images by R. S. McMillan and Spacewatch.*

## Results by field

### Quantum computing

| Problem | Result |
| --- | --- |
| Quantum error correction | **First on QArena’s BB90 leaderboard on December 1, 2026.** Starting from Bin Cheng, Naixu Guo and Feng Pan’s seven-layer schedule, we changed the timing of the gates. The circuit kept distance nine and had 19 fewer minimum-size undetected fault patterns. [Official entry](https://qarena.ai/b/bbdcirc/s/9) · [Schedule and counts](quantum-memory/six-cycle/) · [Willow decoder comparison](quantum-memory/willow-disagreements/) |
| Decoding Willow hardware | On 240,000 held-out distance-five colour-code shots, we used nine checks to break disagreements between two Tesseract decoders. We made 181 fewer wrong calls than Google’s calibrated Tesseract. On six million shots from an earlier experiment, the same rule made 10,944 fewer errors than calibrated Simplex. [Decisions and raw-data replay](quantum-memory/willow-color-decoder/) |
| Quantum memory design | We tried every way to double the check graph of IBM’s 72-qubit memory while preserving its six couplings per check. Of 512 wirings, six reproduced IBM’s Gross code up to relabeling. Every other wiring admits an undetectable error on eight qubits or fewer. [Constructions, witnesses and independent replay](quantum-memory/gross-double-covers/) |
| Quantum simulation | In Cochran and colleagues’ string-breaking experiment, the original route survived in about one in sixty accepted shots at the strongest coupling and final time. The charges stayed connected by some route in about one in five. In an ideal version of the experiment, nine digital time steps made a connection over 600 times as likely as continuous evolution could ever make it. [Chip measurements](google-flux/) · [Resonance scan](google-flux/resonance-scan/) · [Continuous-time bound](google-flux/continuum-ceiling/) · [49-link model](string-breaking/resonances/crossover/) · [Original paper](https://doi.org/10.1038/s41586-025-08999-9) |
| Quantum chemistry | One tilted measurement basis reads the energy of a 20-qubit hydrogen chloride model throughout its neutral spin sector. The minimum with local Pauli axes is four. For full tomography of a register with two electrons in four or more orbitals, the minimum is six product bases, regardless of orbital count. [Hydrogen chloride and shot costs](pauli-readout/hcl-one-setting/) · [Two-electron tomography](pauli-readout/two-particle-tomography/) · [Earlier lithium hydride and water experiments](pauli-readout/) |
| Lithium hydride and water | For Bravyi and colleagues’ lithium hydride model in a fixed electron sector, we proved that the minimum is **eleven local measurement settings** for exact energy, or **ten** at the usual chemical-accuracy tolerance, given ideal measurement probabilities. For their water model, reordering the orbitals cut the settings needed to read all its terms from 356 to 322. We proved that no orbital order uses fewer. [Lithium hydride](pauli-readout/spin-sector/energy/approximate/) · [Water](pauli-readout/water-order/) · [Original models](https://arxiv.org/abs/1701.08213) |
| Molecular measurement noise | Across all 42 lithium hydride bond lengths in PennyLane’s archive, our 32-setting design gave 47–61% lower variance than the 131-setting reference. Both estimates used the same budget of one million ideal shots, optimally allocated for each design. [Bond-length comparison](pauli-readout/spin-sector/energy/variance-design/geometries/shot-allocation/) |

[![Corrections and new errors across the 90 runs of the primary Willow decoder comparison.](quantum-memory/willow-d3-decoder/by-run.png)](quantum-memory/willow-d3-decoder/)

[![Three measured patterns. The endpoints are joined along the original U-shaped path, joined along another path, or disconnected. The three groups represent 1.68%, 18.83% and 79.49% of accepted shots.](google-flux/measured-paths.png)](google-flux/)

*The dark dots are the two ends. Each panel shows the most common measured pattern in its group. The percentages give the whole group’s share, averaged across the 30 circuit compilations. Adapted from [Cochran and colleagues’ measurements](https://doi.org/10.5281/zenodo.15008487) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).*

### Physics, climate and energy

| Problem | Result |
| --- | --- |
| Frustrated quantum magnets | We raised the proven energy floor for the spin-½ pyrochlore Heisenberg antiferromagnet from −0.545990 to −0.5458397865 in units of exchange energy per spin. Two independent calculations checked the same rational bound for the infinite lattice. A separate energy witness proves the ground state has entanglement depth of at least eight. [Energy bound](pyrochlore/) · [Entanglement witness](pyrochlore/entanglement-depth/) |
| Charged shells | Wales and Ulker catalogued this arrangement of 32 charges on a sphere. Fowler and colleagues found five ways the shortest links can flex. We included all 496 pairwise forces and proved that the shell buckles in five directions at once as the repulsion gets shorter in range. Just beyond the transition the preferred shapes form a mirror pair for both screened Coulomb and inverse-power repulsion. [Critical values](charged-shell/) · [Left- and right-handed branches](charged-shell/critical/) |
| Fusion magnets | On one Proxima Fusion benchmark design, we described the same 30 coils with 165 shape coefficients instead of 225. With the currents held fixed, peak field error on a separate simulation grid fell from 0.94% to 0.82%. On the shorter design, trimming the currents improved a resonant-orbit metric but sent more field lines outside the target surface. [Coil shapes](stellarator-coils/) · [Field-line experiment](stellarator-coils/vacuum-topology/) |
| Long-term warming | We published our ranges before opening the late temperatures from ten LongRunMIP simulations. All ten year-1,000 means fell inside. The median range was 7.39 K wide. Constraining the constructed curves to share an equilibrium still left differences above 1 K in seven of ten cases. [Curves, held-out simulations and certificates](climate-response/) |
| Offshore wind | Thomas and colleagues compared eight layouts for an 81-turbine wind farm. We found a layout that beats their best at every wind direction under the study’s wind-speed assumptions. A different layout gained more on the original benchmark, then lost on the longer of two Dutch buoy records. [All-direction result](wind-layout/continuous-directions/) · [Buoy experiment](wind-layout/observed-winds/) · [Discussion with the lead author](https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop/issues/1#issuecomment-7317023363) |
| Thermal scheduling | When a device has one unknown cooling time, even the best current chosen in advance costs 10.306% in peak temperature rise in the worst case, compared with knowing that cooling time. A simple taper comes within 0.070 percentage points of the optimum. [Waveforms and proof](thermal-scheduling/) · [Sharp 24.4113% bound for constant current](thermal-scheduling/constant-current/) |
| Battery charging | Among the 224 ten-minute protocols in Attia et al., starting with the 5.2C stage gives a unique schedule whose worst modeled peak-temperature penalty stays below 8.79% across the thermal networks studied. Restoring the excluded constant-current schedule changes the winner. [Protocols, thermal bounds and measured-lifetime comparison](battery-fast-charge/) |

[![A shell of 32 charges deforms in one of five unstable directions. The dot on the energy curve drops as the shell moves either way from symmetry.](charged-shell/shell-mode.gif)](charged-shell/)

*One of the five buckling modes at screening strength κ = 50. The drawing exaggerates the motion sixfold. The curve shows the calculated energy at the angles on the axis.*

### Engineering and operations research

| Problem | Result |
| --- | --- |
| Industrial glass cutting | **PackingSolver merged our layout as its best known for Saint-Gobain’s X2 order.** We cut the same 247 pieces from the same eight sheets with 5.38% less waste than its previous layout. The last sheet yielded a reusable strip almost a metre wide. [Cut diagrams](glass-cutting/) · [Maintainer’s verification](https://github.com/fontanf/packingsolver/pull/910#issuecomment-7319452419) |
| Hospital timetabling | The IHTP organizers published two of our schedules in their December 1 best-known results, for instances **i17 and i19**. We also proved the 589-patient maximum for m28. [Organizers’ table](https://ihtc2024.github.io/ihtp/index.html) · [Schedules](hospital-scheduling/) |
| Power grids | We proved that the cheapest dispatch on PGLib’s congested IEEE 57-bus test grid rounds to **$36,242 an hour**, the figure the library had reported. On its 118-bus case we narrowed the gap between the proven floor and a feasible dispatch to 0.68%. [57-bus proof](ieee57/) · [118-bus bounds](grid-bounds/ieee118-api/localization/terminal/) |
| Irrigation | We sized 454 pipes in the Balerma model so all 442 outlets can draw up to 50% more water, in any combination, while every junction meets its pressure requirement. A separate design improved both cost and resilience against 13 entries in Exeter’s archived reference set. [Pressure guarantee](balerma/demand-envelope/) · [Exeter comparison](balerma/) |
| Finite elements | Six sample points exactly integrate the mass and stiffness of a five-node pyramid on an affine cell with constant material. We constructed the six-point rule and proved five cannot work. Keeping all the symmetries of the square base takes eight positive-weight points. In one distorted cell, four-point integration missed 26.48% of the energy in the most affected field. In a full pipe simulation the same rule changed conductance by just 0.081 parts per million. [Affine rule](pyramid-cubature/rational-element/) · [Related polynomial rules](pyramid-cubature/) · [Warped cells and heat flow](pyramid-cubature/warped-element/) |
| Camera sensors | A sideways shift of the mask and a deeper detector raised the weakest color channel’s simulated collection efficiency from 51.05% to 52.44%. The baseline was the best entry in the INVRS archive with features and gaps of at least 100 nm. [Optical design and archived scores](bayer-sorter/) |
| Optical glass data | We traced ultraviolet reflectance readings above 100% to eight ISUZU filter-glass workbooks and proposed adding notes on the 32 affected wavelengths. [Source comparison and proposed correction](https://github.com/polyanskiy/refractiveindex.info-database/pull/88) |

### Algorithms and signals

| Problem | Result |
| --- | --- |
| Fast matrix multiplication | DeepMind multiplied 4×4 complex matrices in 48 products. Building on rational formulas from Dumas, Pernet and Sedoglavic, we changed which formula each recursive call uses. At 16×16, a mixed formula lowers the error-growth factor from 458.27 for repeated use of Chen’s formula to 434.89, with the same 2,304 products. [Exact construction and floating-point comparisons](matrix-multiplication/alphaevolve-stability/) |
| Image filters | **Nine of our ten median circuits made Bert Dobbelaere’s catalogue.** For a 5×5 image window, we brought Alexander Lehmann’s 89 comparisons down to 88 at the same depth. Dobbelaere verified all ten. Samuel Shapley improved the 55-input case again. [Circuits](median-networks/) · [Catalogue decision](https://github.com/bertdobbelaere/SorterHunter/pull/19#issuecomment-7325040323) |
| Fast transforms | We built an eight-point Walsh–Hadamard transform with 21 adders in five layers. On the FPGA toolchain we tested, Alman and Rao’s published circuit used fewer cells and had a higher estimated clock speed. [Circuit and hardware comparison](walsh-hadamard/) |
| Signal recovery | We proved that Fourier magnitudes locate up to 12 sign flips in a particular 599-entry sequence, up to its inherent symmetry. A related search ruled out one family of constructions for the open Hadamard matrix of order 2,396. [Decoder](paley-recovery/) · [Matrix search](hadamard-2396/) |
| Seismology | We picked out two candidate aftershocks of the Manhattan Beach earthquake. Both signals resembled known events on instruments held out of the search. We sent the waveforms to the Southern California Earthquake Data Center for review. [Candidate and reference waveforms](manhattan-beach/) |

Original work in this repository is available under the [Apache License 2.0](LICENSE), except where an experiment specifies other terms. Third-party code, data and images retain their source licenses.

Rahil Banthia
