# Open problems in mathematics and computational science

I use research agents and GPUs to work on open problems in mathematics, SAT solving, quantum computing, physics, scheduling and engineering.

## Some of the experiments

- **What fraction of integers can we prove reach 1 under Collatz?** Kenny Lau proved, and Axiom Math formalized, that at least 1 in every 2^2^2^163 odd integers reach 1 within 10.46 log n steps. We brought the top of that tower down to 72. A multi-step backward seed, a smaller conductor, an exact GPU computation and an explicit form of Vinogradov's method each shrink one level of the argument. The best bound with a complete Lean 4 proof is 1 in 2^2^2^87. [How the exponent comes down](mathematics-and-sat/collatz-density.md) · [Paper and proofs](https://github.com/anotb/collatz-density)

- **Erdős #388 (1976).** Multiply the integers from 8 through 14 and you get 17,297,280. Multiply 63 through 66 and you get it again. How often can two disjoint runs of at least four consecutive positive integers have the same product? We proved there are **only finitely many pairs**, even when both lengths are free to vary. [Where the 11 and the 13 go](mathematics-and-sat/erdos-388.md)

- **Erdős #730 (1975).** Take the middle number in each even row of Pascal’s triangle. Erdős, Graham, Ruzsa and Straus asked whether infinitely many pairs have exactly the same prime divisors. Liam Price proved that they do. We proved this for **arbitrarily long runs of consecutive terms**. For each fixed length, a positive fraction of starting positions work. [From pairs to runs](mathematics-and-sat/central-binomial-runs.md)

- **Hickerson’s conjecture (Erdős #373).** The identity 10! = 7! · 6! is one of just four ways to write a factorial *n*! as a product of factorials from 2! to (*n* − 2)!, ignoring order. Chufeng Xiao proved the list complete. We proved that one bound limits every argument even with arbitrarily many factors on both sides, provided each argument on the left exceeds every argument on the right by at least two. [The five primitive identities through 128](mathematics-and-sat/erdos-373.md)

- **Erdős #687 and Jacobsthal’s function (#970).** For each prime up to *x*, cross out one remainder class. Erdős asked how long a stretch of integers you can erase. Our bound on how many numbers must survive improves an estimate of Banks, Ford and Tao by a factor that grows without limit. The near-linear bound in #687 remains open. [What the sieve leaves behind](mathematics-and-sat/erdos-687.md)

- **Can symmetry lead to a 47-product algorithm for 4×4 matrices?** DeepMind’s AlphaEvolve multiplies 4×4 complex matrices in 48 products. We proved that algorithms with the standard four-dimensional A₅ symmetry need at least 48, closing this family in the search for 47. The computer-assisted proof combines exact algebra with Lean-checked components. Whether 47 products suffice without that symmetry remains open. [The symmetry obstruction](mathematics-and-sat/a5-matrix-multiplication.md)

- **Can a SAT solver recover the conflicts hidden in a timetable?** If five exams all clash and only four slots are available, no timetable exists. Our `color-clique` solver finds that kind of conflict after it has been translated into Boolean clauses, then writes a checkable proof. On the 2026 SAT Competition’s 25 graph-coloring inputs, it proved **24 impossible**, versus **12** for the Main winner on the same machine. Each solver had six seconds per problem; proofs were checked afterward. [Solver and comparison](mathematics-and-sat/sat-solving.md)

- **Did Spacewatch see asteroid 2008 UB7 six days earlier?** We found a moving dot in three Kitt Peak exposures taken by R. S. McMillan and Spacewatch in 2008. One agent followed the asteroid’s predicted track while another tested nearly 15,000 wrong tracks on the same images. The first and last positions predicted the middle one to within 0.37 arcseconds. If confirmed, the images would extend the asteroid’s observed arc from 4.87 to 10.98 days. I sent the measurements to the Minor Planet Center for review. [Images and astrometry](asteroid-2008-ub7/)

  [![Three Spacewatch exposures blink in sequence. A faint dot moves between the cyan marks while the stars stay fixed.](asteroid-2008-ub7/ub7.gif)](asteroid-2008-ub7/)

  *The cyan marks follow the predicted position of 2008 UB7 over 43 minutes. The lower panel subtracts the stationary sky. Images by R. S. McMillan and Spacewatch.*

- **Can we recover more of the bits stored on Google’s Willow chip?** Lacroix and colleagues released the error checks Willow recorded while storing a logical bit, along with AlphaQubit’s prediction for each trial. We trained a second decoder to decide when to flip that prediction. Reading the same measurements, we got **4,699 more bits right** across the 3.9 million held-out trials in the paper’s distance-three comparison. [The Willow experiment](quantum-memory/willow-d3-decoder/)

  [![Correct calls when our decoder and AlphaQubit disagreed, with the net gain below. Our decoder gained bits at 12 of 13 run lengths.](quantum-memory/willow-d3-decoder/alphaqubit-comparison.png)](quantum-memory/willow-d3-decoder/)

  *Our decoder made 20 more mistakes at five cycles and 790 fewer at 29 cycles.*

- **Can a hospital fit more surgery into the same operating-room schedule?** Uran Lajçi and Kadri Sylejmani had scheduled 588 patients in the four-week m28 hospital benchmark. We moved ten surgery dates and found room for one more patient without dropping anyone or using an extra operating-room day. We also proved that 589 is the most the hospital can admit under those rules. Three gaps in one surgeon’s calendar decide it. The competition organizers listed two of our other schedules, i17 and i19, as best known. [Schedule and proof](hospital-scheduling/m28-589/) · [Organizers’ table](https://ihtc2024.github.io/ihtp/index.html)

- **Can the same glass order be cut with less waste?** Saint-Gobain’s X2 benchmark calls for 247 pieces cut from eight sheets. We changed the cuts on just three sheets and reduced waste by 5.38% against PackingSolver’s previous best layout. The reusable strip on the last sheet grew from 922 to 990 mm. PackingSolver’s maintainer checked every cut and merged our layout as the repository’s best known for X2. [Cut layouts](glass-cutting/) · [Maintainer’s verification](https://github.com/fontanf/packingsolver/pull/910#issuecomment-7319452419)

- **Can a different current pulse keep a device cooler?** Suppose the charge and the time available are fixed. We proved that even a pulse tailored to the device can lower its peak temperature rise by at most 19.62% compared with steady current, in a linear model of resistive heating with any positive mix of cooling times. A device with one very fast cooling mode and one very slow one approaches that limit. [The sharp bound](thermal-scheduling/constant-current/)

## Results by field

### Mathematics and SAT solving

[Explore the mathematics and SAT notes](mathematics-and-sat/) for the questions, arguments and links to the full papers, formal proofs and code.

| Problem | Result |
| --- | --- |
| Explicit Collatz density | At least 1 in 2^2^2^72 odd integers reach 1 within 10.46 log n steps, improving Kenny Lau's 1 in 2^2^2^163 (formalized in Lean by Axiom Math). The best bound with a complete Lean 4 proof is 1 in 2^2^2^87, and Lean proofs also cover 116 and 156. All are unconditional. [How the exponent comes down](mathematics-and-sat/collatz-density.md) · [Paper, scripts and Lean packages](https://github.com/anotb/collatz-density) |
| Erdős #388 · Equal products | Fix any positive rational ratio between the products of two disjoint runs of consecutive positive integers. We proved that only finitely many pairs work if each run has at least three terms. Allow two terms and the ratio 4 occurs infinitely often. [Why three matters](mathematics-and-sat/erdos-388.md) |
| Singmaster’s conjecture and Erdős #849 | Two estimates from #388 gave us another proof that there’s a uniform limit on how often an integer greater than one can appear in Pascal’s triangle. In a separate search from 2 through 10<sup>120</sup>, only 3003 appeared more than six times. [All eight copies](mathematics-and-sat/erdos-849.md) |
| Erdős #730 · Central binomial coefficients | Runs of any fixed length with identical prime divisors start on a set of positive lower density in every arithmetic progression. We also classified which patterns of inclusion occur with positive lower density. [The theorem and a run of seven](mathematics-and-sat/central-binomial-runs.md) |
| Hickerson’s conjecture (Erdős #373) | In 10! = 7! · 6!, the argument on the left exceeds both on the right by at least two. Keep that gap and allow any number of factorials on either side. We proved that one absolute bound limits every argument and found exactly five primitive identities through 128. [The identities and the general bound](mathematics-and-sat/erdos-373.md) |
| Erdős #687 and #970 · Prime coverings | Improved the lower bound for the minimum number of survivors in the Banks–Ford–Tao sieve by a factor of order log log *y*. Our count for arbitrary sets of primes also gives bounds for *Y*(*x*) and *h*(*k*) that beat every fixed logarithmic saving. [The count and earlier work](mathematics-and-sat/erdos-687.md) |
| 4×4 complex matrix multiplication | Every exact invariant decomposition under simultaneous conjugation through the standard four-dimensional A₅ representation needs **at least 48 terms**, with arbitrary-rank matrix factors. The complete computer-assisted proof rules out every orbit configuration through length 47. [Paper and verification](mathematics-and-sat/a5-matrix-multiplication.md) |
| Divisor chains (Erdős #696) | For almost all integers, allowing arbitrary divisors makes the longest chain asymptotically twice as long as allowing only primes: *h*(*n*) ~ ½ log\* *n*, *H*(*n*) ~ log\* *n*, and *H*(*n*)/*h*(*n*) → 2 in natural density. We completed David Turturean’s Lean proof by proving the three missing analytic estimates and matching the Formal Conjectures definitions. [The question and complete proof](mathematics-and-sat/erdos-696.md) · [Formal Conjectures #696](https://github.com/google-deepmind/formal-conjectures/blob/685c22802e52ea374bf767145c102950cd629fd1/FormalConjectures/ErdosProblems/696.lean#L79-L81) |
| Certified SAT solving | Across all 400 Main Track inputs, `color-clique` proved **43 impossible**. A separate SAT General R5 run found 38 solutions and proved 66 problems impossible: **104 checked answers**. Each run allowed six seconds per problem, with independent checking afterward. [Specialist and general-solver results](mathematics-and-sat/sat-solving.md) |

[![Graph-coloring problems solved under the same six-second limit: color-clique 24/25 versus Satsuma-iter + Kissat 12/25.](mathematics-and-sat/sat-scorecard.png)](mathematics-and-sat/sat-solving.md)

*All 25 graph-coloring inputs, paired on the same CPU with six seconds to read, solve and write a proof. Every counted proof passed independent checks afterward. [Chart source and licence](mathematics-and-sat/sat-solving.md#primary-sources).*

[![The Collatz exponent comes down in steps: 163 (Lau), 156, 116 and 87 in Lean 4, then 72 from a paper proof and a GPU certificate.](mathematics-and-sat/collatz-bounds.png)](mathematics-and-sat/collatz-density.md)

*Each step shrinks one level of the tower: the seed height (156), the conductor (116), and the length of the exponential sums the seed needs (87 in Lean, 72 on the hybrid profile with the level-26 GPU tables).*

### Quantum computing

| Problem | Result |
| --- | --- |
| Quantum error-correction circuits | **First on QArena’s BB90 leaderboard on December 1, 2026.** Starting from Bin Cheng, Naixu Guo and Feng Pan’s seven-layer schedule, we changed the timing of the gates. The circuit kept distance nine and had 19 fewer minimum-size undetected fault patterns. [Official entry](https://qarena.ai/b/bbdcirc/s/9) · [Schedule and counts](quantum-memory/six-cycle/) |
| Willow quantum memory, distance three | Adding our decoder to AlphaQubit lowered the fitted logical error per cycle from 1.697% to 1.677% on the trials in Fig. 2 of the colour-code paper. [Decoder and results](quantum-memory/willow-d3-decoder/) · [Per-cycle fit](quantum-memory/willow-d3-decoder/decay/) |
| Willow colour-code decoding, distance five | On 240,000 held-out distance-five colour-code shots, we used nine checks to break disagreements between two Tesseract decoders. We made 181 fewer wrong calls than Google’s calibrated Tesseract. On six million shots from an earlier experiment, the same rule made 10,944 fewer errors than calibrated Simplex. [Decisions and raw-data replay](quantum-memory/willow-color-decoder/) |
| Willow surface-code decoding, distance seven | On 1.6 million trials, AlphaQubit 2 was already as accurate as the best fixed rule combining all four decoders’ binary predictions, even when the rule could be chosen in hindsight. [Four-decoder comparison](quantum-memory/willow-disagreements/) |
| Quantum memory design | We tried every way to double the check graph of IBM’s 72-qubit memory while preserving its six couplings per check. Of 512 wirings, six reproduced IBM’s Gross code up to relabeling. Every other wiring admits an undetectable error on eight qubits or fewer. [Constructions, witnesses and independent replay](quantum-memory/gross-double-covers/) |
| Quantum chemistry | One tilted measurement basis reads the energy of a 20-qubit hydrogen chloride model throughout its neutral spin sector. The minimum with local Pauli axes is four. For full tomography of a register with two electrons in four or more orbitals, the minimum is six product bases, regardless of orbital count. [Hydrogen chloride and shot costs](pauli-readout/hcl-one-setting/) · [Two-electron tomography](pauli-readout/two-particle-tomography/) · [Earlier lithium hydride and water experiments](pauli-readout/) |
| Lithium hydride and water | For Bravyi and colleagues’ lithium hydride model in a fixed electron sector, we proved that the minimum is **eleven local measurement settings** for exact energy, or **ten** at the usual chemical-accuracy tolerance, given ideal measurement probabilities. For their water model, reordering the orbitals cut the settings needed to read all its terms from 356 to 322. We proved that no orbital order uses fewer. [Lithium hydride](pauli-readout/spin-sector/energy/approximate/) · [Water](pauli-readout/water-order/) · [Original models](https://arxiv.org/abs/1701.08213) |
| Molecular measurement noise | Across all 42 lithium hydride bond lengths in PennyLane’s archive, our 32-setting design gave 47–61% lower variance than the 131-setting reference. Both estimates used the same budget of one million ideal shots, optimally allocated for each design. [Bond-length comparison](pauli-readout/spin-sector/energy/variance-design/geometries/shot-allocation/) |
| Quantum simulation | In Cochran and colleagues’ string-breaking experiment, the original route survived in about one in sixty accepted shots at the strongest coupling and final time. The charges stayed connected by some route in about one in five. In an ideal version of the experiment, nine digital time steps made a connection over 600 times as likely as continuous evolution could ever make it. [Chip measurements](google-flux/) · [Resonance scan](google-flux/resonance-scan/) · [Continuous-time bound](google-flux/continuum-ceiling/) · [49-link model](string-breaking/resonances/crossover/) · [Original paper](https://doi.org/10.1038/s41586-025-08999-9) |

[![Three measured patterns. The endpoints are joined along the original U-shaped path, joined along another path, or disconnected. The three groups represent 1.68%, 18.83% and 79.49% of accepted shots.](google-flux/measured-paths.png)](google-flux/)

*The dark dots are the two ends. Each panel shows the most common measured pattern in its group. The percentages give the whole group’s share, averaged across the 30 circuit compilations. Adapted from [Cochran and colleagues’ measurements](https://doi.org/10.5281/zenodo.15008487) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).*

### Physics and astronomy

| Problem | Result |
| --- | --- |
| Asteroid astrometry | We measured a candidate for 2008 UB7 in three Spacewatch exposures taken six days before its first listed observation. If confirmed, the measurements would extend its observed arc from 4.87 to 10.98 days. Submitted to the Minor Planet Center for review. [Images and positions](asteroid-2008-ub7/) |
| Frustrated quantum magnets | We raised the proven energy floor for the spin-½ pyrochlore Heisenberg antiferromagnet from −0.545990 to −0.5458397865 in units of exchange energy per spin. Two independent calculations checked the same rational bound for the infinite lattice. A separate energy witness proves the ground state has entanglement depth of at least eight. [Energy bound](pyrochlore/) · [Entanglement witness](pyrochlore/entanglement-depth/) |
| Stellarator coils | On one Proxima Fusion benchmark design, we described the same 30 coils with 165 shape coefficients instead of 225. With the currents held fixed, peak field error on a separate simulation grid fell from 0.94% to 0.82%. On the shorter design, trimming the currents improved a resonant-orbit metric but sent more field lines outside the target surface. [Coil shapes](stellarator-coils/) · [Field-line experiment](stellarator-coils/vacuum-topology/) |
| Charged shells | Wales and Ulker catalogued this arrangement of 32 charges on a sphere. Fowler and colleagues found five ways the shortest links can flex. We included all 496 pairwise forces and proved that the shell buckles in five directions at once as the repulsion gets shorter in range. Just beyond the transition the preferred shapes form a mirror pair for both screened Coulomb and inverse-power repulsion. [Critical values](charged-shell/) · [Left- and right-handed branches](charged-shell/critical/) |

[![A shell of 32 charges deforms in one of five unstable directions. The dot on the energy curve drops as the shell moves either way from symmetry.](charged-shell/shell-mode.gif)](charged-shell/)

*One of the five buckling modes at screening strength κ = 50. The drawing exaggerates the motion sixfold. The curve shows the calculated energy at the angles on the axis.*

### Algorithms and numerical methods

| Problem | Result |
| --- | --- |
| Fast matrix multiplication | DeepMind multiplied 4×4 complex matrices in 48 products. Building on rational formulas from Dumas, Pernet and Sedoglavic, we changed which formula each recursive call uses. At 16×16, a mixed formula lowers the error-growth factor from 458.27 for repeated use of Chen’s formula to 434.89, with the same 2,304 products. [Exact construction and floating-point comparisons](matrix-multiplication/alphaevolve-stability/) · [Separate A₅ lower bound](mathematics-and-sat/a5-matrix-multiplication.md) |
| Median filters | **Nine of our ten median circuits made Bert Dobbelaere’s catalogue.** For a 5×5 image window, we brought Alexander Lehmann’s 89 comparisons down to 88 at the same depth. Dobbelaere verified all ten. Samuel Shapley improved the 55-input case again. [Circuits](median-networks/) · [Catalogue decision](https://github.com/bertdobbelaere/SorterHunter/pull/19#issuecomment-7325040323) |
| Finite elements | Six sample points exactly integrate the mass and stiffness of a five-node pyramid on an affine cell with constant material. We constructed the six-point rule and proved five cannot work. Keeping all the symmetries of the square base takes eight positive-weight points. In one distorted cell, four-point integration missed 26.48% of the energy in the most affected field. In a full pipe simulation the same rule changed conductance by just 0.081 parts per million. [Affine rule](pyramid-cubature/rational-element/) · [Related polynomial rules](pyramid-cubature/) · [Warped cells and heat flow](pyramid-cubature/warped-element/) |
| Fast transforms | We built an eight-point Walsh–Hadamard transform with 21 adders in five layers. On the FPGA toolchain we tested, Alman and Rao’s published circuit used fewer cells and had a higher estimated clock speed. [Circuit and hardware comparison](walsh-hadamard/) |
| Signal recovery | The Fourier magnitudes of a signal discard its phase. We proved that, for a 599-entry Paley sequence, they still locate up to 12 changed signs, up to an unavoidable symmetry. That result came out of a search for a Hadamard matrix of order 2,396, which ruled out one family of constructions. [Decoder](paley-recovery/) · [Matrix search](hadamard-2396/) |

### Engineering and scheduling

| Problem | Result |
| --- | --- |
| Industrial glass cutting | **PackingSolver merged our layout as its best known for Saint-Gobain’s X2 order.** We cut the same 247 pieces from the same eight sheets with 5.38% less waste than its previous layout. The last sheet yielded a reusable strip almost a metre wide. [Cut diagrams](glass-cutting/) · [Maintainer’s verification](https://github.com/fontanf/packingsolver/pull/910#issuecomment-7319452419) |
| Hospital timetabling | We admitted 589 patients on the m28 benchmark and proved that no schedule can admit a 590th. The IHTP organizers also published our i17 and i19 schedules in their December 1 best-known results. [m28 schedule and proof](hospital-scheduling/m28-589/) · [Organizers’ table](https://ihtc2024.github.io/ihtp/index.html) · [Schedules](hospital-scheduling/) |
| Irrigation | We sized 454 pipes in the Balerma model so all 442 outlets can draw up to 50% more water, in any combination, while every junction meets its pressure requirement. A separate design improved both cost and resilience against 13 entries in Exeter’s archived reference set. [Pressure guarantee](balerma/demand-envelope/) · [Exeter comparison](balerma/) |
| Camera sensors | A sideways shift of the mask and a deeper detector raised the weakest color channel’s simulated collection efficiency from 51.05% to 52.44%. The baseline was the best entry in the INVRS archive with features and gaps of at least 100 nm. [Optical design and archived scores](bayer-sorter/) |
| Optical glass data | We traced ultraviolet reflectance readings above 100% to eight ISUZU filter-glass workbooks and proposed adding notes on the 32 affected wavelengths. [Source comparison and proposed correction](https://github.com/polyanskiy/refractiveindex.info-database/pull/88) |

### Energy and Earth science

| Problem | Result |
| --- | --- |
| Power grids | We proved that the cheapest dispatch on PGLib’s congested IEEE 57-bus test grid rounds to **$36,242 an hour**, the figure the library had reported. On its 118-bus case we narrowed the gap between the proven floor and a feasible dispatch to 0.68%. [57-bus proof](ieee57/) · [118-bus bounds](grid-bounds/ieee118-api/localization/terminal/) |
| Offshore wind | Thomas and colleagues compared eight layouts for an 81-turbine wind farm. We found a layout that beats their best at every wind direction under the study’s wind-speed assumptions. A different layout gained more on the original benchmark, then lost on the longer of two Dutch buoy records. [All-direction result](wind-layout/continuous-directions/) · [Buoy experiment](wind-layout/observed-winds/) · [Discussion with the lead author](https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop/issues/1#issuecomment-7317023363) |
| Battery charging | Among the 224 ten-minute protocols in Attia et al., starting with the 5.2C stage gives a unique schedule whose worst modeled peak-temperature penalty stays below 8.79% across the thermal networks studied. Restoring the excluded constant-current schedule changes the winner. [Protocols, thermal bounds and measured-lifetime comparison](battery-fast-charge/) |
| Current pulse design | For a fixed charge and deadline, we proved that steady current’s peak temperature rise is at most 24.4113% above the best shaped pulse for any positive mix of exponential cooling modes. One fast mode and one slow mode approach the bound. [Proof and extremal network](thermal-scheduling/constant-current/) |
| Thermal scheduling | When a device has one unknown cooling time, even the best current chosen in advance costs 10.306% in peak temperature rise in the worst case, compared with knowing that cooling time. A simple taper comes within 0.070 percentage points of the optimum. [Waveforms and proof](thermal-scheduling/) |
| Seismology | We picked out two candidate aftershocks of the Manhattan Beach earthquake. Both signals resembled known events on instruments held out of the search. We sent the waveforms to the Southern California Earthquake Data Center for review. [Candidate and reference waveforms](manhattan-beach/) |
| Long-term warming | We published our ranges before opening the late temperatures in Maria Rugenstein’s ten LongRunMIP simulations. All ten year-1,000 means fell inside, with a median range of 7.39 K. Two curves fitted to CNRM-CM6-1 agree to within 0.01 K in each of the first 150 annual means and reach the same equilibrium. Around year 1,000 they differ by 1.69 K. Seven of ten models admitted pairs more than 1 K apart. [Curves, held-out simulations and certificates](climate-response/) |

Original work in this repository is available under the [Apache License 2.0](LICENSE), except where an experiment specifies other terms. Third-party code, data and images retain their source licenses.

Rahil Banthia
