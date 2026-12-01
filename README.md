# Discovery notes

Small experiments you can check. I used Codex agents to search, build candidate solutions, and try to break the results. Here are the files that survived those checks.

### Can you spot an asteroid six days before its first listed observation?

[![Three Spacewatch exposures of the same patch of sky. The cyan marks follow the predicted asteroid position.](asteroid-2008-ub7/ub7.gif)](asteroid-2008-ub7/)

R. S. McMillan and Spacewatch took these three images at Kitt Peak in 2008. A faint source moves 145 arcseconds in 43 minutes. The first and last images predict its position in the middle frame within 0.37 arcseconds. If the identification holds, the observed arc of 2008 UB7 grows from 4.87 to 10.98 days. The measurements are with the archival review committee. [Images, coordinates and replay](asteroid-2008-ub7/)

### What else can you check?

| Experiment | Result | Evidence |
| --- | --- | --- |
| Cut glass with less scrap | Repacking the last 52 pieces of Saint-Gobain's 247-piece X2 order left an extra 48 mm across a 3.21 m sheet. The original checker confirms 3.80% less waste than the pinned layout. | [Cut plan and checker](glass-cutting/) · [Upstream PR](https://github.com/fontanf/packingsolver/pull/910) |
| Schedule operating rooms | On the synthetic m28 instance, the same 587 cases on the same dates use 115 room-days instead of 122. An exact check gives 115 as the minimum. The organizers received improvements for 23 instances. | [Assignments and proof](hospital-scheduling/) |
| Change a quantum memory's gate order | Two published schedules for the same 90-qubit code both need nine faults for an error to slip through undetected. Counterintuitively, the one with more such failure sets has a 12.31% smaller leading decoded-error coefficient for a single round under the paper's noise model. | [Calculation and limits](quantum-memory/) · [Silent-error example submitted upstream](https://github.com/Fanerst/tropidist/pull/4) |
| Design an irrigation network | One 454-pipe design beats 13 of 1,254 designs in Exeter's published Balerma reference set on both cost and resilience. The authors' hydraulic evaluator accepts all 443 junction pressures. | [Pipe diameters and evaluator](balerma/) |
| Look for missed aftershocks | Two signals after the November 28, 2026 Manhattan Beach earthquake match cataloged quakes on instruments held out of the search. Both were sent to Caltech for review. | [Waveforms and catalog checks](manhattan-beach/) |
| Check optical constants against the source | Eight glass-filter records trace back to workbooks that report more than 100% surface reflectance at 32 ultraviolet wavelengths. The proposed notes identify each affected wavelength. | [Data and upstream PR](https://github.com/polyanskiy/refractiveindex.info-database/pull/88) |

If you can reproduce a result, have an earlier reference, or find a mistake, please open an issue with the case and the source.

The [public verification log](https://github.com/anotb/discovery-notes/actions/workflows/check.yml) runs the organizers' glass and hospital checkers from source.
