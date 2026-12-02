# Lower-order coils for one CoilStellaration case

An adjustment of less than 0.69% to each of five currents on the shorter coil set improved its peak boundary-field fit and reduced a resonant orbit's instability measure by 99.3%. When we traced 64 field lines, 15 went at least 5 mm outside the target surface; none had gone that far with the original currents. [Vacuum field lines, cross-sections and independent orbit replay](vacuum-topology/)

An order-5 design improves the boundary-field fit and the three geometric metrics on the first tight fixed-shape CoilStellaration evaluation row. It keeps the same 30 filaments, the same five independent currents, and the same vacuum boundary. The number of stored position coefficients falls from 225 to 165, a 26.7% reduction.

| Metric | Published order-7 entry, re-evaluated | Order-5 design | Shorter order-5 design |
|---|---:|---:|---:|
| Peak `abs(B dot n) / abs(B)`, same dense mesh | 0.94220% | 0.82386% | 0.84540% |
| Area-weighted RMS, same dense mesh | 0.20105% | 0.17078% | 0.19957% |
| Mean absolute error, same dense mesh | 0.15700% | 0.13915% | 0.16755% |
| Minimum coil-to-coil distance, continuous bounds | at most 43.380 mm | at least 44.115 mm | at least 44.553 mm |
| Minimum coil-to-plasma distance, continuous bounds | at most 127.978 mm | at least 135.368 mm | at least 130.041 mm |
| Maximum filament curvature, continuous bounds | at least 46.345 per m | at most 34.772 per m | at most 31.884 per m |
| Total length of 30 filaments | 87.8354 m | 87.7173 m | 83.8320 m |

The data release gives a sampled reference peak of 0.94252% and sampled geometry thresholds of 43.817 mm, 127.991 mm and 36.220 per m. Both designs clear all four published values. The shorter design uses 4.56% less filament than the reference, with a higher mean absolute field error and a lower peak and RMS. Our denser curvature grid resolves a sharper turn in the reference than the published sample. Replacing the analytic-filament quadrature with the exact Biot-Savart field of 1,024 straight segments per coil gives a peak of 0.82399% for the candidate and 0.94274% for the reference. Both quadratures recover the analytic on-axis field of a circular loop to their respective numerical tolerances.

## Run the check

From this directory, with Python 3.13:

```sh
python -m pip install -r requirements.txt
python audit.py --json verification.json
python audit.py candidate-short.json --json verification-short.json
```

The audit runs on CPU with the local JSON files. It checks coil count, symmetry, identical currents, both field integrations, the original data thresholds and the continuous geometry bounds. Both verification JSON files contain the measured values and mesh dimensions. The peak field comparisons are mesh measurements with two independent integration rules and shifted angular grids. The geometric bounds apply between samples and are computed in ordinary double precision.

## Reproduce the optimization

The initial curve fit samples each published filament uniformly by arc length and fits order 5. A limited-memory BFGS optimizer then adjusts the position coefficients with analytic Biot-Savart gradients. Its objective combines squared field error with penalties for excess peak field error, clearance violations, tight bends and total length. The refinement uses a denser field and geometry grid. It leaves currents fixed. On the Windows workstation, the two optimization stages took about 6 seconds and 79 seconds. Each ended at its iteration budget.

```sh
python optimize.py coarse.json --maxiter 320 --arclength --cc-target 0.0441 --cp-target 0.12835 --curvature-target 35 --gradcheck
python optimize.py refined.json --start coarse.json --theta 60 --phi 39 --nq 152 --geo 360 --maxiter 1500
python audit.py refined.json
```

On a 150 by 96 control mesh, direct truncation of the published coefficients produced 5.061% peak error. An arc-length refit without optimization produced 7.099%. Those are controls for the role of reoptimizing the geometry. The curvature bound uses a Lipschitz bound from analytic Fourier derivatives. The distance bounds subtract maximum point-to-grid errors from sampled nearest-neighbor distances.

The shorter design takes a third optimization stage, which took about 71 seconds. It uses a tighter length target.

```sh
python optimize.py shorter.json --start refined.json --theta 58 --phi 38 --nq 144 --geo 440 --maxiter 1300 --cc-target 0.0452 --curvature-target 31 --peak-target 0.0055 --length-target 83.8
python audit.py shorter.json
```

## Provenance and scope

- `case.json` contains the five published reference coils from evaluation row 7, `DXeaAF9Czb46iTJihSgYKM5`, and the matching vacuum boundary, `DD5W6a68jvRyK79r8YjN2nA`. Row 7 is the first tight fixed-shape example in evaluation-row order. The source rows are pinned to [CoilStellaration revision 518e950](https://huggingface.co/datasets/proxima-fusion/coilstellaration/tree/518e95068887fb4a539f01cd5a319b42c27f355b) and [ConStellaration revision 3346bef](https://huggingface.co/datasets/proxima-fusion/constellaration/tree/3346beff09e2e57f2b568d49e08e899c82900367).
- This is a reference-assisted redesign of one published case. The optimizer starts from the known reference geometry, which the leaderboard withholds from model inputs. The official venue evaluates ONNX submissions that receive boundary and requirement inputs across the evaluation split. The maintainers allow fixed-budget optimization inside the graph and show time versus score. This artifact has no leaderboard entry. [Benchmark paper](https://arxiv.org/abs/2611.12689), [leaderboard and submission interface](https://huggingface.co/spaces/proxima-fusion/coilstellaration-bench), [maintainer discussion](https://huggingface.co/datasets/proxima-fusion/coilstellaration/discussions/6).
- Lower-order Fourier coil optimization predates this case. These results establish feasibility for the specified row. The field and geometry here describe vacuum filaments at a prescribed boundary. Finite winding packs, forces, field-line topology, confinement and operation are outside the experiment. [Prior work on optimization across Fourier orders](https://doi.org/10.1103/838f-vbq3).
