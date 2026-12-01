# Hardware shot data for Fig. 5b,c

These histograms preserve the measured gauge-link patterns from Cochran et al.'s string-breaking experiment. The initial-string and vacuum preparations each cover ten Trotter steps, 0 through 9, at three couplings, λ = 0, 0.25 and 0.5. Both have hE = 1.4, Je = Jm = 1, and dt = 0.3.

| Preparation | Measured shots | Shots with all 18 ancillas zero |
| --- | ---: | ---: |
| WALA with initial string | 147,445,320 | 395,237 |
| WALA without initial string | 106,739,190 | 263,031 |
| Total | 254,184,510 | 658,268 |

Shot budgets increase with depth. Use the individual condition and compilation counts when estimating a probability or its uncertainty.

## Files and bit order

The original words have 35 bits, numbered from the least significant bit. Their `qubit_order` is 0 through 34 in both source files. The 17 odd IDs are gauge links. The 18 even IDs are Trotter ancillas. Bit *j* of a compact histogram index is the occupation measured on physical qubit *2j + 1*. The first raw word of the initialized preparation, 143138944, has occupied qubits 7, 13, 19, 23 and 27. [Authors' qubit map](https://zenodo.org/records/15008487/files/qubit_mapping.png)

Each preparation has three files.

- **`.hist.json`** lists the physical bit map and the 30 conditions in original row order. Each row includes its preparation, coupling, step, raw and retained sample sizes, and first three shot words.
- **`.hist.npz`** holds two `uint32` arrays of shape (30, 131072). Each row gives the counts for all possible 17-link patterns. `unfiltered` includes every shot. `ancillas_zero` includes shots with all 18 ancillas zero. This supports direct checks of how postselection changes the result.
- **`.batches.npz`** stores sparse, postselected counts for 900 blocks and two (30, 30) arrays, `shots_before` and `shots_after`. The authors report averaging 30 randomized compilations per condition. Splitting each original row into 30 equal consecutive blocks before postselection reproduces their reported compilation-weighted observables. The raw records do not identify the random Pauli gates.

For example, recover the measured frequency of each retained pattern in one compilation with NumPy.

```python
import numpy as np

row, block = 29, 0
with np.load("fig5bc_raw_bitstrings_initial_string.batches.npz") as data:
    p = 30 * row + block
    lo, hi = data["indptr"][p:p + 2]
    words = data["indices"][lo:hi]
    counts = data["counts"][lo:hi]
    assert counts.sum() == data["shots_after"][row, block]
```

## Reproduction

Run these commands from this directory using Python 3.11 or newer with NumPy. The quick check verifies the SHA-256 of each released data file, reconstructs all 60 pooled postselected histograms from their 1,800 blocks, and checks all 60 raw shot totals.

```sh
python replay.py
```

To rebuild from the measured shots, give the script a directory for the original files and optionally an output directory for rebuilt arrays. It reuses verified local copies. On a first run it reads two HTTP byte ranges from the public archive, about 1.30 GB over the network and 2.04 GB of extracted files on disk.

```sh
python replay.py --raw-dir raw --write-to rebuilt
```

The raw replay checks the extracted member lengths, CRC32s, and SHA-256s before scanning the two pinned pickle files. It reads literal numeric buffers with Python's opcode parser and NumPy memory maps, without loading pickle objects or executing their instructions. It checks the original condition fields, recomputes every frequency and compares the arrays element by element. The manifest pins both original payloads and all six released data files. No account or credentials are required.

## Source and license

Tyler Cochran deposited *Visualizing Dynamics of Charges and Strings in (2+1)D Lattice Gauge Theories*, v1, June 4, 2025. The authors distributed the source data under CC BY 4.0. These derived histograms and condition metadata use the same license. Our changes pack 17 gauge bits into integer bins, apply the all-zero ancilla selection, and retain both pooled counts and compilation-block counts. [Zenodo dataset](https://doi.org/10.5281/zenodo.15008487) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [Cochran et al., Nature](https://doi.org/10.1038/s41586-025-08999-9)
