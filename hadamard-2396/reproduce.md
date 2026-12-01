# Reproducing the fixed-Paley exclusion

Use Python 3.10 or later with NumPy. All commands below run **from the `search` directory**. The CPU path needs no GPU framework. The complete degree-five enumeration takes hours on one workstation; it is not a one-command millisecond proof.

## Positive and independent sample controls

```sh
python character_search.py --prime 11 --degree 4 --out runs/control
python join.py --prime 11 --out runs/control_join runs/control
python control_audit.py
python paley_join.py --prime 11 --out control_paley.json runs/control
python sample_audit.py
```

The first control checks the four generating rows of a published length-11 Williamson quadruple, finds a working quartet in the search pool and checks a separate quartet containing the literal Paley row. All three resulting 44 × 44 sign matrices pass direct matrix Gram multiplication. The sample audit uses an integer test vector of zero sum: a rejected row must give strictly more energy in its circulant Gram form than the permitted bound times the test vector’s squared norm. This supplies a CPU check independent of the rounded-root calculation on the same samples. [Published positive control](https://github.com/sagemath/sage/blob/82c3b42bdf65b8a3a00dff3d978aa1d8e44ecc51/src/sage/combinat/matrices/hadamard_matrix.py) · [Independent sample results](results/cpu_spectral_audit.json)

## Complete fixed-Paley run

```sh
python character_search.py --degree 3 --shard-size 602 --out runs/cubic
python character_search.py --degree 4 --shard-size 30 --out runs/quartic
python character_search.py --degree 5 --mode paley --shard-size 30 --order-seed 2396 --out runs/quintic-paley
python paley_join.py --out final_join.json runs/cubic runs/quartic runs/quintic-paley
python final_audit.py --manifest replay.tsv.gz
```

The quintic stage can also run with `--device cuda` after installing CUDA-capable PyTorch. The seed changes the order of whole shards; exhaustive coverage is independent of it. Shards are saved atomically, and rerunning the same command skips completed files. To check a single shard first, add `--first 102750 --last 102780` to the quintic command: it covers 17,970 models, 48,713 filled words and two eligible quintic rows. A full run can resume from that file.

The FFT chooses a candidate frequency for rejection. Its floating-point coefficient is never used as an impossibility certificate. At that frequency, integer dot products with the supplied scaled sine/cosine tables give rigorous lower bounds on the true real and imaginary magnitudes. Using an FFT peak at the wrong frequency could retain a word for extra work; it cannot cause an invalid rejection. If desired, rebuild the tables with NumPy and python-flint using `python twiddles.py 11 599`. Its Arb interval checks certify an error smaller than 1 in each tabulated coordinate at scale 1,000,000. Integer products in the order-599 test fit in the checked signed 64-bit range.

The audit verifies every shard interval, number of models, additive accounting, independent total filling count, and the identity of the entire algebraically predicted surviving word pool. The `classification_sha256` in the generated `final_audit.json` and each scientific row hash in `replay.tsv.gz` can be compared with the archived results. These hashes omit runtime, device choice, elapsed time and noncertifying peak diagnostics. The optional `shard_digest` also hashes machine-specific raw checkpoint metadata, so it can differ on an otherwise identical replay.

## Earlier four-free-block result

The separate result allowing all four rows to range independently through degree four can be reproduced by running the four-row search and the second implementation of its pair filter. The fast pair stage uses CuPy with a working CUDA toolkit. Its CPU counterpart requires only NumPy and is slower.

```sh
python join.py --device cuda --out runs/join599 runs/cubic runs/quartic
python control_audit.py --audit599
```

Neither this enumeration nor the quintic run searches arbitrary sign rows. [Finite model counts and normalization](coverage.md)
