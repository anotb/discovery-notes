# Ten smaller or shallower median circuits

A 5×5 median filter takes the middle value of 25 pixels. Alexander Lehmann's circuit does this in 89 comparisons arranged in 13 parallel layers. Removing one comparison and reconnecting three wires gives **88 comparisons at the same depth**. An exhaustive check covers all 33,554,432 binary inputs. The catalogue's 85-comparison circuit takes 16 layers. [5×5 circuit, credit and exhaustive check](image-filter/)

The table compares all ten circuits with Bert Dobbelaere's archive on November 29, 2026. For each input count the reference is the smallest circuit at the fastest archived depth. The comparison includes all 426 JSON files, including entries missing from the website's summary. [Frozen archive](https://github.com/bertdobbelaere/SorterHunter/tree/9f1aaca09e9f95630b825372d7b6cd3ec30c31ee/Networks/Median) · [Live table](https://bertdobbelaere.github.io/median_networks.html)

| Inputs | Archived comparisons / layers | New comparisons / layers |
| ---: | ---: | ---: |
| 25 | 89 / 13 | [88 / 13](image-filter/Median_25_88_13.json) |
| 50 | 272 / 18 | [258 / 18](networks/Median_50_258_18.json) |
| 52 | 288 / 18 | [268 / 18](networks/Median_52_268_18.json) |
| 54 | 302 / 18 | [288 / 18](networks/Median_54_288_18.json) |
| 55 | 299 / 19 | [295 / 19](odd/Median_55_295_19.json) |
| 56 | 322 / 18 | [302 / 18](networks/Median_56_302_18.json) |
| 57 | 311 / 19 | [309 / 19](odd/Median_57_309_19.json) |
| 58 | 312 / 19 | [314 / 18](networks/Median_58_314_18.json) |
| 59 | 322 / 19 | [320 / 19](odd/Median_59_320_19.json) |
| 60 | 325 / 19 | [324 / 18](networks/Median_60_324_18.json) |

Size and parallel depth answer different questions. For 58 inputs, saving one layer costs two extra comparisons. For 60, the new circuit saves a layer and a comparison. Global minimum size and depth remain open for these constructions.

On a Ryzen 9950X3D, the 88-comparison image filter and its 89-comparison parent took essentially the same time on two 8-bit grayscale images. In a separate AVX2 test on uniformly sampled 32-bit windows, the new 50-, 52-, 54- and 56-input networks used about 12–13% less time than their lowest-depth references. For all six even sizes, the archive's smallest comparator count gave faster code on that workload. [Benchmark data, implementation and hardware](cpu/) · [Submitted networks](https://github.com/bertdobbelaere/SorterHunter/pull/19)

Each JSON gives zero-based wire pairs in execution order. A comparator puts its smaller input on the lower-numbered wire. An odd-sized circuit returns the median on the center wire. An even-sized circuit returns the two central values in either order on the two center wires. An application can average those values when it needs a scalar median.

## Verification

Run the independent checker on all ten circuits with Python's standard library.

```sh
python independent/check.py
```

It represents the circuit outputs as Boolean decision diagrams and checks them against the exact count of ones in the inputs. Thresholding at any value commutes with minimum and maximum, so a wrong order statistic for any totally ordered data, including ties, would give a binary counterexample. [Independent proof and negative controls](independent/)

Nine circuits start from Brian Pursley's 19-layer sorting networks. After optionally fixing some inputs below or above all the free values, we kept the comparators feeding the center and tested further deletions against the output ranks. A separate SAT checker excludes all 804 possible output inversions in the nine final networks. It can also reconstruct each comparator from the original parent ZIP. The technique of starting from shallow sorters was already used in the archive. [Pursley's original networks](https://doi.org/10.5281/zenodo.24453126) · [Dobbelaere's earlier reductions](https://github.com/bertdobbelaere/SorterHunter/commit/9f1aaca09e9f95630b825372d7b6cd3ec30c31ee) · [SAT checker](verify.py)

```sh
uv run verify.py
uv run verify.py --parents-archive /path/to/sorting-networks-1.0.0.zip
```

The original ZIP has SHA-256 `03eeea57d6ab1690b1da6d91ba0271b6b59aa0d637c7ad9d72f5e3d7fa19db34`. The JSON files record the parent filename, fixed inputs and comparator deletion indices. Pursley's sorters use components from the SorterHunter catalogue, which credits David C. Van Voorhis for four-way merging. [Pursley MIT notice](licenses/Pursley-MIT.txt) · [SorterHunter MIT notice](licenses/SorterHunter-MIT.txt)
