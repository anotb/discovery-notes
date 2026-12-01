# One-core median throughput

On an AMD Ryzen 9 9950X3D, the new 18-layer networks for 50, 52, 54 and 56 inputs used **12–13% less AVX2 time** than the archived minimum-depth references on uniformly random 32-bit windows. At 58 inputs the new network was **1.3% slower**. At 60 it was **0.9% faster**. The archived minimum-comparator reference was faster at all six even sizes, in both AVX2 and scalar code. The 25-input network showed no measurable AVX2 advantage in a direct 5×5 grayscale filter.

## Independent windows

Each AVX2 lane processes an independent window. The inputs are already arranged for eight-lane execution. Times cover selection and writing both middle values in ascending order. The scalar implementation reads ordinary contiguous windows. The table shows median nanoseconds per window on uniform input in the first run. “Time saved” is the median of the paired round-by-round percentages, so it can differ slightly from a ratio of the table entries.

| Inputs | New AVX2 | Prior min-depth AVX2 | Prior min-count AVX2 | Time saved vs depth | Time saved vs count | New scalar |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 50 | 5.741 | 6.554 | 5.278 | 12.3% | −8.9% | 68.81 |
| 52 | 6.176 | 7.133 | 5.804 | 13.4% | −6.3% | 70.37 |
| 54 | 6.554 | 7.555 | 6.250 | 13.0% | −4.7% | 76.80 |
| 56 | 6.994 | 8.033 | 6.740 | 13.4% | −3.4% | 81.72 |
| 58 | 7.439 | 7.336 | 7.142 | −1.3% | −3.9% | 85.12 |
| 60 | 7.725 | 7.823 | 7.515 | 0.9% | −2.9% | 87.72 |

The second process invocation gave 12.2%, 13.2%, 13.1% and 13.3% time savings against the depth references for 50 through 56. The 58-input regression repeated at 1.3%. Both invocations also tested duplicate-heavy inputs and all 68 archived comparator networks at these six sizes. The smallest count breaks ties for minimum depth. The smallest depth breaks ties for minimum count. Other shapes sometimes ran faster than either reference. The analysis script identifies the fastest measured archived implementation for every workload.

## Sliding 5×5 image filter

Each filter reads an actual contiguous 516×260 byte grayscale image and writes all 512×256 valid interior medians. AVX2 computes 32 neighboring pixels using 25 shifted loads from five input rows, with overlapping windows. Every output pixel of all eight filters was compared with the thirteenth element of its fully sorted neighborhood.

| Image | New 88/13 AVX2 | Prior 89/13 AVX2 | Prior 85/16 AVX2 | New scalar |
| --- | ---: | ---: | ---: | ---: |
| Uniform grayscale | 0.428 ns/pixel | 0.426 | 0.431 | 21.96 |
| Stepped ramp with 10% salt and pepper | 0.428 ns/pixel | 0.428 | 0.430 | 21.85 |

Against the archived 89-comparator, 13-layer network, the paired AVX2 median on uniform data was 0.04% slower in the first run and 0.24% slower in the repeat. The first run’s middle half of paired changes spanned 3.5% slower to 0.7% faster. The 88-comparator circuit saves one comparison at depth 13. This benchmark gives no evidence for a pixel-throughput benefit on the tested CPU.

## Replay

Use Python 3.9+ to inspect the bundled measurements with `python summarize.py`. It reports the paired median and interquartile range for every size, both distributions, both implementations and both process invocations. The [raw timed samples](timings.zip) include each algorithm’s position in its round.

To run the benchmarks on an AVX2-capable x86-64 machine, use an x64 Native Tools prompt on Windows or a Linux shell with GCC or Clang. Pick a logical CPU permitted for the current process and an unused output directory. No network access or external input files are required.

```sh
python replay.py --cpu 10 --out run-one
python summarize.py --data-dir run-one
```

The reported Windows build used Microsoft C++ 19.29.30159 with `/O2 /arch:AVX2 /EHsc /std:c++17`. The benchmarking thread stayed on logical CPU 10. The generator emits straight-line min/max operations, prunes unused results, and applies the same final pair ordering to every even network. Scalar code disables automatic loop vectorization. A full sort supplies the independent ground truth. Input generation, packing and validation occur outside the timed section. Each invocation warms the active core, permutes group order, interleaves network order in cyclic rotations, and verifies outputs after every timing. The run uses 36 rounds per independent-window configuration and 40 rounds per image configuration. Voltage, clock frequency, competing system activity, compiled instruction layout and cache effects remain hardware-dependent.

The comparison includes **all 75** archived network files for the seven sizes at SorterHunter commit `9f1aaca09e9f95630b825372d7b6cd3ec30c31ee`, plus the seven new circuits. SHA-256 digests and exact source links are recorded per network. The networks and source notices are bundled for offline checking. [Circuit manifest](sources.json) · [Archived networks](https://github.com/bertdobbelaere/SorterHunter/tree/9f1aaca09e9f95630b825372d7b6cd3ec30c31ee/Networks/Median) · [SorterHunter license](SorterHunter-MIT.txt) · [Pursley license](Pursley-MIT.txt)
