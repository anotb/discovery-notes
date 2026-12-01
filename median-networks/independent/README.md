# Check the median directly

Run this command from the median-networks directory with Python 3. It uses the standard library and reads the circuit JSONs in `networks/`, `odd/` and `image-filter/`. It also checks known three- and four-wire circuits and tests counterexamples for deliberately damaged versions of both. You can pass individual JSON files as arguments. [Checker](check.py)

```sh
python independent/check.py
```

For a binary input on $2k+1$ wires, the median is 1 exactly when at least $k+1$ inputs are 1. The checker tests the middle output wire against that threshold. On $2k$ wires, the lower middle bit is 1 exactly when at least $k+1$ inputs are 1. The upper middle bit is 1 exactly when at least $k$ inputs are 1. The checker obtains the smaller and larger output bits using AND and OR, so it accepts either ordering of the two output wires.

Each wire starts as its own Boolean variable. The checker applies every listed comparator to reduced ordered binary decision diagrams, sending AND to the first wire and OR to the second. Separately, it builds the expected thresholds by counting. When a new input bit is 0, the threshold stays the same. When it is 1, the remaining inputs need one fewer 1. Both calculations use the same variable order and canonical node table, so equality of root edges proves equality on every binary input. On failure the checker returns a concrete input.

For an arbitrary totally ordered input, thresholding its values at any cut commutes with min and max. A wrong middle value would give a cut that distinguishes the reported order statistic from the true one, including when some inputs are equal. The binary check therefore covers all such inputs.

The checker also counts the comparators, schedules each as soon as both input wires are available and checks the resulting depth. It reads the final circuits directly and needs neither their parent sorters nor a SAT solver.

| Inputs | Comparators | Depth | Distinct decision nodes created |
| ---: | ---: | ---: | ---: |
| 25 | 88 | 13 | 25,103 |
| 50 | 258 | 18 | 204,726 |
| 52 | 268 | 18 | 219,683 |
| 54 | 288 | 18 | 312,339 |
| 55 | 295 | 19 | 342,133 |
| 56 | 302 | 18 | 379,773 |
| 57 | 309 | 19 | 396,948 |
| 58 | 314 | 18 | 415,468 |
| 59 | 320 | 19 | 422,600 |
| 60 | 324 | 18 | 427,993 |

Checking these ten circuits took about eight seconds together on one CPU core. They comprise six even-input pairs and four odd-input medians. Node counts include temporary Boolean functions created during verification and exclude terminal nodes. [Construction and comparison table](../README.md)
