# Less waste on the Saint-Gobain X2 glass order

This layout cuts the same 247 pieces from eight sheets while leaving a wider reusable strip on the last sheet. Its waste is **3,903,497 mm²**, a **3.80% reduction** from the 4,057,577 mm² recorded in PackingSolver at commit `4a32807`. The two layouts use identical cuts on the first six sheets. [Published reference layout](https://github.com/fontanf/packingsolver/blob/4a32807d5c2fbca3386d0f36afadf59be28ca7cd/data/rectangle_solutions/roadef2018/X2_solution.csv) · [PackingSolver PR #910](https://github.com/fontanf/packingsolver/pull/910)

![Cut layouts on the last two sheets of the published and submitted solutions](cut-layouts.png)

The strips are 922 mm and 970 mm wide, respectively. The extra 48 mm spans the entire 3,210 mm sheet height, yielding **154,080 mm² (0.15408 m²)** of additional reusable glass. The percentage uses the previous waste as its denominator. Both the instance and the objective come from the ROADEF/EURO 2018 challenge. [Official X dataset and checker](https://roadef.org/challenge/2018/en/instances.php) · [Cutting constraints and objective](https://www.roadef.org/challenge/2018/files/Challenge_ROADEF_EURO_SG_Description.pdf)

## Verify the saved layout

From this directory, run either command below with network access. With Python 3 and GNU g++ on your PATH:

```sh
python verify.py
```

With uv, the following command installs the pinned Zig compiler into an isolated environment, compiles the official C++ checker natively, and runs it:

```sh
uv run --no-project --with ziglang==0.13.0 python verify.py --compiler ziglang
```

The script fetches the official checker source, the X input data and the published baseline, verifies their SHA-256 checksums, then compares the baseline with [the contributed cut tree](X2_solution.csv). It also checks that every internal node has the branch type and that the leaf IDs match all 247 requested pieces exactly once. The compiler uses a compatibility header for the GCC-specific `stdint-gcc.h` include. The original checker must print `VALID SOLUTION` twice and report **4057577** and **3903497**. This layout uses the semicolon delimiter expected by the organizer checker. [Same layout in the PR's comma-delimited format](https://github.com/anotb/packingsolver/blob/65a9110f7f90b69dfc595817f476803d088bc425/data/rectangle_solutions/roadef2018/X2_solution.csv)

## Repeat the search

The search fixes the first six sheets of the baseline and repacks the remaining 52 pieces on the last two sheets, respecting their defects. To run the same 55-second experiment and check its output:

```sh
uv run --no-project --with packingsolver==0.1.1401 python search.py --seconds 55
uv run --no-project --with ziglang==0.13.0 python verify.py --compiler ziglang --solution rerun.csv
```

The first command writes `rerun.csv`. A timed solver can return a different layout on another machine. The submitted cut tree can always be checked independently.
