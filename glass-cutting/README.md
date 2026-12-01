# Less waste on the Saint-Gobain X2 glass order

This layout cuts the same 247 pieces from eight sheets while leaving a wider reusable strip on the last sheet. Its waste is **3,839,297 mm²**, a **5.38% reduction** from the 4,057,577 mm² recorded in PackingSolver at commit `4a32807`. Only the cuts on sheets 1, 7 and 8 change. [Published reference layout](https://github.com/fontanf/packingsolver/blob/4a32807d5c2fbca3386d0f36afadf59be28ca7cd/data/rectangle_solutions/roadef2018/X2_solution.csv) · [PackingSolver PR #910](https://github.com/fontanf/packingsolver/pull/910)

![Published and submitted cut layouts for sheets 1, 7 and 8, drawn side by side](cut-layouts.png)

The final strip grows from 922 mm to 990 mm. The extra 68 mm spans the full 3,210 mm sheet height, yielding **218,280 mm² (0.21828 m²)** of additional reusable glass. The percentage uses the previous waste as its denominator. Both the instance and the objective come from the ROADEF/EURO 2018 challenge. [Official X dataset and checker](https://roadef.org/challenge/2018/en/instances.php) · [Cutting constraints and objective](https://www.roadef.org/challenge/2018/files/Challenge_ROADEF_EURO_SG_Description.pdf)

## Verify the saved layout

From this directory, run either command below with network access. With Python 3 and GNU g++ on your PATH:

```sh
python verify.py
```

With uv, the following command installs the pinned Zig compiler into an isolated environment, compiles the official C++ checker natively, and runs it:

```sh
uv run --no-project --with ziglang==0.13.0 python verify.py --compiler ziglang
```

The script fetches the official checker source, the X input data and the published baseline, verifies their SHA-256 checksums, then compares the baseline with [the contributed cut tree](X2_solution.csv). It also checks that every internal node has the branch type and that the leaf IDs match all 247 requested pieces exactly once. The compiler uses a compatibility header for the GCC-specific `stdint-gcc.h` include. The original checker must print `VALID SOLUTION` twice and report **4057577** and **3839297**. This layout uses the semicolon delimiter expected by the organizer checker. [Same layout in the PR's comma-delimited format](https://github.com/anotb/packingsolver/blob/0e89739a5ec0f4a78b29dc5cf660107137d9c7fb/data/rectangle_solutions/roadef2018/X2_solution.csv)

## Repeat the search

The first pass fixed sheets 1–6 of the published layout and repacked the 52 pieces on sheets 7 and 8, producing a 970 mm strip. The second pass kept the first 4,515 mm of sheet 1 fixed and jointly repacked its remaining pieces with those on sheet 8. Moving these 37 pieces produced the 990 mm strip.

To rerun the second pass from the pinned 970 mm layout and check its result:

```sh
uv run --no-project --with packingsolver==0.1.1401 python replay_stage2.py --seconds 9
uv run --no-project --with ziglang==0.13.0 python verify.py --compiler ziglang --solution stage2-rerun.csv
```

To repeat the earlier 55-second pass from the published baseline, run `uv run --no-project --with packingsolver==0.1.1401 python search.py --seconds 55`. It writes `rerun.csv`. Run `verify.py` with `--solution rerun.csv` to check it. Timed searches can return different layouts on another machine. The saved cut tree can be checked independently.
