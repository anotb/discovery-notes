# What if the detector is a little out of position?

On a 75-point grid of placement errors, the candidate's **worst** six-wavelength score was **51.17%**, compared with **49.42%** for the parent. The candidate improved the score at 51 of the 75 paired settings. The largest observed loss at a matched setting was 0.61 percentage points. The two nominal designs are offset by the same error in each comparison.

The grid takes all combinations of lateral errors −20, −10, 0, +10 and +20 nm in each axis and depth errors −50, 0 and +50 nm. The lowest scores occur at different points for the two designs. This is a sensitivity calculation over sampled placements. It does not model fabrication yield or certify a continuous tolerance interval. [All summaries, including a wider ±50 nm sampled grid](results.json)

The official solver generates the complex electric and magnetic fields of the parent at 2.0 µm. Angular-spectrum propagation and direct integration of the normal Poynting flux over each subpixel give both layouts at every sampled offset. Translation symmetry is exact for the periodic structure; finite field sampling introduces a small numerical error. At the nominal candidate location the propagated score is 52.4471%, compared with 52.4436% in the direct six-wavelength simulation.

From this directory run:

```sh
uv run --python 3.12 fields.py /tmp/bayer-fields
uv run --with numpy --with scipy python register.py /tmp/bayer-fields
```
