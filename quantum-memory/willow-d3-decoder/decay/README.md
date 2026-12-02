# Replaying the paper's distance-three error-per-cycle figure

| Released neural decoder | Error per cycle | With the combined rule | Paired change (percentage points, 95% interval) |
| --- | ---: | ---: | ---: |
| Even/odd split | 1.70685% | 1.68152% | −0.02533 [−0.02975, −0.02085] |
| AlphaQubit trained on acquisitions 0–2 | 1.69670% | 1.67727% | −0.01943 [−0.02390, −0.01498] |

Both rows use acquisition 3 and the 3.9 million shots at the thirteen durations appearing in Fig. 2c, 5 to 29 rounds in steps of two. This grid saved 7,334 and 4,699 wrong logical calls, respectively. The error-per-cycle fit is secondary to the prespecified per-shot comparison.

Within a patch, the calculation averages X/Z error probabilities at each duration, fits an exponential with free amplitude by ordinary least squares, and then averages the three patch rates. This reproduces every one of Google's 39 causal-neural shot probabilities in Fig. 2c to within 0.000001 and every per-patch rate in Fig. 2d to within 0.000014 percentage points. Supplementary Information section C also describes fitting the bases separately; following that description produces changes of −0.02804 and −0.02010 percentage points. The two ways of averaging give the same overall direction. The paper identifies its memory decoder as AlphaQubit, and the archive documents the earlier-acquisition training split for `neural_network_decoder`. [Google Quantum AI, Fig. 2](https://www.nature.com/articles/s41586-025-09061-4) · [Supplementary information](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-025-09061-4/MediaObjects/41586_2025_9061_MOESM1_ESM.pdf) · [Archive](https://doi.org/10.5281/zenodo.14238944)

For the causal decoder, fitted error per cycle decreased on the east, north and west patches by 0.01291, 0.04150 and 0.00390 percentage points, respectively. The west patch's individual interval includes zero. For the even/odd decoder, each individual interval excludes zero. Intervals are 30,000 paired bootstrap resamples within each original patch, basis and duration. They represent shot noise conditional on these runs and decoders; the individual patch intervals have no simultaneous-coverage adjustment.

In the all-duration result the three 20-round X measurements contribute 4,741 of 12,272 net saved decisions for the even/odd comparison and 5,054 of 9,927 for the causal comparison. Omitting them leaves 7,531 and 4,873. Those runs fall outside Fig. 2's duration grid.

Run `python fit.py heldout.json` with NumPy. To verify the published baseline against the article's vector graphics, run `python plot_check.py path/to/nature-article.pdf heldout.json` with NumPy and PyMuPDF. The ordered estimates in the JSON use the east, north and west patches.
