# How much does 150 years of simulated warming tell us about year 1,000?

This check uses the ten abrupt CO₂ quadrupling runs with at least 1,000 years in Maria Rugenstein’s LongRunMIP deposit, DOI 10.25675/10217/232176. Use the published control-adjusted annual global mean surface air temperature anomalies. Keep the response to quadrupling in kelvins. The original ZIP has SHA-256 d466022efaacfd968d13ae0b03bf883bcb76edc29a7ed239a92cadb7e88ac741. We have inspected the archive structure, variable definitions and record lengths. No temperatures after year 150 or published model-by-model end values have been examined for this test.

For each model use only the six successive 25-year means from years 1–150. Round these inputs to the nearest 0.0001 K, ties to even. Fit the class

$$
B_j=a+\int_{[0,1]}(1+z+\cdots+z^{j-1})\,d\mu(z),\qquad B_0=a.
$$

Here $B_j$ is a 25-year mean, $a$ is a freely fitted first block and $\mu$ is a finite nonnegative measure. This assumption permits any positive combination of exponentially decaying contributions to warming increments, including the closure at very short and very long timescales. It does not impose an equilibrium temperature. Establish the full range of compatible mean warming in years **951–1,000** allowing each of the six early means to differ from the fitted value by at most **0.10 K**. Use the equal average of bins 38 and 39, indexed from zero. Verify extremal ranges with attainable positive witnesses and continuum-wide bounds, or label a numerical result as such. Record infeasible early fits explicitly.

Freeze the protocol and the primary fitted envelopes before opening the late temperatures. Then report each model’s envelope, width and whether its unrounded late mean falls between the endpoints. No tolerance is added to the holdout. An observation beyond a boundary by less than the certificate uncertainty is indeterminate. Report coverage among feasible cases, and failures to fit the early means separately. Also report whether classified models produce intervals wider than 1 K. These are conditional bounds on a response class, not probability intervals or estimates of Earth's sensitivity.

Secondary checks repeat the calculation for years 551–600 (bins 22 and 23), for early tolerances 0.05 and 0.20 K, and, at 0.10 K, for component time constants between 1 and 5,000 years. As an identifiability check, seek pairs of positive finite spectra that share exactly the same six early block means inside each model's tolerance while diverging by year 1,000. Record the attained differences and distinguish those shared means from the original observed means.

For context, report absolute errors of (i) persisting the last early block mean, (ii) extending the last increment linearly in block index, and (iii) an exponential extrapolation using the ratio of the last two increments whenever both are positive and the ratio is strictly below one. Record the unavailable cases for (iii). These are point predictions; do not score an interval midpoint as a trained predictor. The ten models are a convenience sample and may share model components. Hold the late outcomes unopened until the primary freeze even if the early fits are poor.
