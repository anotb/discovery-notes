# Independent replay of the six-round checks

The later Willow archive includes the underlying measurements. This replay converts all 200,000 held-out records to detector bits with Stim and compares every byte to the release. It independently propagates single- and two-qubit Pauli faults backwards in each noisy circuit. All alternatives of a given depolarizing channel belong to one physical location. The resulting nonzero fault signatures also match Stim's undecomposed detector error model.

Across the 44 circuits, the latest location that can affect the first window and the earliest location that can affect the second are 94 Stim ticks apart. These are circuit instruction boundaries. The argument allows correlations among faults drawn from the same independent source if the source spans fewer than 94 tick intervals. Shot-to-shot variation can still correlate the two windows when it changes both sets of error rates.

For each of the four calibration/basis combinations, the observed quantity is the mean signed excess probability that the same check fires in both selected windows. Let X be an adjacent-shot pair's signed dot product divided by 72. Its range is [-1/2,1/2]. For independent pairs, possibly with different expectations across durations, the product of (1+X-m) has expectation at most one when m is the mean of their expectations, by the arithmetic-geometric mean inequality. The same argument applies to the product of (1-X+m). Inverting Markov bounds for the two fixed products and assigning 0.05/8 to each gives simultaneous 95% confidence intervals for all four combinations. Identically distributed, independent shots within an adjacent pair give this contrast its usual covariance interpretation. Opposite effects at different checks can cancel.

To check the stored summaries with Python's standard library:

```sh
python confidence.py
```

To rerun the later acquisition from its original archive, install NumPy and Stim, then run:

```sh
python audit.py --archive google_reinforcement_learning_qec.zip --output result.json
python confidence.py
```

For the earlier, independent 2024 acquisition, extract the official archive and point this command to the folder containing `google_superdense_color_code_d3_d5`. The script reads every eligible original shot, keeps repeated coordinates within a shot together for the randomization bound, and checks all four supplied detector models at each duration and basis. The randomization swaps every odd block together between the two adjacent records in each pair. The fixed six-round result is 5,823,609 joint detections versus 5,799,042 after crossing the records. The registered four-layer guard uses the detector files’ literal time coordinates: their final readout is labelled three greater than the number of syndrome rounds. As a sensitivity check, assigning that boundary to its physical round gives a maximum single-fault span of one and lets more interior pairs enter. The two guards give 0.775 and 0.749 excess coincidences per 10,000 comparisons, respectively.

```sh
python audit_offsets.py /path/to/extracted/archive --output legacy.json
python audit_offsets.py /path/to/extracted/archive --round-index --output legacy_round_index_sensitivity.json
```

Google Quantum AI released both datasets under CC BY 4.0. [2024 colour-code experiment](https://doi.org/10.5281/zenodo.14238944) · [Later Willow experiment](https://doi.org/10.5281/zenodo.18896801)
