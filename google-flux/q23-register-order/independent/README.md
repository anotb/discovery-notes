# Independent check of the Fig. 4 Q23 register

Each of the seven raw Q23 dataframes lists numbered qubits 0 through 29, then the Hadamard auxiliary label `a`, then 30 through 34. The dataset README specifies least-significant-bit-first order. That puts `a` at bit 30, counting from zero. Moving `a` to bit 25, immediately before physical qubit 25, substantially improves agreement with the authors’ deposited real autocorrelation. Physical Q23 stays at bit 23 in both interpretations. [Cochran et al., dataset and register documentation](https://zenodo.org/records/15008487) · [Measurement protocol](https://doi.org/10.1038/s41586-025-08999-9)

The zero-time control only uses the experimental input state. It tests every insertion slot in both bit orders. For each candidate it measures postselection acceptance and the local parity in each half of the record. The score is the sum of squared deviations from unit acceptance, unit first-half autocorrelation and zero second-half autocorrelation. Slot 25 in little-endian order wins separately at all seven fields. The declared orders for the Q15 and Q19 controls tie for first with their adjacent tag/probe swap, which gives the same parity and herald mask.

We compared the selected decoding against the authors’ `ZZ` numbers at the remaining nine times in each of the three fields included in `fig4_results.pkl`. The first half of each raw row was split into 15 consecutive equal-size blocks. Within each block we average the product of the tag and final Z signs on accepted shots. The exported data contain the shot order but do not explicitly identify the random circuit compilations or label the two phase groups.

| Model for the 27 nonzero-time Q23 values | Equal block weights, RMSE | Pooled shots, RMSE |
| --- | ---: | ---: |
| Labels printed in the dataframe | 0.455006 | 0.454669 |
| Move the auxiliary label from slot 30 to 25, preserving numbered-qubit order | 0.010453 | 0.011083 |
| Swap only slots 25 and 30, keeping all other labels in place | 0.241923 | 0.240978 |

The first-half, equal-block-weight RMSE on the two neighboring controls under their declared assignments was 0.011815 for Q15 and 0.019126 for Q19 (27 points each). For Q23 the shifted order also specifies which bits to postselect. Among the ten choices of two local herald bits from slots 26 through 30, choosing 27 and 29 gives the closest agreement. The next-best pair, 26 and 29, has RMSE 0.023794. The source’s other numbered-bit assignments are assumed here. Permutations within the remaining unused labels, or between indistinguishable heralds, can give exactly the same two-time correlator. The result identifies a practical raw-data reading convention. The hardware mapping and the cause of the discrepancy require confirmation from the experimenters.

## Reproduce

From this directory, run `python check.py` with NumPy installed to replay the comparison from the included integer counts. For a full replay, extract the seven Q23 pickle files at all fields and the six Q15 and Q19 files at fields 0.1, 0.6 and 1.4 from `Fig4.zip`. Supply the path to `fig4_results.pkl` from the same archive. The program reads the raw frames through an allowlisted pandas reader, checks the source SHA-256 values against the saved receipt, and reconstructs all the counts and slot scans. The compact receipt includes the common initial-state controls and records each block’s accepted sample count and signed parity sum.

```sh
uv run --no-project --python 3.12 --with pandas==2.2.3 python check.py --raw-dir /path/to/files --summary /path/to/fig4_results.pkl
```

The bundled statistics are derived from Cochran and colleagues’ [CC BY 4.0 dataset](https://zenodo.org/records/15008487).
