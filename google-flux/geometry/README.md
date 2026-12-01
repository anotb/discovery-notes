# Reading the Fig. 5b,c hardware snapshots

The 17 green diamonds in the Zenodo diagram measure links on a rectangular grid with 12 vertices and six plaquettes. Device labels are printed below in the orientation of the Zenodo image. A bracketed number is a link, and an unbracketed number marks a vertex. The qubit at each such vertex is a Trotter ancilla, distinct from the vertex charge, which is computed from the incident link bits. The six plaquette-centre ancillas are omitted.

```text
 0 --[ 5]-- 10 --[15]-- 20 --[25]-- 30
 |           |           |           |
[1]        [11]        [21]        [31]
 |           |           |           |
 2 --[ 7]-- 12 --[17]-- 22 --[27]-- 32
 |           |           |           |
[3]        [13]        [23]        [33]
 |           |           |           |
 4 --[ 9]-- 14 --[19]-- 24 --[29]-- 34
```

The two static charges live outside this diagram. Their fixed external links enter vertices 2 and 32. The route between the attachment vertices that was excited during preparation runs through links **7, 13, 19, 23, 27**. It arches upward in the published Fig. 4a and downward in the Zenodo image. An independent orientation check comes from the archived Fig. 4 time-zero local `Z` values at `he=1.4`. Only these five links have negative mean Z, from −0.857 to −0.910. This check uses a stored initial-state quantity. The connectivity observable itself must be evaluated from Fig. 5b,c ordinary Z-basis shots.

For each packed integer, bit position zero is the least-significant bit. Use the row's `qubit_order` to assign positions to physical labels. Occupied links are measured bits of one, with Z eigenvalue −1. In the no-string arm the charge indicator at a vertex is the XOR of its incident link bits. In the string arm XOR the indicator with one at vertices 2 and 32 to account for the exterior links. No change to the measured link bits is needed. For the comparable Fig. 5 circuit, the public ReCirq notebook passes its two boundary sites to `plaquette_bitstrings` for the string preparation and omits them for the vacuum preparation.

The final Nature Hamiltonian, Eq. (1), has terms −h_E ΣZ and −λ ΣX. The Fig. 5b,c archive has `Je=Jm=1`, `he=1.4`, `lambda` of 0, 0.25 or 0.50, and `dt=0.3`. Step 9 is time 2.7. The [2024 preprint](https://arxiv.org/pdf/2409.17142v1) instead calls the coefficient of Z the field h_M and the coefficient of X the field h_E. The archived columns match the final publication. The authors heralded on all measured Trotter ancillas returning to zero. The excitation-number postselection used for Fig. 3 and the vertical-mirror assignment used for portions of Fig. 4 do not apply to Fig. 5.

The `qubit_order` for the initial-string file runs from 0 to 34 in increasing order. Its first shot word, 143138944, has exactly the five initialized links set. Each condition concatenates 30 equal-length blocks of raw shots corresponding to independent random compilations. For example, at λ=0.50, step 9, heralding retains 12,416 of 19,979,940 shots, with between 328 and 513 shots per block. Computing each block's occupation and then averaging the 30 answers recovers all 60 stored Fig. 5c initial-string probabilities to floating-point precision. In these labels, A1 is vertex 14 (links 9, 13, 19) and A2 is vertex 10 (links 5, 11, 15). At the last step and largest coupling, their probabilities are 0.451145931 and 0.313835514, respectively. The separate [verifier](check_fig5c.py) reads the raw integers and checks these curves.

For the vacuum series, averaging the charge probability on vertices 10 and 14 recovers the 30 plotted values to 6 × 10⁻¹⁷. The Fig. 5b archive member names its data column `A_v differences`. All 36 values in this column equal P(vacuum) − P(string) to 1.2 × 10⁻¹⁶. With P = (1 − ⟨A⟩)/2, this is half of ⟨A⟩string − ⟨A⟩vacuum, the quantity printed in the figure caption. For example, at λ=0.50 and vertex 14 the stored value is −0.155038 to six decimals. This factor affects the numerical scale of the archived array. The sign and the distribution of excess charge across vertices are the same in both conventions.

A connected occupied-link component diagnoses an available route in an individual measurement. It does not assign a history to a string. A component can include cycles and branch vertices, and extra dynamical charges can coexist with a route. Vacuum loops can also connect the two interior attachment vertices. Compare matched no-string shots and the λ=0 string arm, where the ideal dynamics conserve every vertex parity. In the zero-dynamical-charge sector, the interior graph has precisely two odd vertices, 2 and 32, so a route **must** exist by the handshaking lemma applied separately to each connected component. Conditioning on that sector would make the central measurement tautological. At nonzero λ, report this quantity without fixing the number of dynamical charges.

**Replay**

Extract the two raw `fig5bc_raw_bitstrings_*.pkl` members and the two plotted members `fig5c_results.pkl` and `fig5b_heatmap_results.pkl` from the authors’ Fig5.zip into a directory. Use Python 3.11 or higher with NumPy 2 and pandas. Run the two commands below from this directory's parent. The script checks each source member's SHA-256 before reading it and writes count summaries. Running the second preparation also checks the 12-site heatmap against both preparations.

```sh
python geometry/check_fig5c.py initial_string --inputs /path/to/extracted-members
python geometry/check_fig5c.py no_initial_string --inputs /path/to/extracted-members
```

**Sources**

- [Cochran et al., final Nature paper and supplement](https://arxiv.org/pdf/2409.17142v2), Eq. (1), Figs. 4 and 5, Methods sections “Post-selection” and “Symmetry”, and Supplementary Fig. S8.
- [Zenodo record 15008487](https://zenodo.org/records/15008487), `README.rtf`, `qubit_mapping.png`, `Fig4.zip/fig4_results.pkl` and `Fig5.zip`.
- [ReCirq lattice gauge notebook, fixed revision](https://github.com/quantumlib/ReCirq/blob/e9f8b5aea594e4f32889696a7907bbde7bb6bf71/docs/lattice_gauge/lattice_gauge.ipynb), section “String Breaking”.
