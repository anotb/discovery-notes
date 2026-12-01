# Two candidate aftershocks near Manhattan Beach, California

Two signals recorded on **November 28, 2026**, at **21:53:09.92 and 23:32:02.48 UTC**, resemble cataloged aftershocks of that morning's M5.0 Manhattan Beach earthquake. We sent the candidates to the Southern California Earthquake Data Center (SCEDC) for analyst review on December 1, 2026. Catalog acceptance, absolute locations and magnitudes remain unverified. The times are template-aligned estimates on a 0.04-second search grid. [Mainshock record](https://earthquake.usgs.gov/earthquakes/eventpage/ci41581136)

![Candidate and reference acceleration waveforms on separate instruments at two sites](acceleration-check.png)

| Candidate UTC, November 28 | Cataloged reference | Discovery / broadband holdout mean r | Best strong-motion r at NP.5499 / CI.MIS | Nearest published SCSN origin |
|---|---|---:|---:|---|
| 21:53:09.92 | [ci41581736](https://earthquake.usgs.gov/earthquakes/eventpage/ci41581736), M2.78 | .416 / .410 | .828 / .751 | ci41581792, 59.35 s earlier |
| 23:32:02.48 | [ci41581936](https://earthquake.usgs.gov/earthquakes/eventpage/ci41581936), M2.60 | .443 / .364 | .720 / .759 | ci41581952, 53.72 s earlier |

## How the signals were found

We searched a complete UTC day on six stations using 19 cataloged aftershocks as templates. The statistic averages signed normalized correlation in eight-second windows filtered to 2–9 Hz. Source-to-station distance determines each window's position. A single origin-time shift is applied across the network. Of 39 distinct triggers besides the templates' self-matches, 30 lay within three seconds of a cataloged origin. Six other broadband stations were held out of the search and used during candidate selection. Template coordinates, UTC times and SHA-256 checksums for the twelve archived MiniSEED files are in [search-inputs.json](search-inputs.json).

An additional check used instruments held out of both stages. We requested three-component acceleration data from eight sites. Two had complete usable data for both candidates and template signal-to-noise ratios above the cutoff: NP.5499 and CI.MIS. We filtered the waveforms to 4–15 Hz. At NP.5499 the highest correlations for both candidates were at −0.02 seconds from their original alignments; at CI.MIS both were at zero shift. With the time fixed at both sites, mean correlations were .577 and .414. No tested common time shift out of 680 exceeded either candidate's own fixed-time score. The comparison windows overlap, and the candidates were selected after a search, so these counts do not establish a false-alarm probability.

The initial catalog was retrieved at **02:32 UTC on December 1, 2026**. A second comparison at **02:43 UTC that day** checked USGS ComCat within 200 km, the SCSN regional service within 2°, and the sequence-specific SCSN double-difference catalog. All three lacked an origin at either candidate time. The catalogs share network data and are subject to revision. The dated comparison preserves the query URLs, response hashes and neighboring events. Detection by an unpublished network process remains possible. [Catalog comparison](catalog-check.json) · [SCSN double-difference catalogs](https://scedc.caltech.edu/data/alt-SCSN-dd.html)

## Replay

From this directory, run the following commands using Python 3.12 through `uv`. The quick check fetches small original waveform windows from the SCEDC FDSN service. The optional discovery replay downloads about 190 MB of continuous data and verifies the archive file hashes. The scripts cache downloaded data in `data/`.

```sh
# Independent strong-motion check, then reproduce the figure.
uv run --python 3.12 --with obspy --with scipy --with requests python accelerometers.py
uv run --python 3.12 --with obspy --with scipy --with requests --with matplotlib python figure.py

# Original full-day discovery scan, followed by its six-station holdout.
uv run --python 3.12 --with obspy --with scipy --with requests python discovery.py
```

The figure displays one component per station, chosen from the reference signal alone. Each panel applies the lag of the best three-component correlation within ±0.10 seconds and normalizes the two displayed traces independently.

Observations are credited to the Southern California Seismic Network, USGS National Strong Motion Project and their station operators. Waveforms are served by the Southern California Earthquake Data Center. [SCEDC data citation](https://doi.org/10.7909/C3WD3xH1) · [CI network](https://doi.org/10.7914/SN/CI) · [NP network](https://doi.org/10.7914/SN/NP)
