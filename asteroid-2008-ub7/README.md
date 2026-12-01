# Three candidate pre-discovery images of asteroid 2008 UB7

![Blink of three Spacewatch exposures, with cyan ticks following the predicted position of 2008 UB7](ub7.gif)

Across three images taken at Kitt Peak on October 20, 2008, a faint source travels 145 arcseconds in 43 minutes. **If the identification is accepted, the observed arc of 2008 UB7 grows from 4.87 to 10.98 days.** The first exposure is the faintest. In the blink, the stars stay fixed and the cyan ticks mark the predicted position. The lower panel subtracts the stationary sky. [NASA archive search](https://catch-api.astro.umd.edu/caught/78810a19d1bb4307b502c194c0e6134d) · [JPL object record](https://ssd-api.jpl.nasa.gov/sbdb.api?sstr=2008%20UB7)

**Observing credit belongs to R. S. McMillan and Spacewatch.** We searched the archive and measured the source positions. After calibration against Gaia stars, they land 0.42″, 0.11″ and 0.24″ from JPL's predicted positions. A separate reduction used the first and last images to predict the middle position within 0.37″. A trial orbit fit reduced the formal uncertainty in the semimajor axis by about 1.3% under its assumed weights. The effect on impact probabilities remains unverified. [First original FITS](https://sbnarchive.psi.edu/pds4/surveys/gbo.ast.spacewatch.survey/data/2008/10/20/sw_1062_13.02_2008_10_20_03_24_40.005.fits) · [Second FITS](https://sbnarchive.psi.edu/pds4/surveys/gbo.ast.spacewatch.survey/data/2008/10/20/sw_1062_13.02_2008_10_20_03_46_21.005.fits) · [Third FITS](https://sbnarchive.psi.edu/pds4/surveys/gbo.ast.spacewatch.survey/data/2008/10/20/sw_1062_13.02_2008_10_20_04_08_05.005.fits)

**Review status, December 1, 2026 UTC.** We sent the candidate observations to the Minor Planet Center's Singletons and Archival Observations Committee. External review and catalog acceptance are pending. The 69 published observations used in our comparison begin on October 26. ESA and Catalina previously reported other archival measurements of this asteroid. [MPC archival review](https://docs.minorplanetcenter.net/mpc-ops-docs/data-and-services/sarc/) · [ESA's prior work](https://neo.ssa.esa.int/-/the-power-of-precoveries) · [JPL Sentry](https://ssd-api.jpl.nasa.gov/sentry.api?des=2008%20UB7)

## Replay the image checks

With Python and `uv` available, run these commands from this folder. The first analysis downloads the three FITS files from NASA. The packet includes the individual measurements, source hashes, duplicate checks and experimental orbit-fit results. [Download replay packet](replay.zip)

```sh
python -m zipfile -e replay.zip replay
cd replay
uv run --no-project --with astropy --with scipy python arcsearch/ub7.py
uv run --no-project --with astropy --with scipy python ub7audit/check.py
```
