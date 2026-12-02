# Early-data freeze

The first six 25-year means from each of the ten abrupt quadrupling runs have now been fitted. The published files fix both early-window tolerances and numerical envelopes before the temperatures for years 551–600 or 951–1,000 are opened.

- [Input means and extremal witnesses](spectra.json) and [certified bounds](early-bounds.json).
- [Independent continuum check](independent/check.py) and [its witnesses](independent/certificates.json).
- [Pairs of positive spectra](independent/shared.json) that agree exactly in their first six simulated block means. One pair per model also shares its equilibrium, caps that equilibrium at twice the last observed early mean, and has nonnegative warming immediately after the step. This cap is an additional sensitivity chosen and fitted before reading late temperatures. It is not an estimate of the equilibrium.

The full published source archive is included to make the later evaluation reproducible. Only the first 150 temperature values per model were used to fit the ranges and construct these pairs.
