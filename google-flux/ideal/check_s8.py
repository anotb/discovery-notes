"""Compare exact local predictions with vector polylines of the published Fig. S8a."""
import csv
import argparse
import hashlib
from pathlib import Path

import numpy as np
import pymupdf

BASE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("pdf", type=Path)
args = parser.parse_args()
with args.pdf.open("rb") as f:
    expected = "16077d61a7adcf5257df7d7f8342e36a5fc73b4ea663c7b3fb18630248df82f6"
    if hashlib.file_digest(f, "sha256").hexdigest() != expected:
        raise ValueError("Use the final arXiv v2 PDF, including its supplement.")
curves = list(csv.DictReader((BASE / "probabilities.csv").open()))
p = pymupdf.open(args.pdf)[34]
paths = p.get_drawings()
# Plot paths on the printed supplement page 12. Each segment corresponds to one dt.
# Tick marks 20, 25, 30 are 0, 0.2, 0.4. Separate panels use the same scale and a
# small vertical translation, so use each theory curve's known zero-time origin.
scale = (paths[20]["rect"].y0 - paths[30]["rect"].y0) / 0.4
for index, coupling, prep, site in (
    (169, 0.25, "string", "A1"), (180, 0.25, "string", "A2"),
    (276, 0.5, "string", "A1"), (287, 0.5, "string", "A2"),
    (298, 0.5, "vacuum", "A1"),
):
    segments = paths[index]["items"][:10]
    assert all(kind == "l" for kind, _, _ in segments)
    assert np.allclose(np.diff([start.x for _, start, _ in segments]), 6.56, atol=0.02)
    ordinate = np.array([(segments[0][1].y - start.y)/scale for _, start, _ in segments])
    for formulation in ("recirq", "paper"):
        predicted = np.array([float(row[site]) for row in curves if
                              row["formulation"] == formulation and row["preparation"] == prep
                              and float(row["coupling"]) == coupling])
        rms = np.sqrt(np.mean((predicted-ordinate)**2))
        if formulation == "recirq":
            assert np.max(np.abs(predicted-ordinate)) < 0.00015
        print(formulation, prep, coupling, site, f"RMS {rms:.7f}")
