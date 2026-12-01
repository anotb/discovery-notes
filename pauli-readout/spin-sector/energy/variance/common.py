"""Shared paths and state-blind allocation policy for the LiH fixed-shot comparison."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parents[2]
SHOTS = PACKAGE / "spin-sector/shots"
sys.path.insert(0, str(SHOTS))
from freeze import fixed_alloc, read as read
from score import ground as ground, score as score, walsh as walsh
import numpy as np


def freeze_scores(tables, bases, constant):
    uniform = np.full(len(bases), 1_000_000 // len(bases))
    uniform[: 1_000_000 % len(bases)] += 1
    half = np.ptp(tables, axis=1) / 2
    return dict(
        scores=tables,
        bases=np.array(bases),
        constant=np.array(constant),
        uniform=uniform,
        bounded=fixed_alloc(half),
        half_range=half,
    )
