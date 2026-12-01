"""Replay the original whole-day six-station scan and check the two nominated times."""

from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
import json

import numpy as np
from obspy import read
import requests
from scipy.signal import butter, find_peaks, oaconvolve, sosfiltfilt


ROOT = Path(__file__).resolve().parent
INPUT = json.loads((ROOT / "search-inputs.json").read_text())
DAY_ZERO = datetime(2026, 11, 28, tzinfo=timezone.utc).timestamp()
SEARCH = ["PDR", "LAF", "FMP", "LCG", "STS", "DJJ"]
HOLDOUT = ["RPV", "SMF2", "WTT2", "BHP", "DLA", "CIA"]
SAMPLE_RATE = 25
WINDOW = 8 * SAMPLE_RATE
SEARCH_END = (86400 - 45) * SAMPLE_RATE
TARGETS = ["2026-11-28T21:53:09.92+00:00", "2026-11-28T23:32:02.48+00:00"]


def station_data(station):
    directory = ROOT / "data"
    directory.mkdir(exist_ok=True)
    filename = f"CI{station:_<5}HHZ___2026332.ms"
    path = directory / filename
    if not path.is_file():
        uri = f"https://scedc-pds.s3.us-west-2.amazonaws.com/continuous_waveforms/2026/2026_332/{filename}"
        response = requests.get(uri, timeout=120)
        response.raise_for_status()
        path.write_bytes(response.content)
    if sha256(path.read_bytes()).hexdigest() != INPUT["stations"][station]["sha256"]:
        raise ValueError(f"Unexpected archive checksum for {station}")
    stream = read(str(path))
    if len(stream) != 1 or stream[0].stats.npts != 8640000 or stream[0].stats.sampling_rate != 100:
        raise ValueError(f"Expected a continuous 100 Hz UTC day at {station}")
    sos = butter(4, [2, 9], btype="bandpass", fs=100, output="sos")
    return sosfiltfilt(sos, stream[0].data)[::4].astype("float32")


def rolling_norm(data):
    values = np.asarray(data, dtype="float64")
    sums = np.r_[0, np.cumsum(values)]
    squares = np.r_[0, np.cumsum(values * values)]
    variance = squares[WINDOW:] - squares[:-WINDOW] - (sums[WINDOW:] - sums[:-WINDOW])**2 / WINDOW
    return np.sqrt(np.maximum(1e-20, variance)).astype("float32")


def offset(event, station):
    site = INPUT["stations"][station]
    distance = np.hypot((site["lat"] - event["lat"]) * 111, (site["lon"] - event["lon"]) * 92)
    return round((np.hypot(distance, event["dep"]) / 5.8 - .65) * SAMPLE_RATE)


def centered_slice(trace, index):
    values = trace[index:index+WINDOW].astype("float64")
    return values - values.mean()


def replay():
    names = SEARCH + HOLDOUT
    with ThreadPoolExecutor(4) as pool:
        traces = dict(zip(names, pool.map(station_data, names)))
    window_norms = {station: rolling_norm(traces[station]) for station in SEARCH}
    peaks = []
    for event in INPUT["templates"]:
        score = np.zeros(SEARCH_END, dtype="float32")
        for station in SEARCH:
            shift = offset(event, station)
            index = round(event["t"] * SAMPLE_RATE) + shift
            template = traces[station][index:index + WINDOW].copy()
            template -= template.mean()
            template /= np.linalg.norm(template)
            cov = oaconvolve(traces[station], template[::-1], mode="valid")
            valid = slice(shift, shift + SEARCH_END)
            score += cov[valid] / window_norms[station][valid] / len(SEARCH)
        indices, _ = find_peaks(score, height=.33, distance=5 * SAMPLE_RATE)
        for index in indices:
            t = index / SAMPLE_RATE
            if abs(t - event["t"]) >= 15:
                peaks.append((round(float(score[index]), 4), t, event))
    kept = []
    for hit in sorted(peaks, key=lambda h: -h[0]):
        if all(abs(hit[1] - other[1]) >= 3 for other in kept):
            kept.append(hit)
    print(f"{len(kept)} distinct triggers from {len(INPUT['templates'])} templates")
    for target in TARGETS:
        t = datetime.fromisoformat(target).timestamp() - DAY_ZERO
        value, found, event = min(kept, key=lambda h: abs(h[1] - t))
        if abs(found - t) > .04:
            raise ValueError(f"Specified candidate was not recovered at {target}")
        withheld = []
        for station in HOLDOUT:
            shift = offset(event, station)
            ref = centered_slice(traces[station], round(event["t"] * SAMPLE_RATE) + shift)
            data = centered_slice(traces[station], round(found * SAMPLE_RATE) + shift)
            corr = ref @ data / (np.linalg.norm(ref) * np.linalg.norm(data))
            withheld.append(round(float(corr), 4))
        print(f"{target}  {event['id']}  search={value:.4f}  held={np.mean(withheld):.4f}")


if __name__ == "__main__":
    replay()
