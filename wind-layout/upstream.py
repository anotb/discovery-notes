"""Download the five hash-pinned public IEA files used by the original comparison."""

import hashlib
from pathlib import Path
import tempfile
from urllib.request import urlopen


COMMIT = "41d7290b8cc9bf3d90b25d844312f4790037806d"
BASE = f"https://raw.githubusercontent.com/jaredthomas68/thomas2022-8-opt-algs-wflop/{COMMIT}/"
DEFAULT_CACHE = Path(tempfile.gettempdir()) / f"iea37-cs4-{COMMIT[:12]}"
SOURCES = {
    "src/physics-models/provided_model.py": "0070928822b12aac25459c5ede8189f0e5e497f281c351c0d3b9eda4d656fbc4",
    "src/input-files/farms/iea37-boundary-cs4.yaml": "3e7cbe4701395feadb0d03538403168606ffb0077ae905c195c79e5ba7d2b038",
    "src/input-files/turbines/iea37-10mw.yaml": "3ff132ad619f5b978718ec203b88f5850b86bb17d879f381e757a54d391568b9",
    "src/input-files/wind/iea37-windrose-cs4.yaml": "5dd4a697dcf6ad49699c9054e06614b73292e48a89d33678501a3dad305879bb",
    "results/optimization-results/debo.yaml": "bcb8b1686171f897d46ee9657bba177ebfcf3cc63fc7f79ad0477b47e051f019",
}


def fetch(directory):
    directory.mkdir(parents=True, exist_ok=True)
    for remote, digest in SOURCES.items():
        path = directory / Path(remote).name
        if path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == digest:
            continue
        with urlopen(BASE + remote, timeout=30) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Unexpected checksum for {remote}")
        path.write_bytes(data)
