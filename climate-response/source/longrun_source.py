"""Read selected years of the CC0 LongRunMIP global-annual anomaly archive."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np
from scipy.io import netcdf_file


ARCHIVE = Path(__file__).with_name("rugenstein.zip")
SHA256 = "d466022efaacfd968d13ae0b03bf883bcb76edc29a7ed239a92cadb7e88ac741"
URL = "https://mountainscholar.org/bitstreams/f63dbed4-fe96-406b-a186-5d9ed4be04f5/download"


def annual_anomalies(start_year=1, end_year=150, variable="tas", experiment="abrupt4x", archive=ARCHIVE):
    """Return each eligible model's requested interval, inclusive, one-based."""
    if not 1 <= start_year <= end_year:
        raise ValueError("Specify a nonempty interval of one-based simulation years")
    if variable not in {"tas", "netTOA"} or experiment not in {"abrupt2x", "abrupt4x"}:
        raise ValueError("Unrecognized LongRunMIP variable or experiment")
    data = Path(archive).read_bytes()
    if sha256(data).hexdigest() != SHA256:
        raise ValueError("Original archive differs from the published source used here")
    pattern = re.compile(rf"Lmip/{variable}_([^_]+)_{experiment}_([0-9]+)_anom\.nc")
    arrays = {}
    with ZipFile(BytesIO(data)) as container:
        for member in container.namelist():
            match = pattern.fullmatch(member)
            if not match or int(match[2]) < end_year:
                continue
            with netcdf_file(BytesIO(container.read(member)), mmap=False) as nc:
                v = nc.variables[variable]
                values = np.asarray(v[start_year - 1:end_year], dtype=float).copy()
                assert len(values) == end_year - start_year + 1
                assert np.isfinite(values).all() and (values != v._FillValue).all()
            arrays[match[1]] = values
    return arrays
