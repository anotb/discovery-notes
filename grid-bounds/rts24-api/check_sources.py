"""Compare the bundled inputs with the original PGLib files and certificate catalogue."""

import argparse
import csv
from hashlib import sha256
from io import BytesIO, StringIO
import json
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile


INPUTS = Path(__file__).resolve().parent / "inputs"
CASE = "pglib_opf_case24_ieee_rts__api"
ARCHIVE = "zenodo_pglibcat_v1.0.0_2026-10-23"
ARCHIVE_URL = f"https://zenodo.org/records/23592205/files/{ARCHIVE}.zip?download=1"
ARCHIVE_SHA256 = "fb36ab70af2307dcacb3681e70edb392418e9f6d8a08a9b2cb529624b86a28c4"


def fetch(url):
    with urlopen(url, timeout=120) as response:
        return response.read()


def require(matches, message):
    if not matches:
        raise ValueError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archive", type=Path, help="Read a local copy of the Zenodo ZIP."
    )
    parser.add_argument(
        "--offline",
        action="store_true",
        help="Use the pinned hashes for both PGLib GitHub files.",
    )
    args = parser.parse_args()
    if args.offline and args.archive is None:
        parser.error("--offline requires --archive")
    for version, digest in [
        ("v21.07", "4365abb64cbc42f3786def0a1b1a260e740009f387372f26c5d5c3def4880130"),
        ("v23.07", "4ff9ccae95cb7eb03c5cee3900c6eea651e168cfa1dc30cdee46e3fc1f254d57"),
    ]:
        data = (INPUTS / f"{version}.m").read_bytes()
        require(
            sha256(data).hexdigest() == digest, f"PGLib digest failed for {version}"
        )
        if not args.offline:
            url = f"https://raw.githubusercontent.com/power-grid-lib/pglib-opf/{version}/api/{CASE}.m"
            require(data == fetch(url), f"Upstream and supplied {version} differ")

    raw = args.archive.read_bytes() if args.archive else fetch(ARCHIVE_URL)
    require(sha256(raw).hexdigest() == ARCHIVE_SHA256, "Archive digest mismatch")
    with ZipFile(BytesIO(raw)) as archive:
        model = archive.read(f"{ARCHIVE}/data/pglib_v23.07/api/{CASE}.m")
        require(
            model == (INPUTS / "v23.07.m").read_bytes(),
            "Catalogue model differs from PGLib v23.07",
        )
        results = f"{ARCHIVE}/results/catalogue_2026-10-22"
        witness = archive.read(f"{results}/api/{CASE}/iwit_incumbent_{CASE}.txt")
        require(
            sha256(witness).hexdigest()
            == "6cc8e90a4e4189d5442e6513b289e0a8d93e153e27cc7e04bce7c0db4314e19d",
            "Feasible-box witness digest mismatch",
        )
        fields = {}
        for line in witness.decode().splitlines():
            key, value = line.split(maxsplit=1)
            if key in ("c", "r", "s"):
                fields[key] = value
        require(
            fields == json.loads((INPUTS / "upper-center.json").read_text()),
            "Feasible-box fields differ",
        )
        table = csv.DictReader(
            StringIO(archive.read(f"{results}/ENDPOINTS.csv").decode())
        )
        (record,) = (
            row for row in table if row["set"] == "api" and row["case"] == CASE
        )
        prior = json.loads((INPUTS / "claims.json").read_text())
        require(
            record["L_exact"] == prior["prior_lower"], "Prior lower endpoint differs"
        )
        require(
            record["U_exact"] == prior["external_upper"], "Prior upper endpoint differs"
        )
    print(
        "Verified both release hashes, catalogue model, feasible-box fields, and prior exact endpoints."
    )


if __name__ == "__main__":
    main()
