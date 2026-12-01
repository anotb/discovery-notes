"""Rebuild the independent Zenodo checker and replay the published feasible box and angle lift."""
import argparse
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from urllib.request import urlopen
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parent
PREFIX = "zenodo_pglibcat_v1.0.0_2026-10-23"
URL = f"https://zenodo.org/records/23592205/files/{PREFIX}.zip?download=1"
ZIP_SHA256 = "fb36ab70af2307dcacb3681e70edb392418e9f6d8a08a9b2cb529624b86a28c4"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, default=ROOT/".upper-replay")
    parser.add_argument("--archive", type=Path, help="Use an existing copy of the pinned upstream ZIP.")
    parser.add_argument("case", choices=("ieee57-sad", "epri39-sad"))
    args = parser.parse_args()
    if not shutil.which("cargo"):
        raise SystemExit("Install Rust and Cargo, then rerun. Windows requires a working C++ linker.")
    work = args.workdir.resolve()/args.case
    work.mkdir(parents=True, exist_ok=True)
    archive = args.archive or work.parent/(PREFIX+".zip")
    if not archive.is_file() and args.archive is None:
        with urlopen(URL, timeout=120) as response:
            archive.write_bytes(response.read())
    if hashlib.sha256(archive.read_bytes()).hexdigest() != ZIP_SHA256:
        raise ValueError("Zenodo archive digest mismatch")
    endpoints = json.loads((ROOT/args.case/"endpoints.json").read_text())
    name = endpoints["case"]
    data = f"data/pglib_v23.07/sad/{name}.m"
    case_dir = f"results/catalogue_2026-10-22/sad/{name}"
    required = {"Cargo.toml", "Cargo.lock", "LICENSE.md", data, "scripts/angle_lift_rigorous.py",
                f"{case_dir}/cert_{name}_allin_persp.txt", f"{case_dir}/iwit_incumbent_{name}.txt"}
    with ZipFile(archive) as source:
        for item in source.namelist():
            relative = item.removeprefix(PREFIX+"/")
            if not (relative in required or
                    (relative.startswith("src/") and relative.count("/") == 1 and relative.endswith(".rs"))):
                continue
            path = work/relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(source.read(item))
    if hashlib.sha256((work/data).read_bytes()).hexdigest() != endpoints["input_sha256"]:
        raise ValueError("The two checkers are using different PGLib inputs")
    subprocess.run(["cargo", "build", "--release", "--locked"], cwd=work, check=True)
    exe = work/"target/release"/("ac-verify.exe" if os.name=="nt" else "ac-verify")
    env = dict(os.environ, ACOTS_THERMAL="mva", ACOTS_FORM="persp", ACOTS_DROP_OFF="1",
               ACOTS_ANGLES="general", ACOTS_SHIFT="interval")
    out = subprocess.check_output([str(exe), "replay8", case_dir, data, "-", "0.57735027"],
                                  cwd=work, env=env, text=True)
    boxes = [json.loads(line.removeprefix("EXACT ")) for line in out.splitlines() if line.startswith("EXACT ")]
    upper = Fraction(endpoints["upper_rational"])
    if ("replay8 all accepted" not in out or
            not any(r.get("replay")=="box" and Fraction(r["U"])==upper for r in boxes)):
        raise ValueError(f"Upper endpoint was not reproduced\n{out}")
    angles = subprocess.check_output([sys.executable, "-I", "scripts/angle_lift_rigorous.py",
                                      "results/catalogue_2026-10-22", "data/pglib_v23.07"],
                                     cwd=work, text=True)
    if "ANGLE LIFT: 1/1 cases certified" not in angles:
        raise ValueError(angles)
    print(angles.strip())
    if upper > Fraction(endpoints["upper_outward"]):
        raise ValueError("Displayed upper bound rounded inward")
    print(f"External upper certificate accepted. OPT <= {endpoints['upper_outward']} USD/h.")


if __name__ == "__main__":
    main()
