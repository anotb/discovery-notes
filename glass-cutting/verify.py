"""Build the ROADEF 2018 organizer checker and compare two X2 cut layouts."""

import argparse
from collections import Counter
import csv
import hashlib
import io
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from urllib.request import urlopen
import zipfile


ROOT = Path(__file__).resolve().parent
ORGANIZER = "https://roadef.org/challenge/2018/files/"
BASELINE = ("https://raw.githubusercontent.com/fontanf/packingsolver/"
            "4a32807d5c2fbca3386d0f36afadf59be28ca7cd/"
            "data/rectangle_solutions/roadef2018/X2_solution.csv")
SHA256 = {
    "checker.zip": "1aebfef4b77584ba1d023c23d8cbb019ce9147121832f143ed9d6857e6d3d28e",
    "dataset_X.zip": "b0f6cdb3599e7f26dce5066edfffa8d5e07acc00edec7ee298b3fd9291345c16",
    "baseline.csv": "c4d183d5cf7448f4545cbab06f6378b26e63f1f7281bd7a2dd00ce17c64b0ab3",
}


def download(url, name):
    with urlopen(url, timeout=60) as response:
        body = response.read()
    if hashlib.sha256(body).hexdigest() != SHA256[name]:
        raise RuntimeError(f"Unexpected SHA-256 for {name}: {url}")
    return body


def archive(name):
    return zipfile.ZipFile(io.BytesIO(download(ORGANIZER + name, name)))


def read_baseline():
    return download(BASELINE, "baseline.csv").decode("ascii")


def build(compiler, work):
    if compiler == "ziglang":
        command = [sys.executable, "-m", "ziglang", "c++"]
    else:
        executable = shutil.which(compiler)
        if executable is None:
            raise RuntimeError(f"Could not find {compiler} on PATH")
        command = [executable, "c++"] if compiler == "zig" else [executable]
    # The source uses GCC's internal header name. Supply its public equivalent.
    (work / "stdint-gcc.h").write_text("#include <stdint.h>\n", encoding="ascii")
    program = work / "checker.exe"
    src = sorted((work / "src").glob("*.cpp"))
    subprocess.run(command + ["-std=c++17", "-O2", "-I.", "-Iinclude",
                              *map(str, src), "-o", str(program)], cwd=work, check=True)
    return program


def validate(name, csv_text, work, program):
    solution = work / "instances_checker" / "X2_solution.csv"
    solution.write_bytes((csv_text.strip().replace(",", ";") + "\n").encode("ascii"))
    with solution.open(newline="", encoding="ascii") as stream:
        nodes = list(csv.DictReader(stream, delimiter=";"))
    parents = {row["PARENT"] for row in nodes if row["PARENT"]}
    if any(row["TYPE"] != "-2" for row in nodes if row["NODE_ID"] in parents):
        raise ValueError(f"{name} has a non-branch type on an internal node")
    leaves = Counter(int(row["TYPE"]) for row in nodes if row["NODE_ID"] not in parents and int(row["TYPE"]) >= 0)
    with (solution.parent / "X2_batch.csv").open(encoding="utf-8-sig", newline="") as stream:
        expected = Counter(int(item["ITEM_ID"]) for item in csv.DictReader(stream, delimiter=";"))
    if leaves != expected:
        raise ValueError(f"{name} has missing or duplicated item leaves")
    run = subprocess.run([str(program), "X2", "0"], cwd=work, capture_output=True, text=True, check=True)
    line = run.stdout.strip()
    print(f"{name}: {line}")
    match = re.search(r"\bVALID SOLUTION\b[^\n]*\|\s*(\d+)\s*$", line)
    if not match:
        raise RuntimeError(f"The official checker did not validate {name}")
    return int(match[1])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler", choices=["g++", "zig", "ziglang"], default="g++")
    parser.add_argument("--solution", type=Path, help="Check a different X2 layout")
    args = parser.parse_args()
    path = args.solution if args.solution is not None else ROOT / "X2_solution.csv"
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        with archive("checker.zip") as checker:
            for name in checker.namelist():
                if name.startswith(("include/", "src/")) or name == "instances_checker/global_param.csv":
                    checker.extract(name, work)
        (work / "logs").mkdir()
        with archive("dataset_X.zip") as dataset:
            for name in ("X2_batch.csv", "X2_defects.csv"):
                entry, = [p for p in dataset.namelist() if Path(p).name == name]
                (work / "instances_checker" / name).write_bytes(dataset.read(entry))
        program = build(args.compiler, work)
        old = validate("published layout", read_baseline(), work, program)
        new = validate(path.name, path.read_text(encoding="ascii"), work, program)
    if old != 4057577 or (args.solution is None and new != 3839297):
        raise RuntimeError(f"Unexpected objective values: {old}, {new}")
    print(f"Waste difference: {old-new:,} mm^2 ({(old-new)/old:.4%} of the baseline waste)")


if __name__ == "__main__":
    main()
