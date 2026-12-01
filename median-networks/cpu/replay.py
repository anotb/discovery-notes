"""Build the AVX2 benchmarks and collect a fresh measurement on one selected core."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess

from generate import HERE, build


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu", type=int, required=True, help="An allowed logical CPU number")
    parser.add_argument("--out", type=Path, required=True, help="Working directory for generated files and new measurements")
    parser.add_argument("--compiler", help="Defaults to cl on Windows or g++ on Linux.")
    args = parser.parse_args()
    work = args.out.resolve()
    compiler = args.compiler or ("cl" if os.name == "nt" else "g++")
    cc = shutil.which(compiler)
    if not cc:
        raise SystemExit(f"Compiler {compiler!r} unavailable. On Windows use an x64 Native Tools prompt.")
    if any((work / (name + ".csv")).exists() for name in ["windows", "image"]):
        raise SystemExit("Choose a fresh output directory to preserve earlier measurements.")
    build(work)
    for name, file in [("image", "image.cpp"), ("windows", "bench.cpp")]:
        exe = work / (name + (".exe" if os.name == "nt" else ""))
        if os.name == "nt":
            cmd = [cc, "/nologo", "/O2", "/arch:AVX2", "/EHsc", "/std:c++17", f"/I{work}",
                   str(HERE/file), f"/Fe:{exe}"]
        else:
            flags = ["-fno-vectorize", "-fno-slp-vectorize"] if "clang" in Path(cc).name else ["-fno-tree-vectorize"]
            cmd = [cc, "-O3", "-mavx2", "-std=c++17", *flags, "-I", str(work), str(HERE/file), "-o", str(exe)]
        subprocess.run(cmd, cwd=work, check=True)
        with (work/(name+".csv")).open("wb") as results:
            subprocess.run([str(exe), str(args.cpu)], stdout=results, cwd=work, check=True)


if __name__ == "__main__":
    main()
