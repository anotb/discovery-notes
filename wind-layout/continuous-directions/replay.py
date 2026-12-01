# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.9.0", "PyYAML==6.0.3"]
# ///
"""Build and replay the complete certificate, including exact-geometry and point controls."""

import os
import json
from fractions import Fraction
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
import benchmark
import controls
import prepare
import summary

HERE = Path(__file__).resolve().parent


def build(scratch):
    src = HERE / "verify.cpp"
    if os.name == "nt":
        exe = scratch / "verify.exe"
        command = [
            "cl",
            "/nologo",
            "/EHsc",
            "/O2",
            "/fp:strict",
            "/std:c++17",
            "/openmp",
            str(src),
            "/Fe:verify.exe",
        ]
        if shutil.which("cl"):
            subprocess.run(command, check=True, cwd=scratch)
        else:
            where = (
                Path(os.environ["ProgramFiles(x86)"])
                / "Microsoft Visual Studio/Installer/vswhere.exe"
            )
            root = subprocess.check_output(
                [
                    str(where),
                    "-latest",
                    "-products",
                    "*",
                    "-requires",
                    "Microsoft.VisualStudio.Component.VC.Tools.x86.x64",
                    "-property",
                    "installationPath",
                ],
                text=True,
            ).strip()
            vc = Path(root) / "VC/Auxiliary/Build/vcvars64.bat"
            if not vc.is_file():
                raise RuntimeError("MSVC x64 C++ Build Tools are required on Windows.")
            (scratch / "compile.cmd").write_text(
                '@echo off\ncall "%WIND_VC_ENV%" >nul\nif errorlevel 1 exit /b 1\ncl /nologo /EHsc /O2 /fp:strict /std:c++17 /openmp "%WIND_CPP_SOURCE%" /Fe:verify.exe\n'
            )
            subprocess.run(
                ["cmd", "/d", "/c", "compile.cmd"],
                check=True,
                cwd=scratch,
                env={**os.environ, "WIND_VC_ENV": str(vc), "WIND_CPP_SOURCE": str(src)},
            )
    else:
        exe = scratch / "verify"
        flags = [
            "-O2",
            "-std=c++17",
            "-fno-fast-math",
            "-ffp-contract=off",
            "-frounding-math",
        ]
        if sys.platform != "darwin":
            flags.append("-fopenmp")
        subprocess.run(
            [os.environ.get("CXX", "c++"), *flags, str(src), "-o", str(exe)], check=True
        )
    return exe


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so certificate assertions are active.")
    for key in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"]:
        os.environ[key] = "1"
    with tempfile.TemporaryDirectory() as tmp:
        scratch = Path(tmp)
        bundle = scratch / "input-bits.txt"
        exe = build(scratch)
        prepare.main(bundle)
        # The independent point witness is below 8. The native interval prover
        # must refuse to certify that target across the entire 266-degree sector.
        incorrect = subprocess.run(
            [str(exe), str(bundle), "266", "267", "3", "8"],
            stdout=subprocess.DEVNULL,
        )
        if incorrect.returncode != 2:
            raise RuntimeError(
                "Expected the unattainable target to fail certification."
            )
        control_result = controls.main()
        assert control_result == json.loads((HERE / "controls.json").read_text())
        points = json.loads((HERE / "coordinates.json").read_text(), parse_float=str)
        geom = benchmark.geometry([tuple(map(Fraction, p)) for p in points])
        assert geom == json.loads((HERE / "benchmark.json").read_text())["geometry"]
        with (scratch / "sectors.txt").open("w") as out:
            subprocess.run(
                [str(exe), str(bundle), "0", "360", "27", "7.18"],
                check=True,
                env={**os.environ, "OMP_NUM_THREADS": "4"},
                stdout=out,
            )
        records = sorted(
            (scratch / "sectors.txt").read_text().splitlines(),
            key=lambda row: int(row.split()[0]),
        )
        assert len(records) == 360 and [int(r.split()[0]) for r in records] == list(
            range(360)
        )
        regenerated = summary.main(scratch / "sectors.txt", control_result)
        shipped = summary.main(HERE / "final-sectors.txt", control_result)
        assert shipped == json.loads((HERE / "summary.json").read_text())
        assert regenerated["worst_normalized_endpoint_lower_floor"] > 7180000000
        assert regenerated["renormalized_raw_mix_witness_upper"] <= 7185903940
        print(json.dumps(regenerated, indent=2))


if __name__ == "__main__":
    main()
