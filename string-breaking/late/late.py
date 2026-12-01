"""Extend the pinned QArena 49-link unitary to eight noiseless Trotter steps."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
import time

ROOT = Path(__file__).resolve().parent
MODEL = ROOT.parent
INPUT = MODEL / "inputs/lgt49-t4-cap33.json"
os.environ.update(OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
sys.path.insert(0, str(MODEL))
from simulate import run
from scipy import __version__ as scipy_version
from numpy import __version__ as numpy_version


def peak_rss():
    if sys.platform == "win32":
        import ctypes
        from ctypes import wintypes

        class Counters(ctypes.Structure):
            _fields_ = [("size", wintypes.DWORD), ("faults", wintypes.DWORD)] + [
                (name, ctypes.c_size_t)
                for name in (
                    "peak_ws",
                    "ws",
                    "peak_paged",
                    "paged",
                    "peak_nonpaged",
                    "nonpaged",
                    "page",
                    "peak_page",
                )
            ]

        x = Counters()
        x.size = ctypes.sizeof(x)
        get_memory = ctypes.windll.psapi.GetProcessMemoryInfo
        get_memory.argtypes = [
            wintypes.HANDLE,
            ctypes.POINTER(Counters),
            wintypes.DWORD,
        ]
        get_memory.restype = wintypes.BOOL
        if not get_memory(wintypes.HANDLE(-1), ctypes.byref(x), x.size):
            raise OSError("GetProcessMemoryInfo")
        return x.peak_ws
    import resource

    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak if sys.platform == "darwin" else peak * 1024


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cap", type=int, required=True)
    p.add_argument("--tree", choices=("none", "vertical-2"), required=True)
    p.add_argument(
        "--order",
        help="defaults to the archived optimized order for the selected encoding",
    )
    p.add_argument("--steps", type=int, default=8)
    p.add_argument("--folder", type=Path, default=ROOT / "results")
    a = p.parse_args()
    order = a.order or f"order-{a.tree}"
    a.folder.mkdir(parents=True, exist_ok=True)
    path = a.folder / f"{order}-{a.cap}-{a.steps}.json"
    meta = path.with_suffix(".meta.json")
    assert (
        sha(INPUT) == "0527cb5090dd5420a6169f0fc7b34394f0aac0c7aac686534ba9847ad7538541"
    )
    t = time.perf_counter()
    rows = run(
        json.loads(INPUT.read_bytes()), a.cap, a.steps, order, 1e-13, path, a.tree
    )
    report = {
        "tree": a.tree,
        "order": order,
        "cap": a.cap,
        "steps": a.steps,
        "seconds": time.perf_counter() - t,
        "peak_process_working_set_bytes": peak_rss(),
        "blas_threads": 1,
        "python": platform.python_version(),
        "numpy": numpy_version,
        "scipy": scipy_version,
        "input_sha256": sha(INPUT),
        "simulation_sha256": sha(MODEL / "simulate.py"),
        "runner_sha256": sha(__file__),
        "results_sha256": sha(path),
    }
    if order.startswith("order-"):
        report["ordering_sha256"] = sha(MODEL / f"{order}.json")
    if len(rows) >= 8:
        report["p8_minus_p6"] = rows[7]["p"] - rows[5]["p"]
    meta.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
