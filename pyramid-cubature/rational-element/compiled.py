"""Generate matching FFCx element kernels for the six- and eight-point rules."""

import argparse
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import basix.ufl
import ffcx
from ffcx.compiler import compile_ufl_objects
from ffcx.options import get_options
import numpy as np
import ufl
from basix_check import product_rule
from rule import six_points


def generate(folder):
    folder.mkdir(parents=True, exist_ok=True)
    header = next(Path(ffcx.__file__).parent.rglob("ufcx.h"))
    shutil.copyfile(header, folder / "ufcx.h")
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "pyramid", 1, shape=(3,)))
    space = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "pyramid", 1))
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    material = ufl.as_matrix(((2, 0.2, 0.1), (0.2, 3, -0.25), (0.1, -0.25, 4)))
    integrand = ufl.inner(material * ufl.grad(u), ufl.grad(v)) + u * v
    for count, rule in [(6, six_points()), (8, product_rule())]:
        q = np.asarray(rule)
        t = 1 - q[:, 2]
        points = np.column_stack(((q[:, 0] + t) / 2, (q[:, 1] + t) / 2, q[:, 2]))
        dx = ufl.Measure(
            "dx",
            domain=mesh,
            metadata={
                "quadrature_rule": "custom",
                "quadrature_points": points,
                "quadrature_weights": q[:, 3] / 4,
            },
        )
        sources, _ = compile_ufl_objects(
            [integrand * dx], get_options(), namespace=f"pyra{count}"
        )
        code = sources[1]
        (kernel,) = re.findall(r"void\s+(tabulate_tensor_\w+)\(", code)
        assert re.search(rf"weights_\w+\[{count}\]", code)
        wrapper = f"\nvoid apply{count}(double *out, const double *coordinates) {{ {kernel}(out, NULL, NULL, coordinates, NULL, NULL, NULL); }}\n"
        (folder / f"kernel{count}.c").write_text(code + wrapper, encoding="utf-8")
    shutil.copyfile(
        Path(__file__).with_name("kernel_check.c"), folder / "kernel_check.c"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sources", type=Path, help="Write C sources for a separate C17 toolchain."
    )
    parser.add_argument("--cc", default="cc")
    args = parser.parse_args()
    if args.sources:
        generate(args.sources)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            generate(folder)
            subprocess.run(
                [
                    args.cc,
                    "-O3",
                    "-std=c17",
                    "-I.",
                    "kernel6.c",
                    "kernel8.c",
                    "kernel_check.c",
                    "-lm",
                    "-o",
                    "kernel_check",
                ],
                cwd=folder,
                check=True,
            )
            subprocess.run([str(folder / "kernel_check")], cwd=folder, check=True)
