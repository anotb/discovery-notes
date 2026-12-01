"""Run the original Exeter Balerma objective function with EPANET 2.0."""

import csv
import ctypes
import io
import os
from pathlib import Path
import tempfile
import zipfile

from setuptools._distutils.ccompiler import new_compiler
from setuptools._distutils.sysconfig import customize_compiler
from wntr.epanet.toolkit import ENepanet

from check_certificate import ROOT, PRICE, checked_input, input_tables, read_model
from decimal import Decimal


ARCHIVE = "https://www.exeter.ac.uk/v8media/universityofexeter/emps/research/cws/downloads/data/"
FILES = {
    "source.zip": ("4-source-code/", "3034f553b1698267c2d4daae7e07caa5abc778f301eacbb7e3b12eb02f74e3c7"),
    "bestPF_BIN.txt": ("1-best-known/", "f3efb6b8a84401cddd37bddfe1e8ee3ec1f8b98c34cf9b3d0ec067cdb1799d89"),
}


def upstream(name):
    folder, digest = FILES[name]
    return checked_input(name, ARCHIVE + folder + name, digest)


def evaluator(work, engine):
    source = zipfile.ZipFile(io.BytesIO(upstream("source.zip")))
    original = source.read("source/problemdef.c").decode("utf-8-sig")
    block = original.split("#ifdef BIN //#11", 1)[1].split("#endif", 1)[0]
    # Pass the addresses of the original EPANET 2.0 functions into the examiner.
    # No changes to Exeter's test_problem routine, branching, arithmetic, or constants.
    functions = {
        "ENsetlinkvalue": "int,int,float",
        "ENgetlinkvalue": "int,int,float*",
        "ENsolveH": "void",
        "ENgetnodevalue": "int,int,float*",
        "ENgetlinknodes": "int,int*,int*",
    }
    exports = "__declspec(dllexport)" if os.name == "nt" else ""
    preamble = ("#include <math.h>\n"
                "enum { EN_ELEVATION=0, EN_DEMAND=9, EN_HEAD=10, EN_PRESSURE=11 };\n"
                "enum { EN_DIAMETER=0, EN_LENGTH=1 };\n")
    for name, signature in functions.items():
        preamble += f"static int (*{name})({signature});\n"
    preamble += f"{exports} void attach(void **p) {{\n"
    for i, (name, signature) in enumerate(functions.items()):
        preamble += f"  {name} = (int (*)({signature})) p[{i}];\n"
    preamble += "}\n"
    wrapper = f"\n{exports} void evaluate(double*x,double*y,double*c){{test_problem(x,0,0,y,c);}}\n"
    file = work / "evaluate.c"
    file.write_text(preamble + block + wrapper, encoding="utf-8")
    compiler = new_compiler()
    customize_compiler(compiler)
    objects = compiler.compile([str(file)], output_dir=str(work))
    binary = work / ("evaluator.dll" if os.name == "nt" else "evaluator.so")
    compiler.link_shared_object(objects, str(binary))
    lib = ctypes.CDLL(str(binary))
    pointers = (ctypes.c_void_p * len(functions))(
        *[ctypes.cast(getattr(engine.ENlib, name), ctypes.c_void_p) for name in functions])
    lib.attach(pointers)
    return lib


def main():
    raw = read_model()
    lengths, _, _ = input_tables(raw)
    front = [tuple(map(float, row.split())) for row in upstream("bestPF_BIN.txt").splitlines() if row.strip()]
    assert len(front) == 1254
    with (ROOT / "certificate.csv").open(newline="") as file:
        designs = list(csv.DictReader(file))
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as directory:
        work = Path(directory)
        model = work / "model.inp"
        model.write_bytes(raw)
        engine = ENepanet(version=2.0)
        lib = evaluator(work, engine)
        engine.ENopen(str(model), str(work / "audit.rpt"), str(work / "audit.bin"))
        try:
            order = sorted(lengths, key=engine.ENgetlinkindex)
            for column in ("pareto_point_mm", "least_cost_mm", "resilience_search_mm", "demand_growth_search_mm"):
                sizes = {row["pipe_id"]: Decimal(row[column]) for row in designs}
                values = (ctypes.c_double * 454)(*[list(PRICE).index(sizes[i]) for i in order])
                obj = (ctypes.c_double * 2)()
                violation = (ctypes.c_double * 1)()
                lib.evaluate(values, obj, violation)
                index = -obj[1]
                cost = obj[0] * 1e6
                exact_cost = sum(lengths[i] * PRICE[sizes[i]] for i in order)
                dominated = sum(r < index and c > obj[0] for r, c in front)
                qualifying = [c * 1e6 for r, c in front if r >= index]
                print(f"{column}  Exact cost EUR {exact_cost:,.3f}, Exeter float EUR {cost:,.3f}")
                print(f"  Original objective resilience {index:.9f}, constraint {violation[0]}")
                print(f"  Dominates {dominated}/{len(front)} Exeter rows")
                print(f"  Cheapest reference row at or above this resilience EUR {min(qualifying):,.2f}")
                assert violation[0] == 0
        finally:
            engine.ENclose()


if __name__ == "__main__":
    main()
