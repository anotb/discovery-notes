"""Coefficient tables for the rank-48 formulas and their four-state recursion."""
import ast
from fractions import Fraction
import json
import numpy as np
from fetch import CACHE, HERE, fetch

def sms(name):
    lines = [s for s in (CACHE / name).read_text().splitlines() if s.strip() and not s.startswith("#")]
    nr, nc, field = lines[0].split()
    matrix = np.zeros((int(nr), int(nc)))
    for line in lines[1:]:
        i, j, v = line.split()
        if int(i):
            value = Fraction(v)
            assert Fraction(float(value)) == value
            matrix[int(i)-1, int(j)-1] = float(value)
    return matrix

def source(tag):
    mats = [sms(f"4x4x4_48_{tag}_{c}.sms") for c in "LRP"]
    mats[2] = mats[2].T
    return tuple(m.reshape(48, 4, 4) for m in mats)

def google():
    cells = json.loads((CACHE / "mathematical_results.ipynb").read_bytes())["cells"]
    code = next("".join(c["source"]) for c in cells if "decomposition_444 = " in "".join(c["source"]))
    calls = ast.parse(code).body[0].value.elts
    # Parse only literals, never execute notebook cells.
    arrays = [np.array(ast.literal_eval(call.args[0])).T.reshape(48, 4, 4) for call in calls]
    arrays[2] = arrays[2].transpose(0, 2, 1)  # Google's third vector indexes C transpose
    return tuple(arrays)

def construction():
    d = json.loads((HERE / "schedule.json").read_text())
    R, S = (np.array(d[k], dtype=int) for k in ("R", "S"))
    U, V, W = source("accurate")
    def rotate(M, N):
        return M @ U, V @ N, M @ W @ N / 4
    root = rotate(R, R)
    inner = rotate(S, R)
    states = [(inner[0], np.roll(inner[1], s, axis=2), np.roll(inner[2], s, axis=2))
              for s in range(4)]
    return root, states, np.array(d["child_column_shifts"]), np.array(d["state_shift"])

def chen():
    data = json.loads((CACHE / "chen.json").read_text())
    return tuple(np.array([[[float(Fraction(x)) for x in row] for row in term] for term in data[key]])
                 for key in ("u","v","w"))
