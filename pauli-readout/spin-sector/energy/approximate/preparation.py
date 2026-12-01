"""Check both state preparations and the two-qubit gate lower bound."""

from collections import defaultdict
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent


def check(kets):
    state = {0:1}
    entangling = hadamards = 0
    for raw in (HERE/"prepare.qasm").read_text(encoding="utf-8").splitlines():
        line = raw.split("//")[0].strip()
        if not line or line.startswith(("OPENQASM ","include ","qreg ")):
            continue
        match = re.fullmatch(r"(h|x|z|s|sdg|cz|cx) q\[(\d+)\](?:,q\[(\d+)\])?;",line)
        assert match
        gate, first, second = match.groups()
        mask = 1 << int(first)
        other = 1 << int(second) if second is not None else 0
        assert (gate in ("cx","cz")) == bool(other)
        new = defaultdict(complex)
        if gate == "h":
            hadamards += 1
        elif gate in ("cx","cz"):
            entangling += 1
        for s,c in state.items():
            bit = bool(s & mask)
            if gate == "h":
                new[s & ~mask] += c
                new[s | mask] += -c if bit else c
            elif gate == "x" or (gate == "cx" and bit):
                new[s ^ (mask if gate == "x" else other)] += c
            elif bit and (gate in ("s","sdg","z") or (gate=="cz" and s & other)):
                new[s] += c * {"s":1j,"sdg":-1j,"z":-1,"cz":-1}[gate]
            else:
                new[s] += c
        state = {s:c for s,c in new.items() if c}
        # Unnormalized H gates only produce small Gaussian integer coefficients.
        assert all(int(c.real)==c.real and int(c.imag)==c.imag and abs(c)<256 for c in state.values())
    assert entangling == 7
    assert sum(int(c.real)**2+int(c.imag)**2 for c in state.values()) == 2**hadamards
    for i,ket in enumerate(kets):
        expected = {s:complex(a,b) for s,a,b in ket}
        assert set(expected) == set(state)
        if i:
            state = {s:c*(-1)**((s&65).bit_count()) for s,c in state.items()}
        ref = min(state)
        assert all(c*expected[ref] == state[ref]*expected[s] for s,c in state.items())
    active = [0,1,2,5,6,7,8,11]
    splits = 0
    for partition in range(1,(1<<len(active))-1,2):
        left = sum(1<<wire for k,wire in enumerate(active) if partition & (1<<k))
        # A pure bipartite state is a product iff its coefficient matrix has rank one.
        # For a nonzero pivot, one unequal cross product proves rank at least two.
        pivot = min(state)
        a0,b0 = pivot & left, pivot & ~left
        aa={s & left for s in state}
        bb={s & ~left for s in state}
        assert any(state.get(a|b,0)*state[pivot] != state.get(a|b0,0)*state.get(a0|b,0)
                   for a in aa for b in bb)
        splits += 1
    assert splits == 127
    print("Both states prepared with seven two-qubit gates; all 127 active-wire cuts are entangled.")
