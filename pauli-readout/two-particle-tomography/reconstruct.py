"""Recover a complex mixed two-particle state from the physical Born probabilities."""
from itertools import combinations
import argparse
import json
import numpy as np
from verify import HERE, prime


def schedule(n):
    if 4<=n<=6:
        spec = json.loads((HERE/"six-orbital.json").read_text())
        return np.exp(2j*np.pi*np.array(spec["marks"])[:,:n]/spec["period"])
    p = max(n, 3)
    while not prime(p):
        p += 1
    marks = np.array([2*p*i+(i*i % p) for i in range(n)])
    order = 4*max(marks)+1
    return np.exp(2j*np.pi*np.arange(6)[:,None]*marks[None,:]/order)


def sector(n):
    return [sum(1<<i for i in S) for S in combinations(range(n),2)]


def simulate(state, masks, phases):
    probabilities = []
    for h in range(6):
        rotation = np.ones((1,1),dtype=complex)
        for z in phases[h]:
            axis = np.array([[.6,.8*z.conjugate()],[.8*z,-.6]])
            vals, vectors = np.linalg.eigh(axis)
            assert np.allclose(vals,[-1,1])
            rotation = np.kron(vectors[:,::-1].conj().T, rotation)
        effects = rotation[:,masks]
        p = np.einsum("ia,ab,ib->i", effects, state, effects.conj()).real
        assert np.min(p)>-1e-13 and abs(p.sum()-1)<1e-12
        probabilities.append(p)
    return np.array(probabilities)


def reconstruct(probabilities, phases):
    n = phases.shape[1]
    masks = sector(n)
    if probabilities.shape != (6, 2**n):
        raise ValueError("Expected six rows of bitstring frequencies in little-endian site order")
    u = 1-2*((np.arange(2**n)[:,None] >> np.arange(n)) & 1)
    unions = {}
    for i,S in enumerate(masks):
        for j,T in enumerate(masks):
            d = S^T
            profile = np.prod([phases[:,q]**(((S>>q)&1)-((T>>q)&1))
                               for q in range(n)],axis=0)
            unions.setdefault(S|T,[]).append((i,j,d,profile))
    recovered = np.zeros((len(masks),len(masks)),dtype=complex)
    largest_condition = 1.
    for L in sorted(unions,key=int.bit_count,reverse=True):
        factors = .6-u[:,[i for i in range(n) if (L>>i)&1]]
        residual = probabilities @ np.prod(factors,axis=1)
        residual = residual.astype(complex)
        for U,entries in unions.items():
            if U==L or L & ~U:
                continue
            for i,j,d,profile in entries:
                if d & ~L:
                    continue
                r = d.bit_count()
                weight = (-.8)**r * 1.2**(L.bit_count()-r)
                residual -= weight*profile*recovered[j,i]
        entries = unions[L]
        m = len(entries)
        r = entries[0][2].bit_count()
        weight = (-.8)**r * 1.2**(L.bit_count()-r)
        V = np.array([profile[:m] for _,_,_,profile in entries]).T
        largest_condition = max(largest_condition,float(np.linalg.cond(V)))
        solution = np.linalg.solve(V,residual[:m]/weight)
        for (i,j,_,_),x in zip(entries,solution):
            recovered[j,i] = x
    return recovered, largest_condition


def control(n):
    phases = schedule(n)
    masks = sector(n)
    rng = np.random.default_rng(931+n)
    g = rng.normal(size=(len(masks),len(masks))) + 1j*rng.normal(size=(len(masks),len(masks)))
    state = g @ g.conj().T
    state /= np.trace(state)
    measured = simulate(state,masks,phases)
    recovered,cond = reconstruct(measured,phases)
    error = float(np.max(np.abs(recovered-state)))
    assert error<1e-7 and np.min(np.linalg.eigvalsh(state))>0 and np.max(abs(state.imag))>1e-3
    return dict(orbitals=n,dimension=len(masks),settings=6,maximum_entry_error=error,
                worst_local_condition=cond)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input",help="JSON array of six rows of probabilities or relative frequencies")
    ap.add_argument("--orbitals",type=int,default=6)
    ap.add_argument("--output",help="NPY path for the reconstructed complex matrix")
    args = ap.parse_args()
    if args.input:
        if not args.output:
            ap.error("--output is required when reconstructing user data")
        with open(args.input,encoding="utf-8") as f:
            probabilities = np.array(json.load(f),dtype=float)
        if not np.isfinite(probabilities).all() or np.any(probabilities<0) or not np.allclose(probabilities.sum(axis=1),1):
            raise ValueError("Rows must be nonnegative probabilities with unit sum")
        state,condition = reconstruct(probabilities,schedule(args.orbitals))
        np.save(args.output,state)
        print("Largest local condition number:",condition)
    else:
        print(json.dumps([control(n) for n in (4,6)],indent=2))


if __name__ == "__main__":
    main()
