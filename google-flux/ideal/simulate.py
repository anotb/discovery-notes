"""Exact 17-link state-vector probabilities for the two published Fig. 5b,c protocols."""
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar


LINKS = tuple(range(1, 35, 2))
VERTICES = tuple(10 * x + 2 * y for x in range(4) for y in range(3))
ENDPOINTS = (2, 32)
ARCH = (7, 13, 19, 23, 27)
DT = 0.3
HE = 1.4
WORDS = np.arange(1 << len(LINKS), dtype=np.int32)


def mask(links):
    return sum(1 << LINKS.index(label) for label in links)


EDGES = {
    link: tuple(v for v in VERTICES if
                (v // 5 == link // 5 and abs(link - v) == 1)
                or (v % 5 == link % 5 and abs(link - v) == 5))
    for link in LINKS
}
STARS = {v: mask([link for link, ends in EDGES.items() if v in ends]) for v in VERTICES}
PLAQUETTES = [mask((v+1, v+5, v+7, v+11)) for v in (0, 2, 10, 12, 20, 22)]


def reachability():
    reached = {v: np.full(WORDS.shape, v == ENDPOINTS[0]) for v in VERTICES}
    active = {link: (WORDS & mask((link,))) != 0 for link in LINKS}
    for _ in range(len(VERTICES) - 1):
        for link, (a, b) in EDGES.items():
            joined = active[link] & (reached[a] | reached[b])
            reached[a] |= joined
            reached[b] |= joined
    return reached[ENDPOINTS[1]]


def mean_field_theta(lx, ly):
    faces = (lx - 1) * (ly - 1)
    boundary = 2 * (lx + ly - 2)
    interior = 2 * lx * ly - 3 * lx - 3 * ly + 4

    def energy(theta):
        return -faces*np.sin(theta) - HE*(boundary*np.cos(theta) + interior*np.cos(theta)**2)

    return minimize_scalar(energy, bracket=(0, np.pi / 2)).x


def wala(theta, string):
    state = np.zeros(WORDS.shape, dtype=np.complex128)
    state[mask(ARCH) if string else 0] = 1
    for face in PLAQUETTES:
        state = np.cos(theta/2)*state + np.sin(theta/2)*state[WORDS ^ face]
    return state


def field_gate(state, u):
    for bit in range(len(LINKS)):
        pair = state.reshape(-1, 2, 1 << bit)
        lo = pair[:, 0].copy()
        hi = pair[:, 1].copy()
        pair[:, 0] = u[0, 0]*lo + u[0, 1]*hi
        pair[:, 1] = u[1, 0]*lo + u[1, 1]*hi
    return state


def plus_xz(x, z):
    strength = np.hypot(x, z)
    pauli = np.array([[z, x], [x, -z]])
    return np.cos(strength*DT)*np.eye(2) + 1j*np.sin(strength*DT)*pauli/strength


def evolve(state, phase, field, formulation):
    if formulation == "paper":
        state = field_gate(state, field)
    state = state * phase
    for face in PLAQUETTES:
        state = np.cos(DT)*state + 1j*np.sin(DT)*state[WORDS ^ face]
    if formulation == "recirq":
        state = field_gate(state, field)
    return state


def simulate():
    arch = (WORDS & mask(ARCH)) == mask(ARCH)
    connected = reachability()
    assert np.all(connected[arch])
    z = {v: 1 - 2*(np.bitwise_count(WORDS & star).astype(np.int8) % 2) for v, star in STARS.items()}
    results = []
    for formulation in ("paper", "recirq"):
        # The tutorial calls mean_field_energy with Lx+1,Ly+1.
        theta = mean_field_theta(4, 3) if formulation == "paper" else mean_field_theta(5, 4)
        for string in (False, True):
            signed_stars = [(-1 if string and v in ENDPOINTS else 1)*z[v] for v in VERTICES]
            phase = np.exp(1j * DT * np.sum(signed_stars, axis=0))
            for lam in (0.0, 0.25, 0.50):
                field = plus_xz(lam, HE)
                if formulation == "recirq":
                    rx = np.array([[np.cos(lam*DT), 1j*np.sin(lam*DT)],
                                   [1j*np.sin(lam*DT), np.cos(lam*DT)]])
                    field = rx @ plus_xz(0, HE)
                state = wala(theta, string)
                for step in range(10):
                    p = np.abs(state)**2
                    assert abs(p.sum() - 1) < 2e-12
                    intact = p[arch].sum()
                    any_route = p[connected].sum()
                    if lam == 0 and string:
                        assert abs(any_route - 1) < 2e-12
                    results.append(dict(formulation=formulation, theta=theta,
                                        preparation="string" if string else "vacuum",
                                        coupling=lam, step=step, t=step*DT, original=intact,
                                        alternative=any_route-intact, disconnected=p[~connected].sum(),
                                        connected=any_route, A1=p[z[14] == -1].sum(), A2=p[z[10] == -1].sum()))
                    if step < 9:
                        state = evolve(state, phase, field, formulation)
    return results


if __name__ == "__main__":
    rows = simulate()
    with Path(__file__).with_name("probabilities.csv").open("w", newline="", encoding="utf8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    for row in rows:
        if row["step"] == 9:
            print(row["formulation"], row["preparation"], row["coupling"],
                  *(round(row[k], 5) for k in ("original", "alternative", "disconnected", "A1", "A2")))
