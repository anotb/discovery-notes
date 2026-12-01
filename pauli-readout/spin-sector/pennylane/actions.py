"""Check the signed Pauli recipes in native and spin-block coordinates."""
import hashlib
import itertools
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def masks(word):
    return tuple(sum(1 << i for i, c in enumerate(word) if c in letters) for letters in ("XY", "YZ"))


def label(x, z):
    return "".join("IXZY"[((x >> i) & 1) + 2 * ((z >> i) & 1)] for i in range(12))


def phase(x, z, state):
    # P|s> = i**phase |s xor x>.
    return ((x & z).bit_count() + 2 * (z & state).bit_count()) % 4


def projected_equal(w, v, sign, states):
    a, b = masks(w)
    x, z = masks(v)
    for s in states:
        left, right = s ^ a, s ^ x
        if left not in states and right not in states:
            continue
        if left != right or (phase(a, b, s) - phase(x, z, s)) % 4 != (0 if sign == 1 else 2):
            return False
    return True


def signed_permutation(block_words, permutation):
    """Derive and verify U P U† on every Fock basis state for every supplied P."""
    require(permutation == [0, 2, 4, 6, 8, 10, 1, 3, 5, 7, 9, 11], "unexpected mode order")
    inversions = [(i, j) for i, j in itertools.combinations(range(12), 2) if permutation[i] > permutation[j]]
    shuffled, parity = [], []
    for s in range(4096):
        shuffled.append(sum(((s >> i) & 1) << permutation[i] for i in range(12)))
        parity.append(sum(((s >> i) & (s >> j) & 1) for i, j in inversions) % 2)
    relation = {}
    for w in block_words:
        x, z = masks(w)
        xp = shuffled[x]

        def mapped_phase(s):
            return (phase(x, z, s) + 2 * (parity[s] + parity[s ^ x])) % 4

        initial = mapped_phase(0)
        zp = 0
        for i in range(12):
            delta = (mapped_phase(1 << i) - initial) % 4
            require(delta in (0, 2), "non-Pauli phase")
            if delta:
                zp |= 1 << permutation[i]
        delta = (initial - phase(xp, zp, 0)) % 4
        require(delta in (0, 2), "non-Hermitian image")
        for s in range(4096):
            require(shuffled[s ^ x] == (shuffled[s] ^ xp) and
                    mapped_phase(s) == (phase(xp, zp, shuffled[s]) + delta) % 4,
                    "incorrect fermionic permutation")
        new = label(xp, zp)
        require(new not in relation, "duplicate permutation image")
        relation[new] = (w, 1 if delta == 0 else -1)
    return relation


def verify_actions(words, native_settings):
    recipe = json.loads((HERE / "recipes.json").read_bytes())
    block_words = (HERE.parent.parent / "inputs" / "LiHJW.txt").read_text().splitlines()
    archived = json.loads((HERE.parent / "LiH.json").read_bytes())["settings"]
    require(recipe["native_settings"] == native_settings, "native schedules differ")
    require(recipe["block_settings"] == archived and len(archived) == 14, "block schedules differ")
    relation = signed_permutation(block_words, recipe["old_to_native"])
    require(set(relation) == set(words), "signed permutation fails to map the full support")
    for kind in ("native", "reencoded"):
        require(set(recipe[kind]) == set(words), "recipe list incomplete")
        native = kind == "native"
        settings = native_settings if native else archived
        spin_mask = 0x555 if native else 0x03F
        states = {s for s in range(4096) if (s & spin_mask).bit_count() == 2
                  and (s & (4095 ^ spin_mask)).bit_count() == 2}
        require(len(states) == 225, "sector has wrong dimension")
        for w, (i, v, sign) in recipe[kind].items():
            require(0 <= i < len(settings) and sign in (-1, 1) and len(v) == 12 and
                    all(c == "I" or c == b for c, b in zip(v, settings[i])), "unreadable recipe")
            original, coefficient = (w, 1) if native else relation[w]
            require(projected_equal(original, v, coefficient * sign, states), "wrong projected action")
    print("Verified all 630 nonidentity recipes in both encodings on the 225-state sectors "
          "and every signed permutation image on all 4,096 Fock states.")


def check_hdf5(path):
    import sys
    import h5py
    sys.path.insert(0, str(HERE.parent.parent / "pennylane"))
    from source import old_tree, word

    reference = json.loads((HERE.parent.parent / "pennylane" / "sources.json").read_bytes())["LiH"]
    require(hashlib.sha256(Path(path).read_bytes()).hexdigest() == reference["hdf5_sha256"], "wrong HDF5")
    with h5py.File(path) as f:
        mol = f["molecule"]
        require(int(mol["charge"][()]) == 0 and int(mol["mult"][()]) == 1, "charge or multiplicity differs")
        require(f["hf_state"][:].tolist() == [1] * 4 + [0] * 8, "Hartree–Fock occupation differs")
        for key in ("number_op", "spinz_op"):
            op = f[key]["op_0"]
            rows = {word(old_tree(op, i), 12): complex(c) for i, c in enumerate(op["hamiltonian_coeffs"][:])}
            expected = {"I" * i + "Z" + "I" * (11 - i):
                        -0.5 if key == "number_op" else (-0.25 if i % 2 == 0 else 0.25) for i in range(12)}
            if key == "number_op":
                expected["I" * 12] = 6
            require(rows == expected, f"{key} differs")
    print("PennyLane number, spin projection, HF occupation, charge and multiplicity agree.")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="Check the spin conventions of the original 1.57 Å HDF5.")
    ap.add_argument("hdf5", type=Path)
    check_hdf5(ap.parse_args().hdf5)
