"""A variance stress test for the published unmodified all-filling score packet on LiH."""

import gzip
import json
import zipfile

from verify import PACKET, determinant_matrices, hadamard, np, profiles


def example():
    with zipfile.ZipFile(PACKET / "recipes.zip") as f:
        data = json.loads(gzip.decompress(f.read("recipes-2-2.json.gz")))
    ss = [s for s in range(4096) if (s & 63).bit_count() == (s >> 6).bit_count() == 2]
    profile = profiles()[1]
    d = len(ss)
    h = np.zeros((d, d))
    for c, mat in zip(profile, determinant_matrices(ss), strict=True):
        for a, v in mat.items():
            h[a // d, a % d] += c * v
    ev, vec = np.linalg.eigh(h)
    psi = np.zeros(4096, complex)
    psi[ss] = vec[:, 0]
    bases = data["settings"]
    scores = np.zeros((36, 4096))
    for c, r in zip(profile, data["recipes"], strict=True):
        for k, x, t, numerator in r["terms"]:
            scores[k, x | t] += c * (numerator / r["den"])
    mus = []
    variances = []
    maxscore = 0.0
    for b, f in zip(bases, scores):
        state = psi.copy()
        for i, a in enumerate(b):
            if a == "Z":
                continue
            if a == "Y":
                state.reshape(-1, 2, 1 << i)[:, 1] *= -1j
            hadamard(state, i, True)
            hadamard(f, i)
        probs = abs(state) ** 2
        mu = probs @ f
        var = probs @ (f * f) - mu * mu
        assert var > -1e-11
        mus.append(mu)
        variances.append(max(0.0, var))
        maxscore = max(maxscore, max(abs(f)))
    assert abs(sum(mus) - ev[0]) < 1e-10
    out = {
        "energy": float(ev[0]),
        "settings": len(bases),
        "equal_allocation_N_times_variance": len(bases) * sum(variances),
        "oracle_allocation_N_times_variance": sum(np.sqrt(variances)) ** 2,
        "max_abs_single_setting_score": maxscore,
    }
    assert abs(out["equal_allocation_N_times_variance"] - 47.15206159) < 1e-6
    assert abs(out["oracle_allocation_N_times_variance"] - 31.84488981) < 1e-6
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    example()
