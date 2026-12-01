# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Independent replay of the frozen, recursively split IEEE118 API certificate."""

import copy, hashlib, importlib.util, json, tempfile, zipfile
from itertools import product
from pathlib import Path
from flint import fmpq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
DATA = HERE.parent


def module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def fixed_int(x):
    return type(x) is int


def main():
    seeds = module(ROOT / "localization/independent/check.py", "range_proofs")
    net = seeds.net
    model = net.model()
    tree_bytes = (DATA / "tree.json").read_bytes()
    tr = json.loads(tree_bytes)
    archive = (DATA / "witnesses.zip").read_bytes()
    assert (
        digest(tree_bytes)
        == "090853707965c9f59170f24b33f06eacc3bec7d16633cb2e7f6e0f86e7596588"
    )
    assert (
        digest(archive)
        == "dc2d7767a5c0cf5a1ddf4592ee775511f835503357d8056837287778c3f2978a"
    )
    assert tr["case"] == "pglib_opf_case118_ieee__api"
    assert tr["source_sha256"] == digest(
        (ROOT / "pglib_opf_case118_ieee__api.m").read_bytes()
    )
    assert tr["snapshot_utc"] == "2026-12-01T06:16:31.613093+00:00"
    native = {int(g[0]): (g[4], g[3]) for g in model[2]}
    outer = {j: (int(lo.floor()), int(hi.ceil())) for j, (lo, hi) in native.items()}
    assert len(native) == len(model[2])
    narrowed = native.copy()
    seed_report = {}
    for j, s, t in [(8, 1, -284), (69, -1, -138), (113, -1, -162)]:
        w = seeds.compile_witness(f"Q{j}-{s}", model)
        assert not w["domain"] and w["aux"][:3] == [j, s, 249616]
        lower = w["check"](w["origin"])
        assert lower >= t
        oldlow, oldhi = native[j]
        assert oldlow <= s * t <= oldhi
        narrowed[j] = (s * t, oldhi) if s == 1 else (oldlow, s * t)
        seed_report[j] = str(lower)
    assert {j: narrowed[j] for j in (8, 69, 113)} == {
        8: (-284, 300),
        69: (-300, 138),
        113: (-168, 162),
    }
    roots = {}
    for a, b in product((0, 1), repeat=2):
        roots[f"r{a}{b}"] = {
            "8": [-284, 12] if not a else [12, 300],
            "69": [-300, -125] if not b else [-125, 138],
            "113": [-168, 162],
        }
    pending = list(roots.items())
    visited = set()
    leaves = {}
    splitseen = set()
    assert not set(tr["splits"]) & set(tr["leaves"])
    while pending:
        key, domain = pending.pop()
        assert key not in visited
        visited.add(key)
        if key not in tr["splits"]:
            info = tr["leaves"][key]
            assert isinstance(info["domain"], dict) and domain == info["domain"]
            leaves[key] = domain
            continue
        splitseen.add(key)
        bus, pivot = tr["splits"][key]
        assert (
            isinstance(bus, str)
            and str(int(bus)) == bus
            and int(bus) in native
            and fixed_int(pivot)
        )
        lo, hi = domain.get(bus, outer[int(bus)])
        assert lo < pivot < hi
        left = {**domain, bus: [lo, pivot]}
        right = {**domain, bus: [pivot, hi]}
        pending.extend([(key + ".0", left), (key + ".1", right)])
    assert set(leaves) == set(tr["leaves"]) and splitseen == set(tr["splits"])
    assert len(leaves) == len(roots) + len(splitseen) == 13
    report = {}
    certvals = []
    # Give an isolated copy of the prior interval checker its documented
    # witness layout. The network, earlier root proofs and archive stay read-only.
    checker = module(
        ROOT / "localization/independent/check.py", "leaf_interval_checker"
    )
    with (
        tempfile.TemporaryDirectory() as temp,
        zipfile.ZipFile(DATA / "witnesses.zip") as z,
    ):
        path = Path(temp)
        checker.HERE = path / "independent"
        checker.HERE.mkdir()
        (path / "witnesses").mkdir()
        (checker.HERE / "hashes.json").write_text(
            json.dumps({k: v["sha256"] for k, v in tr["leaves"].items()})
        )
        archive_names = z.namelist()
        assert len(archive_names) == len(set(archive_names)) and set(archive_names) == {
            k + ".json" for k in leaves
        }
        for key, domain in sorted(leaves.items()):
            raw = z.read(key + ".json")
            metadata = tr["leaves"][key]
            assert digest(raw) == metadata["sha256"]
            witness = json.loads(raw)
            assert witness["domain"] == domain and not witness.get("obbt")
            clipped = list(model)
            clipped[2] = copy.deepcopy(model[2])
            for g in clipped[2]:
                bus = str(int(g[0]))
                if bus not in domain:
                    continue
                lo, hi = domain[bus]
                assert all(fixed_int(v) for v in (lo, hi))
                g[4], g[3] = max(g[4], fmpq(lo)), min(g[3], fmpq(hi))
                assert g[4] <= g[3]
            (path / "witnesses" / (key + ".json")).write_bytes(raw)
            proof = checker.compile_witness(key, clipped)
            bound = proof["check"](proof["origin"])
            claim = net.exact(metadata["lower_rational"])
            assert bound >= claim, (key, bound, claim)
            certvals.append(claim)
            report[key] = dict(
                downward_micro=int(bound * 10**6),
                min_pivot=proof["pivot"],
                proof_sha256=metadata["sha256"],
            )
    assert min(certvals) == net.exact(tr["lower_rational"])
    worst = min(report, key=lambda k: report[k]["downward_micro"])
    floor = fmpq(report[worst]["downward_micro"], 10**6)
    ceiling = 249616
    assert floor < ceiling
    upperclaims = json.loads((ROOT / "independent/inputs/claims.json").read_text())
    assert tr["upper_rational"] == upperclaims["catalogue_upper"]
    upper = net.upper(model, upperclaims)
    U = fmpq(upper["ceiling_micro"], 10**6)
    assert U < ceiling and (U - floor) * 100 < U
    out = dict(
        tree_sha256=digest(tree_bytes),
        archive_sha256=digest(archive),
        time=tr["snapshot_utc"],
        proven_root_signed_MVAr=seed_report,
        split_count=len(splitseen),
        leaf_count=len(leaves),
        leaf_checks=report,
        worst=worst,
        independent_lower=str(floor),
        independent_upper=str(U),
        width_over_upper_percent=str(100 * (U - floor) / U),
    )
    print(
        "all",
        len(leaves),
        "leaves verified; interval",
        float(floor),
        float(U),
        "gap percent",
        float(100 * (U - floor) / U),
    )
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    (HERE / "report.json").write_text(json.dumps(main(), indent=2) + "\n")
