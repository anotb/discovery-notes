# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Independent replay of the frozen, recursively split IEEE118 API certificate."""

import argparse, copy, gzip, hashlib, importlib.util, json, tempfile, zipfile
from contextlib import contextmanager
from itertools import product
from pathlib import Path
from flint import fmpq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
DATA = HERE.parent
COMPACT_SHA256 = "f08ac260a0f71f0b30bf643038cbb2c6308cb5b1205b1f0d912ec93f85641f63"
COMPACT_JSON_SHA256 = "f33333558ff4d3e30663b8590c6d063ecdfd8c4ab83bfd971eb0179284c3f30c"


def module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def fixed_int(x):
    return type(x) is int


@contextmanager
def open_witnesses(local_archive, leaves, meta):
    if local_archive is not None:
        locator = module(DATA / "verify.py", "terminal_asset")
        archive = locator.locate_archive(local_archive, meta)
        with zipfile.ZipFile(archive) as z:
            names = z.namelist()
            assert len(set(names)) == len(names) and set(names) == {
                k + ".json" for k in leaves
            }

            def read(key):
                raw = z.read(key + ".json")
                assert digest(raw) == leaves[key]["sha256"]
                return raw

            yield read
        return
    compressed = (DATA / "compact/multipliers.json.gz").read_bytes()
    assert digest(compressed) == COMPACT_SHA256 and len(compressed) == 2273144
    decoded = gzip.decompress(compressed)
    assert digest(decoded) == COMPACT_JSON_SHA256
    content = json.loads(decoded)
    fields = {
        "angle",
        "balance",
        "cross_cuts",
        "current_secants",
        "denominator",
        "domain",
        "line_current",
        "objective_scale",
        "psd_shift_numerator",
        "thermal",
        "variable_current",
        "voltage",
    }
    assert set(content) == set(leaves) and all(
        set(v) == fields for v in content.values()
    )

    def read(key):
        return json.dumps(content[key], sort_keys=True, separators=(",", ":")).encode()

    yield read


def main(local_archive):
    seeds = module(ROOT / "localization/independent/check.py", "range_proofs")
    net = seeds.net
    model = net.model()
    tree_bytes = (DATA / "tree.json").read_bytes()
    tr = json.loads(tree_bytes)
    meta = json.loads((DATA / "asset.json").read_text())
    assert (
        meta["sha256"]
        == "cca935806f2ae2e1008ad0252795b27a9bb3ec96638b4e9e748d4c6c2dac93bc"
    )
    assert (
        digest(tree_bytes)
        == "faf1524b8eca8dc5b5be938c11bc100cb2b5bff80ee5952441aaabf98812fef2"
    )
    assert tr["case"] == "pglib_opf_case118_ieee__api"
    assert tr["source_sha256"] == digest(
        (ROOT / "pglib_opf_case118_ieee__api.m").read_bytes()
    )
    assert tr["completed_utc"] == "2026-12-01T08:08:00.097214+00:00"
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
    assert len(leaves) == len(roots) + len(splitseen) == 292
    report = {}
    certvals = []
    # Give an isolated copy of the prior interval checker its documented
    # witness layout. The network, earlier root proofs and archive stay read-only.
    checker = module(
        ROOT / "localization/independent/check.py", "leaf_interval_checker"
    )
    with (
        tempfile.TemporaryDirectory() as temp,
        open_witnesses(local_archive, tr["leaves"], meta) as read,
    ):
        path = Path(temp)
        checker.HERE = path / "independent"
        checker.HERE.mkdir()
        (path / "witnesses").mkdir()
        for key, domain in sorted(leaves.items()):
            raw = read(key)
            metadata = tr["leaves"][key]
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
            (checker.HERE / "hashes.json").write_text(json.dumps({"leaf": digest(raw)}))
            (path / "witnesses/leaf.json").write_bytes(raw)
            proof = checker.compile_witness("leaf", clipped)
            bound = proof["check"](proof["origin"])
            claim = net.exact(metadata["lower_rational"])
            assert bound >= claim, (key, bound, claim)
            certvals.append(claim)
            report[key] = dict(
                downward_micro=int(bound * 10**6),
                min_pivot=proof["pivot"],
                original_full_witness_sha256=metadata["sha256"],
            )
            if len(report) % 50 == 0:
                print("Verified", len(report), "of", len(leaves), flush=True)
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
    prior = json.loads(
        (ROOT / "localization/subpercent/independent/report.json").read_text()
    )
    old_lower = net.exact(prior["independent_lower"])
    assert U == net.exact(prior["independent_upper"]) and floor > old_lower
    out = dict(
        tree_sha256=digest(tree_bytes),
        full_archive_sha256=meta["sha256"],
        compact_sha256=COMPACT_SHA256,
        audited_input="full" if local_archive is not None else "compact",
        time=tr["completed_utc"],
        proven_root_signed_MVAr=seed_report,
        split_count=len(splitseen),
        leaf_count=len(leaves),
        leaf_checks=report,
        worst=worst,
        independent_lower=str(floor),
        independent_upper=str(U),
        prior_subpercent_width=str(U - old_lower),
        terminal_width=str(U - floor),
        prior_width_removed_percent=str(100 * (floor - old_lower) / (U - old_lower)),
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
    p = argparse.ArgumentParser()
    choice = p.add_mutually_exclusive_group()
    choice.add_argument(
        "--archive", type=Path, help="Existing terminal witness ZIP for offline replay"
    )
    choice.add_argument(
        "--compact",
        action="store_true",
        help="Use the included offline multipliers (default)",
    )
    p.add_argument("--output", type=Path, default=HERE / "report.json")
    args = p.parse_args()
    args.output.write_text(json.dumps(main(args.archive), indent=2) + "\n")
