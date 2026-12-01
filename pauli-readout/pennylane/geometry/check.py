"""Summarize the frozen support survey, or replay an individual HDF5 comparison."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parent


def support_hash(words):
    labels = sorted(w for w in words if set(w) != {"I"})
    if len(labels) != len(set(labels)):
        raise ValueError("duplicate Pauli labels")
    return hashlib.sha256(("\n".join(labels) + "\n").encode("ascii")).hexdigest()


def check_source(row, filename):
    import h5py
    sys.path.insert(0, str(ROOT.parent))
    from source import read_hamiltonian
    if filename:
        with h5py.File(filename) as f:
            terms = read_hamiltonian(f["hamiltonian"], row["qubits"])
    else:
        import fsspec
        if row["method"] != "ranges":
            raise ValueError("use --file to check this HDF5 layout")
        with fsspec.open(row["url"], "rb", block_size=65536, cache_type="blockcache",
                         headers={"If-Match": row["etag"]}) as raw, h5py.File(raw, "r") as f:
            if "treedef" not in f["hamiltonian"]:
                raise ValueError("use --file for the legacy encoding")
            terms = read_hamiltonian(f["hamiltonian"], row["qubits"])
    words = [w for w, c in terms if c != 0]
    actual = support_hash(words)
    if row.get("support_sha256"):
        if actual != row["support_sha256"] or len(words) - 1 != row["nonidentity_terms"]:
            raise ValueError("frozen support differs")
    return actual


def compare_catalog(rows, molecules):
    query = ("query Get($id:String!, $p:[DatasetParameterInput!]){datasetClass(id:$id)"
             "{datasets(parameters:$p){id}}}")
    for mol in sorted(molecules):
        params = [{"name": "molname", "values": [mol]}, {"name": "basis", "values": ["STO-3G"]}]
        payload = json.dumps({"query": query, "variables": {"id": "qchem", "p": params}}).encode()
        req = Request("https://cloud.pennylane.ai/graphql", data=payload,
                      headers={"Content-Type": "application/json"})
        with urlopen(req, timeout=20) as resp:
            live = {r["id"] for r in json.load(resp)["data"]["datasetClass"]["datasets"]}
        frozen = {r["dataset_id"] for r in rows if r["molecule"] == mol}
        print(mol, len(live), "currently listed;", len(live - frozen), "added,", len(frozen - live), "removed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("molecule", choices=("H2O", "LiH", "BH3"), nargs="?")
    parser.add_argument("bond", nargs="?", help="bond length as recorded, in angstroms")
    parser.add_argument("--file", type=Path, help="original local HDF5 file")
    parser.add_argument("--catalog", action="store_true", help="compare the current provider catalog with the manifest")
    args = parser.parse_args()
    rows = json.loads((ROOT / "manifest.json").read_text(encoding="utf8"))["records"]
    anchors = {p.stem: support_hash(p.read_text().splitlines()) for p in (ROOT.parent / "inputs").glob("*.txt")}
    if len({r["dataset_id"] for r in rows}) != len(rows):
        raise ValueError("duplicate dataset ID")
    if args.catalog:
        if args.molecule or args.bond or args.file:
            parser.error("--catalog takes no record arguments")
        compare_catalog(rows, anchors)
        return
    if args.molecule is not None:
        if args.bond is None:
            parser.error("a bond length is required")
        matches = [r for r in rows if (r["molecule"], r["bond_angstrom"]) == (args.molecule, args.bond)]
        if len(matches) != 1:
            parser.error("no unique record with this molecule and bond length")
        row = matches[0]
        actual = check_source(row, args.file)
        print(row["molecule"], row["bond_angstrom"], actual, "certificate support matches" if actual == anchors[args.molecule]
              else "different support")
        return
    if args.bond is not None or args.file:
        parser.error("specify both molecule and bond length to replay a source")
    for molecule in anchors:
        these = [r for r in rows if r["molecule"] == molecule]
        tally = Counter(
            "unverified" if not r.get("support_sha256") else
            "match" if r["support_sha256"] == anchors[molecule] else "different" for r in these
        )
        print(f"{molecule}: {len(these)} listed, {tally['match']} match, "
              f"{tally['different']} different, {tally['unverified']} unverified")


if __name__ == "__main__":
    main()
