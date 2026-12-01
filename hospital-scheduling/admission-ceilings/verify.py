"""Replay both count witnesses and verify their upper bounds with integer arithmetic."""

import argparse
import copy
from hashlib import sha256
import json
from pathlib import Path
import sys
from urllib.request import urlopen

from bounds import check_i19, check_m29

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "insertions"))
from replay import BASE, MANIFEST as SOURCE, instance, load, official, signature


def rebuild(tag, case, source, record):
    raw = (HERE / f"{tag}-witness.json").read_bytes()
    assert sha256(raw).hexdigest() == record["witness_patch_sha256"]
    patch = json.loads(raw)
    assert not patch["new_room_nurse_links"] and record["additional_room_nurse_links"] == 0
    plan = copy.deepcopy(source)
    current = {p["id"]: p for p in plan["patients"]}
    people = {p["id"]: p for p in case["patients"]}
    assert len(current) == len(plan["patients"]) == len(people)
    assert sum(isinstance(p["admission_day"], int) for p in current.values()) == record["original_admissions"]
    added = set()
    for row in patch["admissions"]:
        assert set(row) == {"id", "admission_day", "room", "operating_theater"}
        pid = row["id"]
        assert pid not in added and not people[pid]["mandatory"]
        assert not isinstance(current[pid]["admission_day"], int)
        assert people[pid]["surgery_release_day"] <= row["admission_day"]
        assert row["admission_day"] + people[pid]["length_of_stay"] <= case["days"]
        current[pid].update(row)
        added.add(pid)
    assert len(added) == record["extra_admissions"]
    assert all(row == current[row["id"]] for row in source["patients"] if row["id"] not in added)
    assert source["nurses"] == plan["nurses"]
    assert signature(plan) == record["schedule_signature"]
    return plan


def check_cost(exe, instance_path, path, costs):
    assert official(exe, instance_path, path) == (costs["total"], costs["components"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True, help="Inputs and references, fetched at the pin if absent")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--validator", type=Path, required=True, help="Compiled organizer IHTP_Validator")
    args = parser.parse_args()
    manifest = json.loads((HERE / "manifest.json").read_bytes())
    assert SOURCE["pin"] == manifest["pin"]
    args.output.mkdir(parents=True, exist_ok=True)
    for tag, bound in [("i19", check_i19), ("m29", check_m29)]:
        r = manifest["cases"][tag]
        ip = args.cache / "instances" / f"{tag}.json"
        rp = args.cache / "references" / f"{tag}.json"
        case = load(ip, r["instance_sha256"], lambda: instance(tag))
        source = load(rp, r["reference_sha256"], lambda: urlopen(BASE + r["reference_path"], timeout=45).read())
        costs = r["cost_comparison"]
        check_cost(args.validator.resolve(), ip, rp, costs["reference"])
        plan = rebuild(tag, case, source, r)
        out = args.output / f"sol_{tag}.json"
        out.write_text(json.dumps(plan, separators=(",", ":")) + "\n", encoding="utf-8")
        check_cost(args.validator.resolve(), ip, out, costs["count_witness"])
        upper = bound(case, source)
        assert upper == r["upper_bound"]
        print(f"{tag} extras [{r['extra_admissions']}, {upper}], cost {costs['reference']['total']} "
              f"-> {costs['count_witness']['total']}, zero violations, all original placements and nurse assignments fixed")


if __name__ == "__main__":
    main()
