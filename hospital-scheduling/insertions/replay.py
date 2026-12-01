"""Rebuild each schedule from the pinned organizer files and run the original validator."""

import argparse
import copy
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import subprocess
from urllib.request import urlopen
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
MANIFEST = json.loads((HERE / "manifest.json").read_bytes())
BASE = (
    f"https://raw.githubusercontent.com/ihtc2024/ihtc2024.github.io/{MANIFEST['pin']}/"
)


def load(path, digest, fetch):
    if path.is_file():
        data = path.read_bytes()
    else:
        data = fetch()
        path.parent.mkdir(parents=True, exist_ok=True)
        assert sha256(data).hexdigest() == digest
        path.write_bytes(data)
    assert sha256(data).hexdigest() == digest
    return json.loads(data)


def instance(tag):
    group = "competition" if tag.startswith("i") else "final"
    data = urlopen(
        BASE + f"assets/files/ihtc2024_{group}_instances.zip", timeout=45
    ).read()
    with ZipFile(io.BytesIO(data)) as z:
        (member,) = [p for p in z.namelist() if Path(p).name == tag + ".json"]
        return z.read(member)


def room_links(solution):
    links = {}
    for n in solution["nurses"]:
        for row in n["assignments"]:
            for room in row["rooms"]:
                key = row["day"], row["shift"], room
                assert key not in links
                links[key] = n["id"]
    return links


def signature(sol):
    canonical = [
        sorted(sol["patients"], key=lambda p: p["id"]),
        sorted([*k, v] for k, v in room_links(sol).items()),
    ]
    return sha256(
        json.dumps(canonical, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def official(exe, ins, sol):
    proc = subprocess.run(
        [str(exe), str(ins), str(sol)], capture_output=True, text=True, check=True
    )
    assert int(re.search(r"Total violations\s*=\s*(\d+)", proc.stdout)[1]) == 0
    score = int(re.search(r"Total cost\s*=\s*(\d+)", proc.stdout)[1])
    parts = {
        k: int(v) for k, v in re.findall(r"^([A-Za-z]+)\.+(\d+) \(", proc.stdout, re.M)
    }
    assert sum(parts.values()) == score
    return score, parts


def rebuild(case, ref, patch, result):
    out = copy.deepcopy(ref)
    original = {p["id"]: p for p in ref["patients"]}
    new = {p["id"]: p for p in out["patients"]}
    people = {p["id"]: p for p in case["patients"]}
    assert set(original) == set(new) == set(people)
    for added in patch["admissions"]:
        key = added["id"]
        assert (
            not isinstance(original[key]["admission_day"], int)
            and not people[key]["mandatory"]
        )
        assert added["admission_day"] + people[key]["length_of_stay"] <= case["days"]
        new[key].update(added)
    assert all(
        new[k] == p for k, p in original.items() if isinstance(p["admission_day"], int)
    )
    assert (
        sum(isinstance(p["admission_day"], int) for p in new.values())
        == result["admitted_after"]
    )

    old = room_links(ref)
    current = dict(old)
    for day, shift, room, before, after in patch["room_nurse_changes"]:
        assert before != after and current[day, shift, room] == before
        current[day, shift, room] = after
    assert (
        len({k for k in old if old[k] != current[k]})
        == result["reassigned_room_shifts"]
    )
    shifts = {
        (n["id"], w["day"], w["shift"])
        for n in case["nurses"]
        for w in n["working_shifts"]
    }
    assert all((n, d, s) in shifts for (d, s, _), n in current.items())
    nursing = {n["id"]: n for n in out["nurses"]}
    rows = {}
    for n in out["nurses"]:
        for row in n["assignments"]:
            row["rooms"] = []
            rows[n["id"], row["day"], row["shift"]] = row
    for (day, shift, room), n in sorted(current.items()):
        if n not in nursing:
            nursing[n] = {"id": n, "assignments": []}
            out["nurses"].append(nursing[n])
        if (n, day, shift) not in rows:
            row = {"day": day, "shift": shift, "rooms": []}
            rows[n, day, shift] = row
            nursing[n]["assignments"].append(row)
        rows[n, day, shift]["rooms"].append(room)
    assert room_links(out).keys() == old.keys()
    assert signature(out) == result["schedule_signature"]
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--validator",
        type=Path,
        required=True,
        help="Original IHTP_Validator executable",
    )
    p.add_argument(
        "--cache",
        type=Path,
        required=True,
        help="Verified source inputs; missing entries download from the pin",
    )
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    for r in MANIFEST["results"]:
        tag = r["case"]
        meta = MANIFEST["cases"][tag]
        ip = args.cache / "instances" / (tag + ".json")
        rp = args.cache / "references" / (tag + ".json")
        case = load(ip, meta["instance_sha256"], lambda: instance(tag))
        ref = load(
            rp,
            meta["reference_sha256"],
            lambda: urlopen(BASE + meta["reference_path"], timeout=45).read(),
        )
        assert official(args.validator.resolve(), ip, rp) == (
            r["baseline"],
            r["cost_components_before"],
        )
        raw = (HERE / r["patch"]).read_bytes()
        assert sha256(raw).hexdigest() == r["patch_sha256"]
        sol = rebuild(case, ref, json.loads(raw), r)
        dst = args.output / r["label"] / ("sol_" + tag + ".json")
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_text(json.dumps(sol, separators=(",", ":")) + "\n")
        assert official(args.validator.resolve(), ip, dst) == (
            r["cost"],
            r["cost_components_after"],
        )
        print(
            r["label"],
            tag,
            "admissions",
            r["admitted_before"],
            "->",
            r["admitted_after"],
            "cost",
            r["baseline"],
            "->",
            r["cost"],
            "zero violations",
        )
