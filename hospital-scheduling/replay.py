"""Rebuild and check published IHTP witnesses with Python 3.10 or newer."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
from itertools import accumulate
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
from urllib.request import urlopen
from zipfile import ZipFile

from component_bound import day_lower_bound


ROOT = Path(__file__).resolve().parent
COMMIT = "40e6e1345dd780afd052ea19ad0d4f84ea1cddb4"
FILES = f"https://raw.githubusercontent.com/ihtc2024/ihtc2024.github.io/{COMMIT}/assets/files"
CPP_HASH = "0b56fa75ea7de1d4a7e3dbd2d5b88e7ac779d69e4287e1247305d873a06a8afa"
HEADER_HASH = "9bea4c8066ef4a1c206b2be5a36302f8926f7fdc6087af5d20b417d0cf103ea6"


def check_hash(data, expected, label):
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {label}")
    return data


def fetch(url):
    with urlopen(url, timeout=60) as response:
        return response.read()


def cached_file(path, expected, load):
    if path.exists():
        return check_hash(path.read_bytes(), expected, path)
    data = check_hash(load(), expected, path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return data


def input_files(row, work, archives):
    name = row["instance"]
    public = name.startswith("i")
    category = "public" if public else "hidden"
    archive = "ihtc2024_competition_instances.zip" if public else "ihtc2024_final_instances.zip"

    def extract():
        if archive not in archives:
            archives[archive] = fetch(f"{FILES}/{archive}")
        with ZipFile(io.BytesIO(archives[archive])) as source:
            return source.read(f"{name}.json")

    instance = work / "instances" / f"{name}.json"
    baseline = work / "incumbents" / f"sol_{name}.json"
    case = cached_file(instance, row["instance_sha256"], extract)
    incumbent = cached_file(baseline, row["incumbent_sha256"],
                            lambda: fetch(f"{FILES}/solutions/{category}/IHTP/sol_{name}.json"))
    return instance, baseline, json.loads(case), json.loads(incumbent)


def reconstruct(incumbent, row, path):
    changes = json.loads((ROOT / row["file"]).read_text(encoding="utf8"))
    plan = {**incumbent, "patients": [dict(record) for record in incumbent["patients"]]}
    for record in plan["patients"]:
        if record["id"] in changes:
            if not isinstance(record.get("admission_day"), int):
                raise ValueError("Attempted to alter the theatre of an unscheduled patient")
            record["operating_theater"] = changes.pop(record["id"])
    if changes:
        raise ValueError(f"Unknown patient IDs in {row['file']}")
    canonical = json.dumps(plan, sort_keys=True, ensure_ascii=False, separators=(",", ":")) + "\n"
    check_hash(canonical.encode(), row["candidate_canonical_sha256"], row["file"])
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes((json.dumps(plan, indent=2) + "\n").encode())
    return plan


def daily_metrics(case, schedule):
    patients = {person["id"]: person for person in case["patients"]}
    capacities = {room["id"]: room["availability"] for room in case["operating_theaters"]}
    loads = defaultdict(Counter)
    surgeons = defaultdict(Counter)
    pairs = defaultdict(set)
    surgeries = 0
    for assignment in schedule["patients"]:
        day = assignment["admission_day"]
        if not isinstance(day, int):
            continue
        surgeries += 1
        room = assignment["operating_theater"]
        person = patients[assignment["id"]]
        loads[day][room] += person["surgery_duration"]
        surgeons[day][person["surgeon_id"]] += person["surgery_duration"]
        pairs[day].add((room, person["surgeon_id"]))
    days = []
    for day in range(case["days"]):
        for room, minutes in loads[day].items():
            if minutes > capacities[room][day]:
                raise ValueError(f"Room {room} exceeds daily minutes on day {day}")
        days.append((len(loads[day]), len(pairs[day]) - len(surgeons[day]), surgeons[day]))
    return surgeries, days


def check_theatres(case, incumbent, plan, row):
    original_count, original = daily_metrics(case, incumbent)
    count, candidate = daily_metrics(case, plan)
    room_weight = case["weights"]["open_operating_theater"]
    move_weight = case["weights"]["surgeon_transfer"]
    if original_count != count:
        raise ValueError("Surgery count changed")
    totals = (sum(d[0] for d in original), sum(d[0] for d in candidate),
              sum(d[1] for d in original), sum(d[1] for d in candidate))
    expected = tuple(int(row[k]) for k in ("old_room_days", "new_room_days", "old_transfers", "new_transfers"))
    if totals != expected:
        raise ValueError("Theatre totals do not match the published witness")
    old_rooms, new_rooms, old_moves, new_moves = totals
    gain = (old_rooms - new_rooms) * room_weight + (old_moves - new_moves) * move_weight
    if gain != int(row["improvement"]) or gain != int(row["organizer_cost"]) - int(row["candidate_cost"]):
        raise ValueError("Score delta disagrees with the published values")
    if row["run"] != "exact":
        return
    total_bound = 0
    for day, (rooms, transfers, workload) in enumerate(candidate):
        available = [room["availability"][day] for room in case["operating_theaters"]]
        required = sum(original[day][2].values())
        room_bound = next(k for k, minutes in enumerate(accumulate(sorted(available, reverse=True), initial=0))
                          if minutes >= required)
        bound = day_lower_bound(sorted(original[day][2].values(), reverse=True), available, room_weight, move_weight)
        if workload != original[day][2] or rooms != room_bound or rooms * room_weight + transfers * move_weight != bound:
            raise ValueError(f"Daily certificate failed on day {day}")
        total_bound += bound
    print(f"m28: {count} surgeries, {new_rooms} room-days, {new_moves} transfers. "
          f"Theatre cost {total_bound} meets the independent bound on all {len(candidate)} days.")


def compile_validator(work):
    source = work / "validator" / "IHTP_Validator.cc"
    header = source.with_name("json.hpp")
    cached_file(source, CPP_HASH, lambda: fetch(f"{FILES}/IHTP_Validator.cc"))
    cached_file(header, HEADER_HASH, lambda: fetch(
        "https://raw.githubusercontent.com/nlohmann/json/v3.11.3/single_include/nlohmann/json.hpp"))
    binary = source.with_name("IHTP_Validator.exe" if sys.platform == "win32" else "IHTP_Validator")
    gnu = shutil.which("g++") or shutil.which("clang++")
    if gnu:
        command = [gnu, "-O2", "-std=c++17", str(source), "-o", str(binary)]
    elif shutil.which("cl"):
        command = ["cl", "/nologo", "/EHsc", "/std:c++17", "/O2", str(source), f"/Fe:{binary}"]
    else:
        raise SystemExit("Install g++/clang++ or run in the Visual Studio x64 Native Tools prompt, then repeat --official.")
    subprocess.run(command, cwd=source.parent, check=True)
    return binary


def official_check(binary, instance, schedule, expected):
    output = subprocess.check_output([str(binary), str(instance), str(schedule)], text=True)
    cost = re.search(r"Total cost = (\d+)", output)
    violations = re.search(r"Total violations = (\d+)", output)
    if not cost or not violations or int(cost[1]) != expected or int(violations[1]) != 0:
        raise ValueError(f"Official validator rejected {schedule}\n{output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="Check the original 23 schedules and the stronger m28 witness.")
    parser.add_argument("--official", action="store_true", help="Build and run the organizers' C++ validator on each pair.")
    parser.add_argument("--workdir", type=Path, default=ROOT / ".replay")
    args = parser.parse_args()
    work = args.workdir.resolve()
    binary = compile_validator(work) if args.official else None
    with (ROOT / "results.csv").open(encoding="utf8", newline="") as stream:
        rows = [row for row in csv.DictReader(stream) if args.all or row["run"] == "exact"]
    archives = {}
    for row in rows:
        instance, baseline_path, case, incumbent = input_files(row, work, archives)
        dest = work / "candidates" / row["run"] / f"sol_{row['instance']}.json"
        plan = reconstruct(incumbent, row, dest)
        check_theatres(case, incumbent, plan, row)
        if binary:
            official_check(binary, instance, baseline_path, int(row["organizer_cost"]))
            official_check(binary, instance, dest, int(row["candidate_cost"]))
        print(f"{row['instance']} ({row['run']}): {row['organizer_cost']} -> {row['candidate_cost']}")
    print(f"{len(rows)} witnesses checked across {len({row['instance'] for row in rows})} instances.")


if __name__ == "__main__":
    main()
