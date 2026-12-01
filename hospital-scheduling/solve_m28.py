"""Construct an optimal fixed-date theatre schedule from the m28 incumbent alone."""
import argparse
from collections import defaultdict
import csv
from functools import lru_cache
from itertools import accumulate, combinations_with_replacement, product
import json
from pathlib import Path

from component_bound import day_lower_bound
from replay import ROOT, compile_validator, daily_metrics, input_files, official_check


def groupings(cases, sections):
    """Return a witness for each feasible multiset of chunk durations."""
    existing = {(): ()}
    for minutes, patient in sorted(cases, reverse=True):
        updated = {}
        for grouping in existing.values():
            for index in range(min(len(grouping) + 1, sections)):
                trial = list(grouping)
                if index == len(grouping):
                    trial.append((minutes, (patient,)))
                else:
                    old_minutes, patients = trial[index]
                    trial[index] = (old_minutes + minutes, patients + (patient,))
                trial.sort(reverse=True)
                key = tuple(chunk[0] for chunk in trial)
                updated.setdefault(key, tuple(trial))
        existing = updated
    return [groups for sizes, groups in existing.items() if len(sizes) == sections]


def pack(chunks, rooms):
    chunks = sorted(chunks, reverse=True)

    @lru_cache(None)
    def place(index, spaces):
        if index == len(chunks):
            return ()
        minutes = chunks[index][0]
        tried = set()
        for room, space in enumerate(spaces):
            if space < minutes or space in tried:
                continue
            tried.add(space)
            remaining = list(spaces)
            remaining[room] -= minutes
            result = place(index + 1, tuple(remaining))
            if result is not None:
                return (room,) + result
        return None

    assignment = place(0, tuple(capacity for capacity, _ in rooms))
    if assignment is None:
        return None
    return {patient: rooms[room][1] for (_, patients), room in zip(chunks, assignment) for patient in patients}


def solve_day(groups, capacities, room_weight, transfer_weight):
    cases = list(groups.values())
    workloads = [sum(minutes for minutes, _ in patients) for patients in cases]
    available = sorted(capacities, reverse=True)
    raw = [minutes for minutes, _ in available]
    count = next(k for k, cap in enumerate(accumulate(raw), 1) if cap >= sum(workloads))
    bound = day_lower_bound(workloads, raw, room_weight, transfer_weight)
    moves, remainder = divmod(bound - room_weight * count, transfer_weight)
    if moves < 0 or remainder:
        raise ValueError("Bound cannot be attained at the minimum room count")

    # A surgeon with q transfers can use q+1 chunks, each a subset of their
    # cases. Enumerate distributions of transfers, split each surgeon's cases
    # accordingly, then pack the indivisible chunks into the largest rooms.
    @lru_cache(None)
    def splits(surgeon, parts):
        return groupings(cases[surgeon], parts)

    for extra in combinations_with_replacement(range(len(cases)), moves):
        options = [splits(s, 1 + extra.count(s)) for s in range(len(cases))]
        for grouping in product(*options):
            allocation = pack([chunk for groups in grouping for chunk in groups], available[:count])
            if allocation is not None:
                return allocation, bound
    raise ValueError("The relaxed component bound could not be attained")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, default=ROOT / ".replay")
    parser.add_argument("--official", action="store_true", help="Also compile and run the official validator.")
    args = parser.parse_args()
    work = args.workdir.resolve()
    with (ROOT / "results.csv").open(encoding="utf8", newline="") as stream:
        row = next(r for r in csv.DictReader(stream) if r["instance"] == "m28" and r["run"] == "exact")
    instance, _, case, baseline = input_files(row, work, {})
    patients = {p["id"]: p for p in case["patients"]}
    schedule = {**baseline, "patients": [dict(a) for a in baseline["patients"]]}
    days = defaultdict(lambda: defaultdict(list))
    for a in schedule["patients"]:
        if isinstance(a["admission_day"], int):
            p = patients[a["id"]]
            days[a["admission_day"]][p["surgeon_id"]].append((p["surgery_duration"], p["id"]))
    chosen = {}
    lower = 0
    room_weight = case["weights"]["open_operating_theater"]
    transfer_weight = case["weights"]["surgeon_transfer"]
    for day, groups in sorted(days.items()):
        caps = [(room["availability"][day], room["id"]) for room in case["operating_theaters"]]
        allocation, bound = solve_day(groups, caps, room_weight, transfer_weight)
        chosen.update(allocation)
        lower += bound
    for record in schedule["patients"]:
        if record["id"] in chosen:
            record["operating_theater"] = chosen[record["id"]]
    count, metrics = daily_metrics(case, schedule)
    openings = sum(m[0] for m in metrics)
    moves = sum(m[1] for m in metrics)
    if openings * room_weight + moves * transfer_weight != lower:
        raise ValueError("Constructed plan did not attain the bound")
    path = work / "sol_m28_generated.json"
    path.write_bytes((json.dumps(schedule, indent=2) + "\n").encode())
    print(f"Constructed {count} surgeries in {openings} room-days with {moves} transfers. "
          f"Theatre cost and lower bound both equal {lower}.")
    if args.official:
        official_check(compile_validator(work), instance, path, int(row["candidate_cost"]))
        print(f"Official validator: total cost {row['candidate_cost']}, zero violations.")


if __name__ == "__main__":
    main()
