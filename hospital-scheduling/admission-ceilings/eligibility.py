"""Single-patient placement eligibility and residual capacities for pinned references."""

from collections import defaultdict


def enumerate_starts(instance, reference):
    days = instance["days"]
    people = {p["id"]: p for p in instance["patients"]}
    beds = {room["id"]: room["capacity"] for room in instance["rooms"]}
    occupied = defaultdict(list)
    surgeon = {p["id"]: p["max_surgery_time"][:] for p in instance["surgeons"]}
    theatre = {p["id"]: p["availability"][:] for p in instance["operating_theaters"]}
    available_shifts = {(s["day"], s["shift"]) for n in instance["nurses"] for s in n["working_shifts"]}

    def occupy(p, room, start):
        for day in range(start, min(days, start + p["length_of_stay"])):
            occupied[room, day].append(p["gender"])

    for p in instance["occupants"]:
        occupy(p, p["room_id"], 0)
    excluded = []
    for row in reference["patients"]:
        p = people[row["id"]]
        day = row["admission_day"]
        if not isinstance(day, int):
            assert not p["mandatory"]
            excluded.append(p)
            continue
        occupy(p, row["room"], day)
        duration = p["surgery_duration"]
        surgeon[p["surgeon_id"]][day] -= duration
        theatre[row["operating_theater"]][day] -= duration

    options = {}
    for p in excluded:
        for day in range(p["surgery_release_day"], days - p["length_of_stay"] + 1):
            duration = p["surgery_duration"]
            if surgeon[p["surgeon_id"]][day] < duration:
                continue
            theatres = [t for t, cap in theatre.items() if cap[day] >= duration]
            stay = range(day, day + p["length_of_stay"])
            if not theatres or any((d, s) not in available_shifts for d in stay for s in instance["shift_types"]):
                continue
            rooms = [r for r, cap in beds.items() if r not in p["incompatible_room_ids"] and all(
                len(occupied[r, d]) < cap and all(g == p["gender"] for g in occupied[r, d])
                for d in stay
            )]
            if rooms:
                options[p["id"], day] = (rooms, theatres)
    return people, beds, occupied, surgeon, theatre, options
