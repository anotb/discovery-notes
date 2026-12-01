"""Check a hand-sized i19 counting argument and an integer dual certificate for m29."""

from collections import defaultdict
from itertools import accumulate
from pathlib import Path
import json

from eligibility import enumerate_starts


def capacity_count(minutes, durations):
    """Each group of k patients needs at least the sum of its k shortest procedures."""
    return sum(t <= minutes for t in accumulate(sorted(durations)))


def check_i19(instance, reference):
    people, _, _, surgeons, theatres, options = enumerate_starts(instance, reference)
    domains = defaultdict(set)
    for patient, day in options:
        domains[patient].add(day)

    def cut(surgeon, tight_days, day18_limit=None):
        cap = surgeons[surgeon][:]
        if day18_limit is not None:
            cap[18] = min(cap[18], day18_limit)
        eligible = {}
        durations = {p: people[p]["surgery_duration"] for p in domains}
        for p, days in domains.items():
            if people[p]["surgeon_id"] == surgeon:
                feasible = {d for d in days if cap[d] >= durations[p]}
                if feasible:
                    eligible[p] = feasible
        confined = {p for p, days in eligible.items() if days <= set(tight_days)}
        outside = len(eligible) - len(confined)
        # Count outside-eligible patients once. Bound the rest by pooled minutes
        # and, independently, by capacity on individual days. Reusing a patient
        # for two different day bounds can only increase the latter bound.
        pool = capacity_count(sum(cap[d] for d in tight_days), (durations[p] for p in confined))
        daily = sum(capacity_count(cap[d], (durations[p] for p in confined if d in eligible[p])) for d in tight_days)
        return outside + min(pool, daily)

    cuts = {
        "s0": ([], 12), "s1": ([17, 18, 21], 6), "s2": ([21], 3),
        "s3": ([16], 14), "s4": ([], 7), "s5": ([18, 21, 22, 23], 11),
        "s6": ([21, 22], 3),
    }
    assert set(surgeons) == set(cuts)
    assert all(cut(s, days) == maximum for s, (days, maximum) in cuts.items())
    assert sum(maximum for _, maximum in cuts.values()) == 56
    assert all(people[p]["surgery_duration"] % 30 == 0 for p in domains)
    assert cut("s1", cuts["s1"][0], day18_limit=450) == 5
    assert cut("s5", cuts["s5"][0], day18_limit=240) == 10
    assert sum(times[18] for times in theatres.values()) == 720 < 480 + 270
    return 55


def m29_rows(instance, reference):
    """Each column describes one admissible patient, start day and theatre."""
    people, beds, occupied, surgeons, theatres, options = enumerate_starts(instance, reference)
    rhs = {}
    columns = []
    for (patient, day), (_, available) in sorted(options.items()):
        p = people[patient]
        surgeon, gender = p["surgeon_id"], p["gender"]
        assert p["surgery_duration"] % 30 == 0
        units = p["surgery_duration"] // 30
        patient_row, surgeon_row = ("patient", patient), ("surgeon", surgeon, day)
        rhs[patient_row] = 1
        rhs[surgeon_row] = surgeons[surgeon][day] // 30
        common = {patient_row: 1, surgeon_row: units}
        for stay_day in range(day, day + p["length_of_stay"]):
            for g in ("all", gender):
                row = ("beds", g, stay_day)
                if row not in rhs:
                    rhs[row] = sum(
                        capacity - len(occupied[room, stay_day]) for room, capacity in beds.items()
                        if g == "all" or not occupied[room, stay_day] or occupied[room, stay_day][0] == g
                    )
                common[row] = 1
        for theatre in sorted(available):
            row = ("theatre", theatre, day)
            rhs[row] = theatres[theatre][day] // 30
            columns.append({**common, row: units})
    return rhs, columns


def check_m29(instance, reference):
    rhs, columns = m29_rows(instance, reference)
    certificate = json.loads(Path(__file__).with_name("m29-upper.json").read_bytes())
    denominator = certificate["denominator"]
    assert isinstance(denominator, int) and denominator > 0
    weight = {tuple(row): num for row, num in certificate["weights"]}
    assert len(weight) == len(certificate["weights"])
    assert all(row in rhs and isinstance(num, int) and num > 0 for row, num in weight.items())
    assert len(columns) == 2712
    for column in columns:
        assert sum(weight.get(row, 0) * value for row, value in column.items()) >= denominator
    numerator = sum(rhs[row] * value for row, value in weight.items())
    assert numerator * 6 == denominator * 757
    return numerator // denominator
