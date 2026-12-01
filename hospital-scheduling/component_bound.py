"""Prove a lower bound on theatre cost with all admission decisions fixed.

A bipartite graph joins each working surgeon to the operating rooms they use.
With S surgeons, K rooms and C components, it has at least S + K - C edges.
The benchmark counts E - S transfers, so at least K - C transfers are needed.

Each component must have enough theatre time to cover its surgeons' operations.
We enumerate partitions of surgeon workloads and room capacities into groups
and maximize the possible component count C, with surgical cases relaxed to
divisible minutes. Giving K rooms the K largest capacities relaxes any choice
of K rooms. Both relaxations can only decrease the lower bound on transfers.
"""
from functools import lru_cache
from itertools import accumulate


def subset_sums(values):
    sums = [0]
    for value in values:
        sums.extend([total + value for total in sums])
    return sums


def max_capacity_feasible_components(demands, capacities):
    loads = subset_sums(demands)
    space = subset_sums(capacities)

    @lru_cache(None)
    def visit(surgeons, rooms):
        if not surgeons or not rooms:
            raise ValueError("A group must have at least one surgeon and one room")
        if loads[surgeons] > space[rooms]:
            raise ValueError("State is capacity infeasible")
        best = 1
        maximum = min(surgeons.bit_count(), rooms.bit_count())
        if maximum == 1:
            return best

        # Every partition has exactly one group containing the first surgeon.
        anchor = surgeons & -surgeons
        remaining_surgeons = surgeons ^ anchor
        extra_surgeons = 0
        while True:
            group = anchor | extra_surgeons
            other_surgeons = surgeons ^ group
            if other_surgeons:
                group_rooms = rooms
                while group_rooms:
                    other_rooms = rooms ^ group_rooms
                    remaining_possible = min(other_surgeons.bit_count(), other_rooms.bit_count())
                    if (1 + remaining_possible > best
                            and loads[group] <= space[group_rooms]
                            and loads[other_surgeons] <= space[other_rooms]):
                        best = max(best, 1 + visit(other_surgeons, other_rooms))
                        if best == maximum:
                            return best
                    group_rooms = (group_rooms - 1) & rooms
            if extra_surgeons == remaining_surgeons:
                break
            extra_surgeons = (extra_surgeons - remaining_surgeons) & remaining_surgeons
        return best

    return visit(len(loads) - 1, len(space) - 1)


def day_lower_bound(workload, available, room_weight, transfer_weight):
    """Compute entirely from case requirements and theatre availability."""
    if not workload:
        return 0
    capacities = sorted((time for time in available if time > 0), reverse=True)
    required = sum(workload)
    minimum = next(k for k, cap in enumerate(accumulate(capacities), 1) if cap >= required)
    best_bound = None
    for k in range(minimum, len(capacities) + 1):
        if best_bound is not None and k * room_weight >= best_bound:
            break
        groups = max_capacity_feasible_components(workload, capacities[:k])
        bound = k * room_weight + (k - groups) * transfer_weight
        best_bound = bound if best_bound is None else min(best_bound, bound)
    return best_bound
