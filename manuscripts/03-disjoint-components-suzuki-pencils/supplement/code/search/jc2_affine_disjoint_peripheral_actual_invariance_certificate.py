#!/usr/bin/env python3
"""Peripheral-longitude invariance of actual pages in the nodal pencil.

For a nodal component, actual affine preimage pages form a finite etale
cover of the smooth locus and are therefore invariant under its peripheral
longitudes. In the thimble-adapted Picard--Lefschetz presentation, the
longitude actions on the first local branch are A on Fix(S) and B on
Fix(T). This condition was absent from the earlier marked finite search.

The certificate exhausts the only degree-four and degree-eight relation
tuples which survived the prior degree-two-to-nine search. No nonempty
longitude-invariant actual marking satisfies the Euler/Ferrand ledger.
This is a finite-range result, not an all-degree source-filling theorem.
"""

from __future__ import annotations

import json
from itertools import combinations

from search.jc2_affine_disjoint_degree8_source_filling_certificate import (
    _normalized_relation_tuples,
)
from search.jc2_affine_disjoint_pencil_marked_group_certificate import (
    Permutation,
    fixed_set,
    inverse,
    marked_degree_eight_hostile,
    marked_degree_four_hostile,
    transport_set,
)


def is_invariant_subset(
    permutation: Permutation,
    subset: set[int],
) -> bool:
    """Return whether subset is invariant under permutation."""

    degree = len(permutation)
    if set(permutation) != set(range(degree)):
        raise ValueError("the first argument must be a permutation")
    if not subset <= set(range(degree)):
        raise ValueError("the subset contains a point outside the sheet set")
    return transport_set(permutation, subset) == subset


def _nonempty_subsets(points: set[int]):
    ordered = sorted(points)
    for size in range(1, len(ordered) + 1):
        for row in combinations(ordered, size):
            yield set(row)


def _marking_profile(
    generators: dict[str, Permutation],
    actual_zero: set[int],
    actual_one: set[int],
) -> dict[str, object]:
    a = generators["a"]
    b = generators["b"]
    degree = len(a)
    transported_zero = transport_set(inverse(b), actual_zero)
    transported_one = transport_set(inverse(a), actual_one)
    capacities = (
        len(actual_zero & transported_zero),
        len(actual_one & transported_one),
    )
    required_nodes = len(actual_zero) + len(actual_one) + 1 - degree
    invariant = (
        is_invariant_subset(a, actual_zero),
        is_invariant_subset(b, actual_one),
    )
    return {
        "degree": degree,
        "actual_counts": (len(actual_zero), len(actual_one)),
        "longitude_invariant": invariant,
        "required_node_total": required_nodes,
        "transport_intersection_capacities": capacities,
        "ferrand_euler_coherent": (
            required_nodes >= 0
            and required_nodes <= sum(capacities)
        ),
    }


def known_marking_invariance_audit() -> dict[int, dict[str, object]]:
    """Audit the literal actual markings formerly used at degrees 4 and 8."""

    answer = {}
    for packet in (marked_degree_four_hostile(), marked_degree_eight_hostile()):
        degree = int(packet["degree"])
        generators = packet["generators"]
        actual = packet["marked_actual_sets"]
        zero = set(actual["C0"][0])
        one = set(actual["C1"][0])
        profile = _marking_profile(generators, zero, one)
        answer[degree] = {
            **profile,
            "c0_actual_is_longitude_invariant":
                profile["longitude_invariant"][0],
            "c1_actual_is_longitude_invariant":
                profile["longitude_invariant"][1],
        }
    return answer


def full_fixed_packet_audit() -> dict[int, dict[str, object]]:
    """Check full fixed sets in representative degree 4 and 8 packets."""

    answer = {}
    for packet in (marked_degree_four_hostile(), marked_degree_eight_hostile()):
        degree = int(packet["degree"])
        generators = packet["generators"]
        zero = fixed_set(generators["s"])
        one = fixed_set(generators["t"])
        profile = _marking_profile(generators, zero, one)
        answer[degree] = {
            **profile,
            "both_full_fixed_sets_longitude_invariant":
                all(profile["longitude_invariant"]),
        }
    return answer


def exhaustive_invariant_marking_search(
    degree: int,
) -> dict[str, object]:
    """Exhaust longitude-invariant markings at degree four or eight."""

    if degree not in (4, 8):
        raise ValueError("the exhaustive refinement is for degree 4 or 8")
    relation_tuples = _normalized_relation_tuples(degree)
    raw_markings = 0
    invariant_markings = 0
    coherent_markings = 0
    profiles: dict[tuple[object, ...], int] = {}

    for a, b, s, t in relation_tuples:
        generators = {"a": a, "b": b, "s": s, "t": t}
        for actual_zero in _nonempty_subsets(fixed_set(s)):
            for actual_one in _nonempty_subsets(fixed_set(t)):
                raw_markings += 1
                profile = _marking_profile(
                    generators,
                    actual_zero,
                    actual_one,
                )
                if not all(profile["longitude_invariant"]):
                    continue
                invariant_markings += 1
                if not profile["ferrand_euler_coherent"]:
                    continue
                coherent_markings += 1
                key = (
                    profile["actual_counts"],
                    profile["transport_intersection_capacities"],
                    profile["required_node_total"],
                )
                profiles[key] = profiles.get(key, 0) + 1

    return {
        "degree": degree,
        "normalization": "A is a cycle-type representative",
        "simultaneous_relabelling_exhaustive": True,
        "normalized_relation_tuples": len(relation_tuples),
        "nonempty_raw_markings": raw_markings,
        "peripheral_invariant_markings": invariant_markings,
        "coherent_peripheral_invariant_markings": coherent_markings,
        "coherent_profiles": profiles,
    }


def degree_nine_capacity_audit() -> dict[str, object]:
    """Restate the exact capacity conclusion of the prior exhaustive row."""

    degree = 9
    fixed_counts = (3, 3)
    return {
        "degree": degree,
        "prior_normalized_relation_tuple_count": 162,
        "fixed_counts": fixed_counts,
        "maximum_actual_sum": sum(fixed_counts),
        "minimum_euler_actual_sum": degree - 1,
        "coherent_marking_possible": sum(fixed_counts) >= degree - 1,
        "scope": "imports the prior exhaustive degree-nine relation row",
    }


def build_certificate() -> dict[str, object]:
    rows = {
        degree: exhaustive_invariant_marking_search(degree)
        for degree in (4, 8)
    }
    degree_nine = degree_nine_capacity_audit()
    finite_closed = (
        all(
            row["coherent_peripheral_invariant_markings"] == 0
            for row in rows.values()
        )
        and not degree_nine["coherent_marking_possible"]
    )
    return {
        "known_marking_invariance": known_marking_invariance_audit(),
        "full_fixed_packet_audit": full_fixed_packet_audit(),
        "exhaustive_invariant_marking_rows": rows,
        "degree_nine_capacity": degree_nine,
        "actual_pages_must_be_peripheral_longitude_invariant": True,
        # Degrees 2,3,5,6,7 were already empty in the prior exact search.
        "marked_degrees_two_through_nine_closed": finite_closed,
        "all_degree_source_filling_closed": False,
        "nodal_cubic_support_excluded_all_degrees": False,
        "jc2_proved": False,
    }


def main() -> None:
    print(json.dumps(build_certificate(), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
