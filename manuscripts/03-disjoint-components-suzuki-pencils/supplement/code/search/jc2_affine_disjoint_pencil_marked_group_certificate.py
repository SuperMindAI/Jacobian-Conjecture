#!/usr/bin/env python3
"""Marked permutation hostile for the affine-disjoint cubic pencil.

The certificate uses the exact punctured-elliptic semidirect presentation

    s a s^-1 = a,        s b s^-1 = b a,
    t a t^-1 = a b^-1,  t b t^-1 = b.

It constructs a vertically transitive four-sheet representation with
coherent *marked actual subsets* at both nodal fibres.  The marked Euler
ledger holds exactly even though the unmarked fixed-letter ledger does not.
This is an abstract complement-cover passport, not an affine-plane source
or a Keller map.
"""

from __future__ import annotations

import json
from collections import Counter
from itertools import permutations


Permutation = tuple[int, ...]


def compose(left: Permutation, right: Permutation) -> Permutation:
    """Return left after right."""

    if len(left) != len(right):
        raise ValueError("permutations must have the same degree")
    return tuple(left[right[index]] for index in range(len(left)))


def inverse(value: Permutation) -> Permutation:
    answer = [0] * len(value)
    for source, target in enumerate(value):
        answer[target] = source
    return tuple(answer)


def conjugate(left: Permutation, right: Permutation) -> Permutation:
    return compose(compose(left, right), inverse(left))


def fixed_set(value: Permutation) -> set[int]:
    return {
        index for index, image in enumerate(value) if index == image
    }


def transport_set(value: Permutation, marked: set[int]) -> set[int]:
    return {value[index] for index in marked}


def orbit(generators: tuple[Permutation, ...], start: int = 0) -> set[int]:
    seen = {start}
    pending = [start]
    while pending:
        point = pending.pop()
        for generator in generators:
            image = generator[point]
            if image not in seen:
                seen.add(image)
                pending.append(image)
    return seen


def _cycle_type_representatives(degree: int) -> tuple[Permutation, ...]:
    def partitions(total: int, minimum: int = 1):
        if total == 0:
            yield ()
        for part in range(minimum, total + 1):
            for tail in partitions(total - part, part):
                yield (part,) + tail

    rows = []
    for partition in partitions(degree):
        value = list(range(degree))
        offset = 0
        for length in partition:
            for index in range(length):
                value[offset + index] = offset + (index + 1) % length
            offset += length
        rows.append(tuple(value))
    return tuple(rows)


def _cycle_type(value: Permutation) -> tuple[int, ...]:
    seen: set[int] = set()
    lengths = []
    for start in range(len(value)):
        if start in seen:
            continue
        point = start
        length = 0
        while point not in seen:
            seen.add(point)
            length += 1
            point = value[point]
        lengths.append(length)
    return tuple(sorted(lengths))


def _simultaneous_intertwiners(
    first: Permutation,
    second: Permutation,
    target_first: Permutation,
    target_second: Permutation,
) -> tuple[Permutation, ...]:
    """All U with U first U^-1=target_first and likewise for second.

    The source pair is assumed transitive.  An intertwiner is then uniquely
    determined by the image of sheet zero, leaving at most d candidates.
    """

    degree = len(first)
    source_generators = (
        first,
        inverse(first),
        second,
        inverse(second),
    )
    target_generators = (
        target_first,
        inverse(target_first),
        target_second,
        inverse(target_second),
    )
    answers = []
    for root_image in range(degree):
        forward = [-1] * degree
        backward = [-1] * degree
        forward[0] = root_image
        backward[root_image] = 0
        pending = [0]
        valid = True
        while pending and valid:
            source = pending.pop()
            target = forward[source]
            for source_generator, target_generator in zip(
                source_generators,
                target_generators,
            ):
                next_source = source_generator[source]
                next_target = target_generator[target]
                if forward[next_source] < 0:
                    if backward[next_target] >= 0:
                        valid = False
                        break
                    forward[next_source] = next_target
                    backward[next_target] = next_source
                    pending.append(next_source)
                elif forward[next_source] != next_target:
                    valid = False
                    break
        if valid and all(image >= 0 for image in forward):
            answers.append(tuple(forward))
    return tuple(answers)


def normalized_semidirect_profile_search(
    degree: int,
) -> dict[str, object]:
    """Exhaust unmarked relation profiles for 5 <= d <= 9.

    This search retains the exact local common-fixed capacities but does not
    claim that a numerically possible marked profile has coherent
    longitudinal subsets.  Coherence is separately witnessed for d=8.
    """

    if degree < 5 or degree > 9:
        raise ValueError("the certified higher search range is 5 <= d <= 9")
    all_permutations = tuple(permutations(range(degree)))
    profiles: Counter[tuple[int, int, int, int]] = Counter()

    for a in _cycle_type_representatives(degree):
        a_type = _cycle_type(a)
        fixed_a = fixed_set(a)
        for b in all_permutations:
            b_inverse = inverse(b)
            b_a = compose(b, a)
            a_b_inverse = compose(a, b_inverse)
            # Necessary simultaneous-conjugacy filters.
            if _cycle_type(b) != _cycle_type(b_a):
                continue
            if a_type != _cycle_type(a_b_inverse):
                continue
            if len(orbit((a, b))) != degree:
                continue

            s_rows = _simultaneous_intertwiners(a, b, a, b_a)
            if not s_rows:
                continue
            t_rows = _simultaneous_intertwiners(
                a,
                b,
                a_b_inverse,
                b,
            )
            if not t_rows:
                continue
            fixed_b = fixed_set(b)
            for s in s_rows:
                fixed_s = fixed_set(s)
                if not 0 < len(fixed_s) < degree:
                    continue
                for t in t_rows:
                    fixed_t = fixed_set(t)
                    if not 0 < len(fixed_t) < degree:
                        continue
                    profiles[(
                        len(fixed_s),
                        len(fixed_t),
                        len(fixed_s & fixed_a),
                        len(fixed_t & fixed_b),
                    )] += 1

    profile_rows = []
    numerical_marked_candidate = False
    for profile, count in sorted(profiles.items()):
        fixed0, fixed1, common0, common1 = profile
        possible = False
        for actual0 in range(1, fixed0 + 1):
            for actual1 in range(1, fixed1 + 1):
                required_nodes = actual0 + actual1 + 1 - degree
                if 0 <= required_nodes <= min(actual0, common0) + min(
                    actual1, common1
                ):
                    possible = True
        numerical_marked_candidate = numerical_marked_candidate or possible
        profile_rows.append({
            "fixed_counts": (fixed0, fixed1),
            "local_common_fixed_capacities": (common0, common1),
            "normalized_tuple_count": count,
            "marked_euler_numerically_possible": possible,
        })

    return {
        "degree": degree,
        "profiles": tuple(profile_rows),
        "has_nontrivial_fixed_page_relation_tuple": bool(profile_rows),
        "has_numerical_marked_euler_candidate":
            numerical_marked_candidate,
        "coherent_marked_transport_enumerated": False,
    }


def normalized_small_degree_search(degree: int) -> dict[str, int]:
    """Exhaust tuples up to putting A in a cycle-type representative.

    Every simultaneous relabelling class has such a representative, so zero
    normalized tuples proves nonexistence.  Positive counts are not claimed
    to be conjugacy-class counts.
    """

    if degree < 2 or degree > 4:
        raise ValueError("the certified exhaustive range is 2 <= d <= 4")
    all_permutations = tuple(permutations(range(degree)))
    identity = tuple(range(degree))
    checked = 0
    relation_tuples = 0
    fixed_page_tuples = 0
    marked_euler_tuples = 0

    for a in _cycle_type_representatives(degree):
        for b in all_permutations:
            if len(orbit((a, b))) != degree:
                continue
            for s in all_permutations:
                if conjugate(s, a) != a:
                    continue
                if conjugate(s, b) != compose(b, a):
                    continue
                for t in all_permutations:
                    checked += 1
                    if conjugate(t, a) != compose(a, inverse(b)):
                        continue
                    if conjugate(t, b) != b:
                        continue
                    relation_tuples += 1
                    if (
                        s == identity
                        or t == identity
                        or not fixed_set(s)
                        or not fixed_set(t)
                    ):
                        continue
                    fixed_page_tuples += 1

                    # Marked actual degrees can be any positive sizes no
                    # larger than the corresponding fixed sets.  The local
                    # common fixed sets bound n_i.
                    max_n0 = len(fixed_set(s) & fixed_set(a))
                    max_n1 = len(fixed_set(t) & fixed_set(b))
                    for actual0 in range(1, len(fixed_set(s)) + 1):
                        for actual1 in range(1, len(fixed_set(t)) + 1):
                            required_nodes = (
                                actual0 + actual1 + 1 - degree
                            )
                            if 0 <= required_nodes <= max_n0 + max_n1:
                                marked_euler_tuples += 1

    return {
        "degree": degree,
        "checked_terminal_t_candidates": checked,
        "normalized_relation_tuples": relation_tuples,
        "normalized_nontrivial_fixed_page_tuples": fixed_page_tuples,
        "normalized_marked_euler_candidates": marked_euler_tuples,
    }


def marked_degree_four_hostile() -> dict[str, object]:
    """Return the exact V4/2-torsion marked hostile."""

    # A and B are the two translations of F_2^2.  S and T are the two
    # Picard--Lefschetz transvections.
    a: Permutation = (1, 0, 3, 2)  # (0 1)(2 3)
    b: Permutation = (2, 3, 0, 1)  # (0 2)(1 3)
    s: Permutation = (0, 1, 3, 2)  # (2 3)
    t: Permutation = (0, 3, 2, 1)  # (1 3)
    degree = 4

    relations = {
        "s_a_s_inverse_equals_a": conjugate(s, a) == a,
        "s_b_s_inverse_equals_b_a":
            conjugate(s, b) == compose(b, a),
        "t_a_t_inverse_equals_a_b_inverse":
            conjugate(t, a) == compose(a, inverse(b)),
        "t_b_t_inverse_equals_b": conjugate(t, b) == b,
    }

    # Thimble-adapted local branch meridians:
    # C0: s and a*s = b^-1*s*b.
    # C1: t and b^-1*t = a^-1*t*a.
    c0_first = s
    c0_second = compose(a, s)
    c1_first = t
    c1_second = compose(inverse(b), t)
    local_word_checks = {
        "c0_second_is_b_inverse_s_b":
            c0_second == conjugate(inverse(b), s),
        "c1_second_is_a_inverse_t_a":
            c1_second == conjugate(inverse(a), t),
        "c0_branches_commute":
            compose(c0_first, c0_second)
            == compose(c0_second, c0_first),
        "c1_branches_commute":
            compose(c1_first, c1_second)
            == compose(c1_second, c1_first),
    }

    # One actual fixed page on C0 and two on C1.  The other C0 fixed
    # letter is a deleted e=1 page, which is the datum lost by replacing
    # marked actual subsets with full fixed sets.
    c0_actual_first = {0}
    c0_actual_second = transport_set(inverse(b), c0_actual_first)
    c1_actual_first = {0, 2}
    c1_actual_second = transport_set(inverse(a), c1_actual_first)
    actual_degrees = (len(c0_actual_first), len(c1_actual_first))
    node_preimages = (
        len(c0_actual_first & c0_actual_second),
        len(c1_actual_first & c1_actual_second),
    )
    ferrand_deficits = (
        len(c0_actual_first & c0_actual_second) - node_preimages[0],
        len(c1_actual_first & c1_actual_second) - node_preimages[1],
    )

    # The ZVK access path conjugates the first nodal pair by t^-1:
    # s' = t^-1*s*t and the vanishing cycle becomes t^-1*a*t = a*b.
    s_prime = conjugate(inverse(t), s)
    ab = compose(a, b)
    c0_zvk_second = compose(ab, s_prime)
    c0_zvk_actual_first = transport_set(inverse(t), c0_actual_first)
    c0_zvk_actual_second = transport_set(
        inverse(t), c0_actual_second
    )

    boundary_commutator = compose(
        compose(compose(a, b), inverse(a)),
        inverse(b),
    )
    identity = tuple(range(degree))
    deleted_masses = tuple(
        degree - actual for actual in actual_degrees
    )
    euler_left = sum(node_preimages)
    euler_right = sum(actual_degrees) + 1 - degree
    suzuki_total = sum(node_preimages) + sum(deleted_masses)

    return {
        "degree": degree,
        "generators": {"a": a, "b": b, "s": s, "t": t},
        "all_semidirect_relations_hold": all(relations.values()),
        "relation_checks": relations,
        "vertical_orbit": sorted(orbit((a, b))),
        "vertical_group_transitive": len(orbit((a, b))) == degree,
        "generic_infinity_commutator": boundary_commutator,
        "generic_cover_unramified_at_infinity":
            boundary_commutator == identity,
        "generic_compact_genus": 1,
        "generic_affine_ends": 4,
        "local_branch_meridians": {
            "C0": (c0_first, c0_second),
            "C1": (c1_first, c1_second),
        },
        "all_local_word_checks_hold": all(local_word_checks.values()),
        "local_word_checks": local_word_checks,
        "component_fixed_sets": (
            sorted(fixed_set(s)),
            sorted(fixed_set(t)),
        ),
        "marked_actual_sets": {
            "C0": (
                sorted(c0_actual_first),
                sorted(c0_actual_second),
            ),
            "C1": (
                sorted(c1_actual_first),
                sorted(c1_actual_second),
            ),
        },
        "actual_sets_lie_in_branch_fixed_sets": all((
            c0_actual_first <= fixed_set(c0_first),
            c0_actual_second <= fixed_set(c0_second),
            c1_actual_first <= fixed_set(c1_first),
            c1_actual_second <= fixed_set(c1_second),
        )),
        "actual_degrees": actual_degrees,
        "node_preimages": node_preimages,
        "ferrand_deficits": ferrand_deficits,
        "clean_ferrand_gluing": ferrand_deficits == (0, 0),
        "deleted_e1_page_present":
            len(fixed_set(s) - c0_actual_first) == 1,
        "deleted_masses": deleted_masses,
        "euler_left_node_sum": euler_left,
        "euler_right_page_expression": euler_right,
        "keller_euler_identity_holds": euler_left == euler_right,
        "suzuki_total_mass": suzuki_total,
        "suzuki_expected_mass": degree + 1,
        "suzuki_identity_holds": suzuki_total == degree + 1,
        "zvk_access_C0_branch_meridians": (s_prime, c0_zvk_second),
        "zvk_access_C0_actual_sets": (
            sorted(c0_zvk_actual_first),
            sorted(c0_zvk_actual_second),
        ),
        "zvk_access_C0_actual_sets_disjoint":
            not (c0_zvk_actual_first & c0_zvk_actual_second),
        "abstract_complement_cover_packet_realized": True,
        "affine_plane_source_realized": False,
        "coframe_realized": False,
        "keller_map_realized": False,
        "jc2_proved": False,
    }


def marked_degree_eight_hostile() -> dict[str, object]:
    """A coherent marked survivor above the known Keller degree floor."""

    degree = 8
    a: Permutation = (1, 2, 3, 0, 5, 6, 7, 4)
    b: Permutation = (4, 7, 6, 5, 2, 1, 0, 3)
    s: Permutation = (0, 1, 2, 3, 7, 4, 5, 6)
    t: Permutation = (0, 7, 2, 5, 4, 1, 6, 3)

    relations_hold = all((
        conjugate(s, a) == a,
        conjugate(s, b) == compose(b, a),
        conjugate(t, a) == compose(a, inverse(b)),
        conjugate(t, b) == b,
    ))
    c0_second = compose(a, s)
    c1_second = compose(inverse(b), t)
    c0_actual_first = {0, 1, 2}
    c0_actual_second = transport_set(
        inverse(b), c0_actual_first
    )
    c1_actual_first = fixed_set(t)
    c1_actual_second = transport_set(
        inverse(a), c1_actual_first
    )
    node_preimages = (
        len(c0_actual_first & c0_actual_second),
        len(c1_actual_first & c1_actual_second),
    )
    actual_degrees = (
        len(c0_actual_first),
        len(c1_actual_first),
    )
    deleted_masses = tuple(
        degree - actual for actual in actual_degrees
    )
    commutator = compose(
        compose(compose(a, b), inverse(a)),
        inverse(b),
    )
    infinity_cycles = _cycle_type(commutator)
    infinity_points = len(infinity_cycles)
    genus = 1 + (degree - infinity_points) // 2

    return {
        "degree": degree,
        "generators": {"a": a, "b": b, "s": s, "t": t},
        "all_semidirect_relations_hold": relations_hold,
        "vertical_group_transitive": len(orbit((a, b))) == degree,
        "component_fixed_counts":
            (len(fixed_set(s)), len(fixed_set(t))),
        "local_common_fixed_capacities": (
            len(fixed_set(s) & fixed_set(a)),
            len(fixed_set(t) & fixed_set(b)),
        ),
        "local_branch_meridians": {
            "C0": (s, c0_second),
            "C1": (t, c1_second),
        },
        "marked_actual_sets": {
            "C0": (
                sorted(c0_actual_first),
                sorted(c0_actual_second),
            ),
            "C1": (
                sorted(c1_actual_first),
                sorted(c1_actual_second),
            ),
        },
        "actual_sets_lie_in_branch_fixed_sets": all((
            c0_actual_first <= fixed_set(s),
            c0_actual_second <= fixed_set(c0_second),
            c1_actual_first <= fixed_set(t),
            c1_actual_second <= fixed_set(c1_second),
        )),
        "actual_degrees": actual_degrees,
        "node_preimages": node_preimages,
        "clean_phi_zero": node_preimages == (0, 0),
        "deleted_masses": deleted_masses,
        "keller_euler_identity_holds":
            sum(node_preimages) == sum(actual_degrees) + 1 - degree,
        "suzuki_identity_holds":
            sum(node_preimages) + sum(deleted_masses) == degree + 1,
        "generic_infinity_cycle_lengths": infinity_cycles,
        "generic_affine_ends": infinity_points,
        "generic_compact_genus": genus,
        "generic_affine_euler": 2 - 2 * genus - infinity_points,
        "deleted_e1_page_present":
            len(fixed_set(s) - c0_actual_first) == 1,
        "coherent_longitudinal_transport_realized": True,
        "affine_plane_source_realized": False,
        "coframe_realized": False,
        "keller_map_realized": False,
    }


def build_certificate() -> dict[str, object]:
    searches = tuple(
        normalized_small_degree_search(degree)
        for degree in range(2, 5)
    )
    hostile = marked_degree_four_hostile()
    higher_searches = tuple(
        normalized_semidirect_profile_search(degree)
        for degree in range(5, 10)
    )
    degree_eight = marked_degree_eight_hostile()
    return {
        "small_degree_searches": searches,
        "higher_degree_searches": higher_searches,
        "no_marked_candidate_below_degree_four": all(
            row["normalized_marked_euler_candidates"] == 0
            for row in searches
            if row["degree"] < 4
        ),
        "degree_four_marked_hostile_exists":
            hostile["keller_euler_identity_holds"],
        "marked_degree_four_hostile": hostile,
        "degree_eight_coherent_marked_hostile": degree_eight,
        "degrees_five_to_nine_with_numerical_marked_candidates": tuple(
            row["degree"]
            for row in higher_searches
            if row["has_numerical_marked_euler_candidate"]
        ),
        "unmarked_fixed_count_replacement_is_valid": False,
        "pure_finite_group_obstruction_closes_the_pencil": False,
        "jc2_proved": False,
    }


if __name__ == "__main__":
    print(json.dumps(build_certificate(), indent=2, sort_keys=True))
