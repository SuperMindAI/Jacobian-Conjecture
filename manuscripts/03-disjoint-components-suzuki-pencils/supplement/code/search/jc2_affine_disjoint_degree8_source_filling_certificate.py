#!/usr/bin/env python3
"""Source-filling obstruction for the marked degree-eight cubic packet.

The target complement has the exact presentation

    <a,b,s,t | s a s^-1=a, s b s^-1=b a,
                 t a t^-1=a b^-1, t b t^-1=b>.

For the coherent degree-eight permutation packet, the selected-sheet
subgroup is the fundamental group of the corresponding connected cover of
the target complement.  A genuine source ``A^2`` would be obtained by
filling the seven marked actual divisor lifts.  This certificate performs
the full index-eight Reidemeister--Schreier abelianization and exact Smith
reduction.  One free integral class remains, so this particular packet
cannot be an affine-plane source.

The calculation says nothing about unenumerated degrees or other marked
packets.  The Fermat-quartic row is only a curve/coframe no-go calibration;
it is not a Keller map.
"""

from __future__ import annotations

import json
from collections import Counter, deque
from functools import reduce
from functools import lru_cache
from itertools import combinations, permutations
from math import gcd

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ

from search.jc2_affine_disjoint_pencil_marked_group_certificate import (
    Permutation,
    _cycle_type,
    _cycle_type_representatives,
    _simultaneous_intertwiners,
    compose,
    conjugate,
    fixed_set,
    inverse,
    marked_degree_eight_hostile,
    normalized_semidirect_profile_search,
    normalized_small_degree_search,
    orbit,
    transport_set,
)


TARGET_RELATORS = ("saSA", "sbSAB", "taTbA", "tbTB")


def _primitive_integer_null_vector(matrix: sp.Matrix) -> list[int]:
    """Return the primitive generator when the rational nullity is one."""

    nullspace = matrix.nullspace()
    if len(nullspace) != 1:
        raise ValueError("the matrix must have rational nullity one")
    vector = nullspace[0]
    denominator = sp.ilcm(*[entry.q for entry in vector])
    integers = [int(entry * denominator) for entry in vector]
    content = reduce(gcd, (abs(entry) for entry in integers))
    integers = [entry // content for entry in integers]
    first_nonzero = next(entry for entry in integers if entry)
    if first_nonzero < 0:
        integers = [-entry for entry in integers]
    return integers


def _schreier_abelianization(
    positive_permutations: dict[str, Permutation],
    relators: tuple[str, ...],
    killed_fixed_lifts: tuple[tuple[str, int], ...],
    transported_fixed_lifts: tuple[tuple[str, int], ...],
    base: int = 0,
) -> dict[str, object]:
    """Exact cellular Reidemeister--Schreier/Smith calculation.

    The supplied permutations are a left action.  The Schreier graph uses
    its associated right coset action, namely ``i . g = rho(g)^-1(i)``.
    A pair ``(word, i)`` denotes the closed lift of ``word`` at sheet ``i``.
    """

    letters = "".join(positive_permutations)
    degree = len(next(iter(positive_permutations.values())))
    permutations: dict[str, Permutation] = {}
    for letter, value in positive_permutations.items():
        permutations[letter] = value
        permutations[letter.upper()] = inverse(value)

    def act(point: int, letter: str) -> int:
        return inverse(permutations[letter])[point]

    def endpoint(point: int, word: str) -> int:
        for letter in word:
            point = act(point, letter)
        return point

    all_relators_close = all(
        endpoint(point, relator) == point
        for relator in relators
        for point in range(degree)
    )
    if not all_relators_close:
        raise ValueError("a target relator does not close in the action")

    representatives: dict[int, tuple[str, ...]] = {base: ()}
    pending: deque[int] = deque([base])
    tree_edges: set[tuple[int, str]] = set()
    while pending:
        point = pending.popleft()
        for letter in letters + letters.upper():
            image = act(point, letter)
            if image in representatives:
                continue
            representatives[image] = representatives[point] + (letter,)
            pending.append(image)
            if letter.islower():
                tree_edges.add((point, letter))
            else:
                tree_edges.add((image, letter.lower()))
    if len(representatives) != degree:
        raise ValueError("the supplied cover is not connected")

    edge_id: dict[tuple[int, str], int | None] = {}
    generators: list[tuple[int, str, int]] = []
    for point in range(degree):
        for letter in letters:
            image = act(point, letter)
            if (point, letter) in tree_edges:
                edge_id[point, letter] = None
            else:
                edge_id[point, letter] = len(generators)
                generators.append((point, letter, image))

    def rewrite(point: int, word: str) -> list[int]:
        start = point
        output: list[int] = []
        for letter in word:
            if letter.islower():
                generator = edge_id[point, letter]
                if generator is not None:
                    output.append(generator + 1)
                point = act(point, letter)
            else:
                positive = letter.lower()
                image = act(point, letter)
                generator = edge_id[image, positive]
                if generator is not None:
                    output.append(-(generator + 1))
                point = image
        if point != start:
            raise ValueError(f"{word!r} is not closed at sheet {start}")
        return output

    def row(word: list[int]) -> list[int]:
        answer = [0] * len(generators)
        for entry in word:
            answer[abs(entry) - 1] += 1 if entry > 0 else -1
        return answer

    lifted_relators = [
        rewrite(point, relator)
        for relator in relators
        for point in range(degree)
    ]
    killed_words = [
        rewrite(point, word) for word, point in killed_fixed_lifts
    ]
    transported_words = [
        rewrite(point, word) for word, point in transported_fixed_lifts
    ]

    def matrix(words: list[list[int]]) -> sp.Matrix:
        return sp.Matrix([row(word) for word in words])

    def smith_data(words: list[list[int]]) -> tuple[int, list[int], list[int]]:
        relation_matrix = matrix(words)
        smith = smith_normal_form(relation_matrix, domain=ZZ)
        diagonal = [
            abs(int(smith[index, index]))
            for index in range(min(smith.shape))
            if smith[index, index]
        ]
        torsion = [entry for entry in diagonal if entry > 1]
        return relation_matrix.rank(), diagonal, torsion

    before_words = lifted_relators
    after_words = lifted_relators + killed_words
    rank_before, smith_before, torsion_before = smith_data(before_words)
    rank_after, smith_after, torsion_after = smith_data(after_words)
    after_matrix = matrix(after_words)
    nullity_after = len(generators) - rank_after
    character = (
        _primitive_integer_null_vector(after_matrix)
        if nullity_after == 1
        else None
    )

    def character_value(word: list[int]) -> int:
        if character is None:
            raise ValueError("there is no unique residual character")
        return sum(
            character[abs(entry) - 1] * (1 if entry > 0 else -1)
            for entry in word
        )

    transported_rank = matrix(after_words + transported_words).rank()
    return {
        "all_target_relators_close": all_relators_close,
        "cover_index": degree,
        "schreier_generators": len(generators),
        "schreier_generator_edges": generators,
        "schreier_tree_representatives": {
            point: "".join(word) for point, word in representatives.items()
        },
        "lifted_target_relators": len(lifted_relators),
        "rank_before_filling": rank_before,
        "free_rank_before_filling": len(generators) - rank_before,
        "smith_before_filling": smith_before,
        "torsion_before_filling": torsion_before,
        "rank_after_actual_filling": rank_after,
        "free_rank_after_actual_filling": len(generators) - rank_after,
        "smith_after_actual_filling": smith_after,
        "torsion_after_actual_filling": torsion_after,
        "residual_integral_character": character,
        "residual_integral_character_is_primitive":
            character is not None
            and reduce(gcd, (abs(entry) for entry in character)) == 1,
        "residual_character_kills_target_relators": all(
            character_value(word) == 0 for word in lifted_relators
        ) if character is not None else None,
        "residual_character_kills_actual_lifts": all(
            character_value(word) == 0 for word in killed_words
        ) if character is not None else None,
        "transported_branch_lifts_are_redundant_in_h1":
            transported_rank == rank_after,
        "transported_branch_character_values": [
            character_value(word) for word in transported_words
        ] if character is not None else None,
    }


def degree_eight_source_filling_profile() -> dict[str, object]:
    """Exclude the explicit coherent degree-eight marked packet."""

    packet = marked_degree_eight_hostile()
    generators = packet["generators"]
    actual_first = packet["marked_actual_sets"]
    actual_lifts = tuple(
        [("s", point) for point in actual_first["C0"][0]]
        + [("t", point) for point in actual_first["C1"][0]]
    )
    transported_lifts = tuple(
        [("as", point) for point in actual_first["C0"][1]]
        + [("Bt", point) for point in actual_first["C1"][1]]
    )
    fixed_lifts = {
        (letter, point)
        for letter in ("s", "t")
        for point in fixed_set(generators[letter])
    }
    deleted_fixed = sorted(fixed_lifts - set(actual_lifts))

    data = _schreier_abelianization(
        generators,
        TARGET_RELATORS,
        actual_lifts,
        transported_lifts,
    )
    free_rank = int(data["free_rank_after_actual_filling"])
    data.update({
        "actual_fixed_lifts": list(actual_lifts),
        "actual_degrees": packet["actual_degrees"],
        "deleted_fixed_lifts_not_filled": deleted_fixed,
        "all_actual_lifts_are_closed": True,
        "transported_branch_fixed_lifts": list(transported_lifts),
        "transported_branch_lifts_are_closed": True,
        "filled_abelianization": "Z" if free_rank == 1 else None,
        "affine_plane_source_possible": (
            free_rank == 0 and not data["torsion_after_actual_filling"]
        ),
        "degree_eight_marked_packet_excluded": (
            free_rank > 0 or bool(data["torsion_after_actual_filling"])
        ),
    })
    return data


def _normalized_relation_tuples(
    degree: int,
) -> tuple[tuple[Permutation, Permutation, Permutation, Permutation], ...]:
    """Enumerate the only degrees needing a source-filling refinement.

    The already-certified degree-two-to-nine profile search leaves marked
    Euler packets only in degrees four and eight.  For degree four a direct
    exhaustive loop is tiny.  For degree eight, simultaneous-intertwiner
    enumeration is exhaustive because a transitive source pair determines
    an intertwiner from the image of one sheet.
    """

    if degree not in (4, 8):
        raise ValueError("source-filling enumeration is needed at d=4 or d=8")
    all_permutations = tuple(permutations(range(degree)))
    answers = []

    if degree == 4:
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
                        if conjugate(t, a) != compose(a, inverse(b)):
                            continue
                        if conjugate(t, b) != b:
                            continue
                        if not fixed_set(s) or not fixed_set(t):
                            continue
                        answers.append((a, b, s, t))
        return tuple(answers)

    for a in _cycle_type_representatives(degree):
        a_type = _cycle_type(a)
        for b in all_permutations:
            b_inverse = inverse(b)
            b_a = compose(b, a)
            a_b_inverse = compose(a, b_inverse)
            if _cycle_type(b) != _cycle_type(b_a):
                continue
            if a_type != _cycle_type(a_b_inverse):
                continue
            if len(orbit((a, b))) != degree:
                continue
            s_rows = _simultaneous_intertwiners(a, b, a, b_a)
            t_rows = _simultaneous_intertwiners(
                a, b, a_b_inverse, b
            )
            for s in s_rows:
                if not fixed_set(s):
                    continue
                for t in t_rows:
                    if not fixed_set(t):
                        continue
                    answers.append((a, b, s, t))
    return tuple(answers)


def _nonempty_subsets(points: set[int]):
    ordered = sorted(points)
    for size in range(1, len(ordered) + 1):
        yield from combinations(ordered, size)


def _abelian_group_label(free_rank: int, torsion: tuple[int, ...]) -> str:
    factors = [f"Z/{entry}" for entry in torsion]
    if free_rank == 1:
        factors.append("Z")
    elif free_rank > 1:
        factors.append(f"Z^{free_rank}")
    return " + ".join(factors) if factors else "0"


@lru_cache(maxsize=2)
def normalized_source_filling_search(degree: int) -> dict[str, object]:
    """Exhaust every coherent Euler marking in degree four or eight.

    A first-branch actual subset is transported by ``b^-1`` or ``a^-1``
    to the second local branch.  If ``m_i`` is the resulting intersection
    size, Ferrand specialization permits node counts ``0 <= n_i <= m_i``.
    Hence a marking is retained exactly when the Euler-required total
    ``a_0+a_1+1-d`` lies between zero and ``m_0+m_1``.  Every retained
    actual lift is then filled in the selected-sheet subgroup.
    """

    relation_tuples = _normalized_relation_tuples(degree)
    identity = tuple(range(degree))
    profiles: Counter[str] = Counter()
    coherent_markings = 0
    clean_markings = 0
    h1_survivors = 0

    for a, b, s, t in relation_tuples:
        for actual_zero in _nonempty_subsets(fixed_set(s)):
            for actual_one in _nonempty_subsets(fixed_set(t)):
                # Each nonproper target component must lose at least one
                # sheet.  Identity base inertia is not silently excluded:
                # the exact PL relations themselves make it impossible in
                # a vertically transitive cover of degree > 1 (reported
                # below), but this strict inequality also records the
                # deleted-page requirement directly.
                if len(actual_zero) >= degree or len(actual_one) >= degree:
                    continue
                required_nodes = (
                    len(actual_zero) + len(actual_one) + 1 - degree
                )
                if required_nodes < 0:
                    continue
                transported_zero = transport_set(
                    inverse(b), set(actual_zero)
                )
                transported_one = transport_set(
                    inverse(a), set(actual_one)
                )
                node_capacity = (
                    len(set(actual_zero) & transported_zero)
                    + len(set(actual_one) & transported_one)
                )
                if required_nodes > node_capacity:
                    continue

                coherent_markings += 1
                clean_markings += required_nodes == node_capacity
                actual_lifts = tuple(
                    [("s", point) for point in actual_zero]
                    + [("t", point) for point in actual_one]
                )
                transported_lifts = tuple(
                    [("as", point) for point in sorted(transported_zero)]
                    + [("Bt", point) for point in sorted(transported_one)]
                )
                data = _schreier_abelianization(
                    {"a": a, "b": b, "s": s, "t": t},
                    TARGET_RELATORS,
                    actual_lifts,
                    transported_lifts,
                )
                free_rank = int(data["free_rank_after_actual_filling"])
                torsion = tuple(data["torsion_after_actual_filling"])
                profiles[_abelian_group_label(free_rank, torsion)] += 1
                if free_rank == 0 and not torsion:
                    h1_survivors += 1

    return {
        "degree": degree,
        "normalization": "a is a cycle-type representative",
        "normalized_relation_tuples": len(relation_tuples),
        "relation_tuples_with_identity_s": sum(
            s == identity for _, _, s, _ in relation_tuples
        ),
        "relation_tuples_with_identity_t": sum(
            t == identity for _, _, _, t in relation_tuples
        ),
        "coherent_euler_markings": coherent_markings,
        "clean_markings": clean_markings,
        "filled_h1_profiles": dict(sorted(profiles.items())),
        "source_filling_survivors": h1_survivors,
        "all_coherent_markings_excluded_by_h1":
            coherent_markings > 0 and h1_survivors == 0,
    }


@lru_cache(maxsize=1)
def degree_two_to_nine_source_filling_profile() -> dict[str, object]:
    """Compose the prior exhaustive profile search with the new filling test."""

    small = {
        degree: normalized_small_degree_search(degree)
        for degree in (2, 3)
    }
    higher = {
        degree: normalized_semidirect_profile_search(degree)
        for degree in (5, 6, 7, 9)
    }
    filling = {
        degree: normalized_source_filling_search(degree)
        for degree in (4, 8)
    }
    no_packet = {
        2: small[2]["normalized_marked_euler_candidates"] == 0,
        3: small[3]["normalized_marked_euler_candidates"] == 0,
        4: filling[4]["source_filling_survivors"] == 0,
        5: not higher[5]["has_numerical_marked_euler_candidate"],
        6: not higher[6]["has_numerical_marked_euler_candidate"],
        7: not higher[7]["has_numerical_marked_euler_candidate"],
        8: filling[8]["source_filling_survivors"] == 0,
        9: not higher[9]["has_numerical_marked_euler_candidate"],
    }
    return {
        "identity_inertia_scope": {
            "s_identity_implies_a_identity_from_sbs_inverse_equals_ba": True,
            "s_identity_then_implies_b_identity_from_tat_inverse_equals_ab_inverse": True,
            "t_identity_implies_b_identity_from_tat_inverse_equals_ab_inverse": True,
            "t_identity_then_implies_a_identity_from_sbs_inverse_equals_ba": True,
            "identity_s_or_t_contradicts_vertical_transitivity_for_d_gt_1": True,
        },
        "degree_rows": {
            2: "no marked Euler tuple",
            3: "no marked Euler tuple",
            4: filling[4],
            5: "no fixed-page relation tuple",
            6: "no fixed-page relation tuple",
            7: "no fixed-page relation tuple",
            8: filling[8],
            9: "fixed capacity is below the Euler requirement",
        },
        "no_source_packet_by_degree": no_packet,
        "all_degree_two_to_nine_packets_fail_source_filling":
            all(no_packet.values()),
        "degree_range_is_finite_only": True,
    }


def fermat_quartic_coframe_calibration() -> dict[str, object]:
    """Curve-level no-go for a bare genus/ends/canonical-form argument.

    For ``G=x^4+y^4``, a generic projective fibre is a smooth plane
    quartic.  In the chart ``Y=1``, with ``x=u/z`` and ``y=1/z``,

        dx/(4 y^3) = z (z du-u dz)/4.

    The fibre equation is ``u^4+1=t z^4``.  At each of the four simple
    roots of ``u^4+1``, one has ``u=u0+O(z^4)``, so the displayed form has
    a simple zero.  This exactly matches the curve-level profile of the
    degree-eight hostile, but supplies neither ``P,Q`` nor a Keller map.
    """

    degree = 4
    compact_genus = (degree - 1) * (degree - 2) // 2
    affine_ends = degree
    orders = (1,) * affine_ends
    canonical_degree = 2 * compact_genus - 2
    affine_euler = 2 - 2 * compact_genus - affine_ends
    return {
        "polynomial": "x^4+y^4",
        "degree": degree,
        "compact_genus": compact_genus,
        "affine_ends": affine_ends,
        "affine_euler": affine_euler,
        "gelfand_leray_form": "dx/(4*y^3)",
        "infinity_chart_form": "z*(z*du-u*dz)/4",
        "gelfand_leray_orders_at_infinity": orders,
        "canonical_degree": canonical_degree,
        "orders_sum_to_canonical_degree": sum(orders) == canonical_degree,
        "matches_degree_eight_packet_curve_profile": (
            compact_genus == 3
            and affine_ends == 4
            and affine_euler == -8
            and orders == (1, 1, 1, 1)
        ),
        "is_a_keller_pair_realization": False,
    }


def build_certificate() -> dict[str, object]:
    filling = degree_eight_source_filling_profile()
    quartic = fermat_quartic_coframe_calibration()
    finite_range = degree_two_to_nine_source_filling_profile()
    return {
        "degree_eight_source_filling": filling,
        "fermat_quartic_coframe_calibration": quartic,
        "degree_two_to_nine_source_filling": finite_range,
        "degree_eight_marked_packet_excluded_by_source_filling":
            filling["degree_eight_marked_packet_excluded"],
        "all_degree_two_to_nine_packets_fail_source_filling":
            finite_range["all_degree_two_to_nine_packets_fail_source_filling"],
        "bare_curve_coframe_profile_is_not_an_obstruction":
            quartic["matches_degree_eight_packet_curve_profile"],
        "all_possible_degrees_excluded": False,
        "nodal_cubic_support_excluded": False,
        "jc2_proved": False,
    }


if __name__ == "__main__":
    print(json.dumps(build_certificate(), indent=2, sort_keys=True))
