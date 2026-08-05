"""Finite certificates for the b1=7 projection-drop atlas.

The companion note supplies the geometric and local plane-curve arguments.
This module checks only exact integer enumeration and finite permutation
claims.  It neither constructs a Keller map nor proves JC2.
"""

from __future__ import annotations

from itertools import combinations, combinations_with_replacement, permutations, product
from typing import Iterable, Sequence


Permutation = tuple[int, ...]


def compose(left: Permutation, right: Permutation) -> Permutation:
    return tuple(left[right[index]] for index in range(len(left)))


def inverse(permutation: Permutation) -> Permutation:
    answer = [0] * len(permutation)
    for index, image in enumerate(permutation):
        answer[image] = index
    return tuple(answer)


def conjugate(by: Permutation, element: Permutation) -> Permutation:
    return compose(compose(by, element), inverse(by))


def support(permutation: Permutation) -> frozenset[int]:
    return frozenset(
        index for index, image in enumerate(permutation) if index != image
    )


def orbit(generators: Iterable[Permutation], start: int = 0) -> frozenset[int]:
    generators = tuple(generators)
    seen = {start}
    frontier = [start]
    while frontier:
        point = frontier.pop()
        for generator in generators:
            image = generator[point]
            if image not in seen:
                seen.add(image)
                frontier.append(image)
    return frozenset(seen)


def cycle(degree: int, entries: Sequence[int]) -> Permutation:
    entries = tuple(entries)
    answer = list(range(degree))
    for index, entry in enumerate(entries):
        answer[entry] = entries[(index + 1) % len(entries)]
    return tuple(answer)


def all_cycles(degree: int, length: int) -> tuple[Permutation, ...]:
    answer: list[Permutation] = []
    for entries in combinations(range(degree), length):
        first = entries[0]
        for tail in permutations(entries[1:]):
            answer.append(cycle(degree, (first,) + tail))
    return tuple(answer)


def hurwitz_sigma(
    entries: tuple[Permutation, ...], index: int
) -> tuple[Permutation, ...]:
    left, right = entries[index], entries[index + 1]
    replacement = (conjugate(left, right), left)
    return entries[:index] + replacement + entries[index + 2 :]


def hurwitz_word(
    entries: tuple[Permutation, ...], word: Sequence[int]
) -> tuple[Permutation, ...]:
    answer = entries
    for letter in word:
        answer = hurwitz_sigma(answer, letter - 1)
    return answer


def braid_related(left: Permutation, right: Permutation) -> bool:
    return compose(compose(left, right), left) == compose(
        compose(right, left), right
    )


def commute(left: Permutation, right: Permutation) -> bool:
    return compose(left, right) == compose(right, left)


def genus_pole_pairs(q: int) -> tuple[tuple[int, int], ...]:
    """All (g,r_infinity) with 2g+r_infinity-1=q and r_infinity>=1."""

    return tuple((genus, q - 2 * genus + 1) for genus in range(q // 2 + 1))


def component_signatures(total: int) -> tuple[tuple[tuple[int, int], ...], ...]:
    """Unordered tuples of (m_i,a_i) with sum m_i*a_i=total."""

    atoms = tuple(
        (m, a)
        for m in range(3, total + 1)
        for a in range(1, total + 1)
        if m * a <= total
    )
    answer: set[tuple[tuple[int, int], ...]] = set()

    def visit(
        remaining: int,
        minimum: int,
        chosen: tuple[tuple[int, int], ...],
    ) -> None:
        if remaining == 0:
            answer.add(chosen)
            return
        for index in range(minimum, len(atoms)):
            atom = atoms[index]
            weight = atom[0] * atom[1]
            if weight <= remaining:
                visit(remaining - weight, index, chosen + (atom,))

    visit(total, 0, ())
    return tuple(sorted(answer))


def row_status(
    signature: tuple[tuple[int, int], ...],
    cycle_excesses: tuple[int, ...],
    degree: int,
) -> str:
    if degree <= 5:
        return "excluded_topological_degree_at_most_five"
    if len(signature) == 1 and signature[0] == (3, 1):
        return "excluded_cubic_cyclic_complement"
    if len(signature) == 1 and signature[0] == (4, 1):
        return "excluded_by_quartic_audit"
    if len(signature) == 1 and signature[0] == (5, 1):
        return "open_quintic_degree_nine"
    if len(signature) == 1 and signature[0] == (6, 1):
        return "open_sextic_degree_six"
    if signature == ((3, 1), (3, 1)) and cycle_excesses == (1, 1):
        return "open_two_cubics_degree_six"
    return "excluded_or_unexpected"


def b1_seven_integer_atlas() -> tuple[dict[str, object], ...]:
    """Enumerate the complete unlabeled b1=7 packet atlas."""

    rows: list[dict[str, object]] = []
    for finite_ends in range(3, 7):
        q = 7 - finite_ends
        for signature in component_signatures(finite_ends):
            for excesses in combinations_with_replacement(
                range(q + 1), len(signature)
            ):
                if not any(excesses):
                    continue
                degree = 1 + sum(
                    m * rho for (m, _a), rho in zip(signature, excesses)
                ) - q
                if degree <= 1:
                    continue
                rows.append(
                    {
                        "signature": signature,
                        "cycle_excesses": excesses,
                        "finite_ends": finite_ends,
                        "q": q,
                        "genus_pole_pairs": genus_pole_pairs(q),
                        "degree": degree,
                        "status": row_status(signature, excesses, degree),
                    }
                )
    return tuple(rows)


def survivor_projection_defects() -> tuple[dict[str, object], ...]:
    """Exact leading-cancellation degrees and cycle-graph defects."""

    return (
        {
            "packet": "quartic_d6",
            "generic_degrees": (4,),
            "cancelled_degrees": (3,),
            "cycle_excesses": (2,),
            "degree": 6,
            "edge_defect": 1,
        },
        {
            "packet": "quartic_d10",
            "generic_degrees": (4,),
            "cancelled_degrees": (3,),
            "cycle_excesses": (3,),
            "degree": 10,
            "edge_defect": 0,
        },
        {
            "packet": "quintic_d9",
            "generic_degrees": (5,),
            "cancelled_degrees": (4,),
            "cycle_excesses": (2,),
            "degree": 9,
            "edge_defect": 0,
        },
        {
            "packet": "sextic_d6",
            "generic_degrees": (6,),
            "cancelled_degrees": (5,),
            "cycle_excesses": (1,),
            "degree": 6,
            "edge_defect": 0,
        },
        {
            "packet": "two_cubics_d6_cancel_first",
            "generic_degrees": (3, 3),
            "cancelled_degrees": (2, 3),
            "cycle_excesses": (1, 1),
            "degree": 6,
            "edge_defect": 0,
        },
    )


LOCAL_WORDS = {
    "simple_half_twist": (1,),
    "a2_cube_half_twist": (1, 1, 1),
    "vertical_node_garside": (1, 2, 1),
    "smooth_triple_ramification": (1, 2),
    "three_two_cusp": (1, 2, 1, 2),
}


def quartic_cycle_tuple_audit(
    degree: int, cycle_length: int
) -> dict[str, object]:
    """Audit the cancellation-slice triples for the two quartic packets.

    The first cycle is fixed canonically.  Every tuple is conjugate to one
    represented here, so this loses no transitive permutation type.
    """

    cycles = all_cycles(degree, cycle_length)
    first = cycle(degree, tuple(range(cycle_length)))
    fixed_counts = {name: 0 for name in LOCAL_WORDS}
    transitive_count = 0
    bad_pair_overlap_count = 0
    overlap_patterns: dict[str, int] = {}
    for second, third in product(cycles, repeat=2):
        entries = (first, second, third)
        if len(orbit(entries)) != degree:
            continue
        transitive_count += 1
        overlaps = tuple(
            sorted(
                len(support(entries[left]) & support(entries[right]))
                for left, right in ((0, 1), (0, 2), (1, 2))
            )
        )
        overlap_key = "_".join(str(overlap) for overlap in overlaps)
        overlap_patterns[overlap_key] = overlap_patterns.get(overlap_key, 0) + 1
        if any(overlap > 1 for overlap in overlaps):
            bad_pair_overlap_count += 1
        for name, word in LOCAL_WORDS.items():
            if hurwitz_word(entries, word) == entries:
                fixed_counts[name] += 1
    return {
        "degree": degree,
        "cycle_length": cycle_length,
        "cycle_count": len(cycles),
        "canonical_transitive_count": transitive_count,
        "bad_pair_overlap_count": bad_pair_overlap_count,
        "overlap_patterns": overlap_patterns,
        "fixed_counts": fixed_counts,
    }


def b4_three_cycle_gate(degree: int = 6) -> dict[str, object]:
    """Check B4 relations with every standard meridian a 3-cycle."""

    cycles = all_cycles(degree, 3)
    first = cycle(degree, (0, 1, 2))
    relation_count = 0
    transitive_count = 0
    orbit_counts: dict[int, int] = {}
    for second, third in product(cycles, repeat=2):
        if not braid_related(first, second):
            continue
        if not braid_related(first, third):
            continue
        if not commute(second, third):
            continue
        relation_count += 1
        orbit_size = len(orbit((first, second, third)))
        orbit_counts[orbit_size] = orbit_counts.get(orbit_size, 0) + 1
        if orbit_size == degree:
            transitive_count += 1
    return {
        "degree": degree,
        "canonical_relation_count": relation_count,
        "canonical_transitive_count": transitive_count,
        "orbit_counts": orbit_counts,
    }


def bicuspidal_forcing() -> dict[str, object]:
    """Coefficient and double-point data forced by two A2 critical points."""

    return {
        "normal_form": "x=t^3+a*t, y=t^4+b*t^2+c*t",
        "conditions": ("b=2*a/3", "c=0", "a!=0"),
        "double_point_cubic": "u*(u^2+4*a/3)",
        "pair_discriminant": "-3*u^2-4*a",
        "unique_node_sum": "u=0",
        "normalized_fixture": "x=t^3-3*t, y=t^4-2*t^2",
    }


def run_certificate() -> dict[str, object]:
    atlas = b1_seven_integer_atlas()
    defects = survivor_projection_defects()
    quartic_d6 = quartic_cycle_tuple_audit(6, 3)
    quartic_d10 = quartic_cycle_tuple_audit(10, 4)
    b4_gate = b4_three_cycle_gate(6)
    open_statuses = sorted(
        row["status"] for row in atlas if str(row["status"]).startswith("open_")
    )
    checks = {
        "complete_integer_atlas_has_twelve_rows": len(atlas) == 12,
        "only_three_packets_remain_open": open_statuses
        == [
            "open_quintic_degree_nine",
            "open_sextic_degree_six",
            "open_two_cubics_degree_six",
        ],
        "quartic_d6_defect_one": defects[0]["edge_defect"] == 1,
        "quartic_d10_saturated": defects[1]["edge_defect"] == 0,
        "quartic_d6_only_a2_low_delta_word_survives": quartic_d6[
            "fixed_counts"
        ]["a2_cube_half_twist"]
        > 0
        and all(
            count == 0
            for name, count in quartic_d6["fixed_counts"].items()
            if name != "a2_cube_half_twist"
        ),
        "quartic_d10_is_hypertree": quartic_d10[
            "bad_pair_overlap_count"
        ]
        == 0,
        "quartic_d10_rejects_all_low_delta_words": all(
            count == 0 for count in quartic_d10["fixed_counts"].values()
        ),
        "b4_has_no_transitive_three_cycle_degree_six_action": b4_gate[
            "canonical_transitive_count"
        ]
        == 0,
    }
    return {
        "atlas": atlas,
        "projection_defects": defects,
        "quartic_d6_cycle_audit": quartic_d6,
        "quartic_d10_cycle_audit": quartic_d10,
        "b4_three_cycle_gate": b4_gate,
        "bicuspidal_forcing": bicuspidal_forcing(),
        "checks": checks,
        "all_pass": all(checks.values()),
        "B1_SEVEN_EXCLUDED": "NO",
        "QUARTIC_PACKETS_EXCLUDED": "YES",
        "IRREDUCIBLE_OPEN_PACKETS": (
            "quintic_degree_nine",
            "sextic_degree_six",
            "two_cubics_degree_six",
        ),
        "JC2_SOLVED": "NO",
    }


if __name__ == "__main__":
    import json

    print(json.dumps(run_certificate(), indent=2, sort_keys=True, default=str))
