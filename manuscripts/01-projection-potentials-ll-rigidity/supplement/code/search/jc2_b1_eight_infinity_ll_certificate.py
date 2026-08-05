"""Exact finite checks for the b1=8 infinity/LL closure.

The companion note proves the general adjacent-degree LL theorem and the
geometric exclusions.  This module has three deliberately finite jobs:

* enumerate the scalar/common-infinity b1=8 atlas without identifying
  inequivalent rho assignments on unequal components;
* isolate the eight rows of geometric degree greater than five;
* check that the two residual defect-one infinity braids fix no transitive
  cycle tuple in the required symmetric group.

It neither constructs a Keller map nor proves JC2.
"""

from __future__ import annotations

from functools import lru_cache
from itertools import combinations, permutations, product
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


def hurwitz_sigma(
    entries: tuple[Permutation, ...], index: int
) -> tuple[Permutation, ...]:
    left, right = entries[index], entries[index + 1]
    return (
        entries[:index]
        + (conjugate(left, right), left)
        + entries[index + 2 :]
    )


def hurwitz_word(
    entries: tuple[Permutation, ...], word: Sequence[int]
) -> tuple[Permutation, ...]:
    answer = entries
    for index in word:
        answer = hurwitz_sigma(answer, index)
    return answer


def component_signatures(total: int) -> tuple[tuple[tuple[int, int], ...], ...]:
    """Unordered multisets of (m_i,a_i) with sum m_i*a_i=total."""

    atoms = tuple(
        (degree, finite_degree)
        for degree in range(3, total + 1)
        for finite_degree in range(1, total + 1)
        if degree * finite_degree <= total
    )
    answer: set[tuple[tuple[int, int], ...]] = set()

    def visit(
        remaining: int,
        minimum_index: int,
        chosen: tuple[tuple[int, int], ...],
    ) -> None:
        if remaining == 0:
            answer.add(chosen)
            return
        for index in range(minimum_index, len(atoms)):
            atom = atoms[index]
            weight = atom[0] * atom[1]
            if weight <= remaining:
                visit(remaining - weight, index, chosen + (atom,))

    visit(total, 0, ())
    return tuple(sorted(answer))


def _canonical_rho_assignment(
    signature: tuple[tuple[int, int], ...], rhos: tuple[int, ...]
) -> bool:
    """Quotient only permutations of literally identical component atoms.

    Sorting all rhos independently of the signature is wrong once unequal
    component degrees occur.  This predicate retains both assignments on,
    for example, ((3,1),(4,1)).
    """

    return all(
        signature[index] != signature[index - 1]
        or rhos[index - 1] <= rhos[index]
        for index in range(1, len(signature))
    )


@lru_cache(maxsize=1)
def b1_eight_integer_atlas() -> tuple[dict[str, object], ...]:
    """Enumerate all scalar rows after the common-infinity budget.

    The enumeration deliberately does not use the additional actual-companion
    inequality L_i <= d-1.  Adding it removes three low-degree rows and none
    of the eight rows with d>5.
    """

    rows: list[dict[str, object]] = []
    b1 = 8
    for finite_end_mass in range(3, b1):
        q = b1 - finite_end_mass
        for signature in component_signatures(finite_end_mass):
            for rhos in product(range(q + 1), repeat=len(signature)):
                if not any(rhos) or sum(rhos) > q:
                    continue
                if not _canonical_rho_assignment(signature, rhos):
                    continue
                degree = 1 + sum(
                    component_degree * rho
                    for (component_degree, _a), rho in zip(signature, rhos)
                ) - q
                if degree <= 1:
                    continue
                rows.append(
                    {
                        "finite_end_mass": finite_end_mass,
                        "q": q,
                        "signature": signature,
                        "cycle_excesses": rhos,
                        "degree": degree,
                        "actual_companion_compatible": all(
                            a + rho <= degree - 1
                            for (_m, a), rho in zip(signature, rhos)
                        ),
                    }
                )
    return tuple(rows)


@lru_cache(maxsize=1)
def high_degree_rows() -> tuple[dict[str, object], ...]:
    rows: list[dict[str, object]] = []
    for row in b1_eight_integer_atlas():
        if int(row["degree"]) <= 5:
            continue
        signature = row["signature"]
        rhos = row["cycle_excesses"]
        assert isinstance(signature, tuple) and len(signature) == 1
        assert isinstance(rhos, tuple) and len(rhos) == 1
        component_degree = signature[0][0]
        rho = rhos[0]
        q = int(row["q"])
        possible_cancellation_degrees = tuple(
            cancelled_degree
            for cancelled_degree in range(1, component_degree)
            if q - (component_degree - cancelled_degree) * rho >= 0
        )
        enriched = dict(row)
        enriched["forced_cancellation_degrees"] = possible_cancellation_degrees
        if len(possible_cancellation_degrees) == 1:
            cancelled_degree = possible_cancellation_degrees[0]
            enriched["cancelled_q"] = q - (
                component_degree - cancelled_degree
            ) * rho
        rows.append(enriched)
    return tuple(rows)


@lru_cache(maxsize=None)
def infinity_fixed_profile(
    degree: int,
    cycle_length: int,
    tuple_length: int,
    mate_degree: int,
) -> dict[str, object]:
    """Count tuples fixed by (sigma_1...sigma_{n-1})^mate_degree.

    The first cycle is fixed canonically.  Every tuple is simultaneously
    conjugate to one represented here, so zero transitive canonical tuples
    is equivalent to zero transitive tuples globally.
    """

    cycles = all_cycles(degree, cycle_length)
    first = cycle(degree, tuple(range(cycle_length)))
    coxeter_word = tuple(
        index
        for _ in range(mate_degree)
        for index in range(tuple_length - 1)
    )
    fixed_count = 0
    transitive_fixed_count = 0
    orbit_histogram: dict[int, int] = {}
    for tail in product(cycles, repeat=tuple_length - 1):
        entries = (first,) + tail
        if hurwitz_word(entries, coxeter_word) != entries:
            continue
        fixed_count += 1
        orbit_size = len(orbit(entries))
        orbit_histogram[orbit_size] = orbit_histogram.get(orbit_size, 0) + 1
        if orbit_size == degree:
            transitive_fixed_count += 1
    return {
        "degree": degree,
        "cycle_length": cycle_length,
        "tuple_length": tuple_length,
        "mate_degree": mate_degree,
        "cycle_count": len(cycles),
        "canonical_fixed_count": fixed_count,
        "canonical_transitive_fixed_count": transitive_fixed_count,
        "orbit_histogram": dict(sorted(orbit_histogram.items())),
        "word": coxeter_word,
    }


def defect_one_profiles() -> tuple[dict[str, object], ...]:
    return (
        infinity_fixed_profile(9, 4, 3, 4),
        infinity_fixed_profile(8, 3, 4, 5),
    )


def run_certificate() -> dict[str, object]:
    rows = b1_eight_integer_atlas()
    high = high_degree_rows()
    defect = defect_one_profiles()
    expected_high = (
        (3, 4, 8, 1),
        (3, 5, 11, 0),
        (4, 3, 9, 1),
        (4, 4, 13, 0),
        (5, 2, 8, 1),
        (5, 3, 13, 0),
        (6, 2, 11, 0),
        (7, 1, 7, 0),
    )
    observed_high = tuple(
        (
            row["signature"][0][0],
            row["cycle_excesses"][0],
            row["degree"],
            row["cancelled_q"],
        )
        for row in high
    )
    return {
        "complete_scalar_row_count": len(rows),
        "actual_companion_row_count": sum(
            bool(row["actual_companion_compatible"]) for row in rows
        ),
        "high_degree_row_count": len(high),
        "high_degree_rows_match": observed_high == expected_high,
        "all_high_rows_are_single_component": all(
            len(row["signature"]) == 1 for row in high
        ),
        "all_high_rows_force_adjacent_cancellation": all(
            row["forced_cancellation_degrees"]
            == (row["signature"][0][0] - 1,)
            for row in high
        ),
        "defect_one_fixed_counts": tuple(
            row["canonical_fixed_count"] for row in defect
        ),
        "defect_one_transitive_fixed_counts": tuple(
            row["canonical_transitive_fixed_count"] for row in defect
        ),
        "claim_boundary": (
            "The exact enumeration has 20 scalar/common-infinity b1=8 "
            "rows, or 17 after the separately proved actual-companion "
            "inequality; both have the same eight rows of degree greater "
            "than five.  The two finite Hurwitz searches exclude only the "
            "stated defect-one infinity packets.  The companion proof also "
            "uses the all-degree adjacent simple-branch LL theorem, the "
            "cubic complement argument, and the published degree-at-most-"
            "five result.  No formal packet is promoted to a Keller map, "
            "and JC2 is not solved."
        ),
    }


if __name__ == "__main__":
    for key, value in run_certificate().items():
        print(f"{key.upper()}={value}")
