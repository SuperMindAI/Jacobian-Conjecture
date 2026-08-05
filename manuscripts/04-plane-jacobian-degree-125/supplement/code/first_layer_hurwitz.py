"""Exact Hurwitz-number certificate for the exhaustive first layer.

The three conjugacy classes in ``S_21`` have cycle types

``(2^10,1)``, ``(3^7)``, and ``(17,1^4)``.

Murnaghan--Nakayama characters and the Frobenius class-algebra formula give
five simultaneous-conjugacy orbits of branch-cycle triples.  All arithmetic
in this module is integral or rational.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import factorial


Partition = tuple[int, ...]

CYCLE_ZERO: Partition = (2,) * 10 + (1,)
CYCLE_INFINITY: Partition = (3,) * 7
CYCLE_THIRD: Partition = (17,) + (1,) * 4


@lru_cache(maxsize=None)
def partitions(total: int, largest: int | None = None) -> tuple[Partition, ...]:
    """Return the partitions of ``total`` in reverse lexicographic order."""

    if total == 0:
        return ((),)
    if total < 0:
        return ()
    largest = total if largest is None else min(total, largest)
    return tuple(
        (first,) + tail
        for first in range(largest, 0, -1)
        for tail in partitions(total - first, min(first, total - first))
    )


def conjugate(partition: Partition) -> Partition:
    """Return the transpose Young diagram."""

    if not partition:
        return ()
    return tuple(
        sum(row > column for row in partition)
        for column in range(partition[0])
    )


@lru_cache(maxsize=None)
def rim_hook_removals(
    partition: Partition, length: int
) -> tuple[tuple[Partition, int], ...]:
    """Enumerate border strips of fixed size and their MN signs."""

    target = sum(partition) - length
    if target < 0:
        return ()
    removals: list[tuple[Partition, int]] = []
    for remainder in partitions(target):
        if len(remainder) > len(partition) or any(
            remainder[index] > partition[index]
            for index in range(len(remainder))
        ):
            continue
        cells = {
            (row, column)
            for row, row_length in enumerate(partition)
            for column in range(row_length)
            if row >= len(remainder) or column >= remainder[row]
        }
        if len(cells) != length or not cells:
            continue

        seen = {next(iter(cells))}
        frontier = list(seen)
        while frontier:
            row, column = frontier.pop()
            for neighbour in (
                (row - 1, column),
                (row + 1, column),
                (row, column - 1),
                (row, column + 1),
            ):
                if neighbour in cells and neighbour not in seen:
                    seen.add(neighbour)
                    frontier.append(neighbour)
        if len(seen) != length:
            continue
        if any(
            {
                (row, column),
                (row + 1, column),
                (row, column + 1),
                (row + 1, column + 1),
            }
            <= cells
            for row, column in cells
        ):
            continue
        height = len({row for row, _ in cells})
        removals.append((remainder, (-1) ** (height - 1)))
    return tuple(removals)


@lru_cache(maxsize=None)
def character(partition: Partition, cycle_type: Partition) -> int:
    """Compute an irreducible symmetric-group character by MN recursion."""

    if not cycle_type:
        return int(not partition)
    return sum(
        sign * character(remainder, cycle_type[1:])
        for remainder, sign in rim_hook_removals(partition, cycle_type[0])
    )


def representation_dimension(partition: Partition) -> int:
    """Return the Specht-module dimension by the hook-length formula."""

    hook_product = 1
    for row, row_length in enumerate(partition):
        for column in range(row_length):
            below = sum(
                other_length > column
                for other_length in partition[row + 1 :]
            )
            hook_product *= row_length - column + below
    return factorial(sum(partition)) // hook_product


def class_centralizer_order(cycle_type: Partition) -> int:
    """Return ``z_mu=prod i^(m_i)m_i!`` for a cycle type ``mu``."""

    result = 1
    for length in set(cycle_type):
        multiplicity = cycle_type.count(length)
        result *= length**multiplicity * factorial(multiplicity)
    return result


@dataclass(frozen=True)
class HurwitzRow:
    partition: Partition
    chi_zero: int
    chi_infinity: int
    chi_third: int
    dimension: int
    contribution: Fraction
    transpose_multiplicity: int


@dataclass(frozen=True)
class HurwitzCertificate:
    rows: tuple[HurwitzRow, ...]
    character_sum: Fraction
    weighted_orbit_count: Fraction
    column_orthogonality: tuple[int, int, int]


def first_layer_hurwitz_certificate() -> HurwitzCertificate:
    """Return the complete exact character certificate for the passport."""

    all_partitions = partitions(21)
    nonzero: dict[Partition, HurwitzRow] = {}
    character_sum = Fraction(0)
    for partition in all_partitions:
        chi_zero = character(partition, CYCLE_ZERO)
        chi_infinity = character(partition, CYCLE_INFINITY)
        chi_third = character(partition, CYCLE_THIRD)
        if not chi_zero * chi_infinity * chi_third:
            continue
        dimension = representation_dimension(partition)
        contribution = Fraction(
            chi_zero * chi_infinity * chi_third,
            dimension,
        )
        character_sum += contribution
        transpose = conjugate(partition)
        representative = min(partition, transpose, key=lambda value: all_partitions.index(value))
        if representative != partition:
            continue
        nonzero[partition] = HurwitzRow(
            partition=partition,
            chi_zero=chi_zero,
            chi_infinity=chi_infinity,
            chi_third=chi_third,
            dimension=dimension,
            contribution=contribution,
            transpose_multiplicity=1 if transpose == partition else 2,
        )

    cycle_types = (CYCLE_ZERO, CYCLE_INFINITY, CYCLE_THIRD)
    orthogonality = tuple(
        sum(character(partition, cycle_type) ** 2 for partition in all_partitions)
        for cycle_type in cycle_types
    )
    expected_orthogonality = tuple(
        class_centralizer_order(cycle_type) for cycle_type in cycle_types
    )
    if orthogonality != expected_orthogonality:
        raise AssertionError("symmetric-group column orthogonality failed")
    for cycle_type in cycle_types:
        sign = (-1) ** (21 - len(cycle_type))
        if any(
            character(conjugate(partition), cycle_type)
            != sign * character(partition, cycle_type)
            for partition in all_partitions
        ):
            raise AssertionError("transpose/sign character symmetry failed")

    weighted = (
        Fraction(factorial(21), 1)
        * character_sum
        / class_centralizer_order(CYCLE_ZERO)
        / class_centralizer_order(CYCLE_INFINITY)
        / class_centralizer_order(CYCLE_THIRD)
    )
    return HurwitzCertificate(
        rows=tuple(nonzero.values()),
        character_sum=character_sum,
        weighted_orbit_count=weighted,
        column_orthogonality=orthogonality,
    )


if __name__ == "__main__":
    certificate = first_layer_hurwitz_certificate()
    print(f"partitions={len(partitions(21))}")
    print(f"nonzero_character_rows={sum(row.transpose_multiplicity for row in certificate.rows)}")
    print(f"character_sum={certificate.character_sum}")
    print(f"weighted_orbit_count={certificate.weighted_orbit_count}")
    print("column_orthogonality=" + ",".join(map(str, certificate.column_orthogonality)))
