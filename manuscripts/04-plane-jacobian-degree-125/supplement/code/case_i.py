"""Exact and modular layer propagation for the Case-I polygon.

The Case-I components can be written

``P=y**-2*sum(p_i(t)*y**i)`` and
``Q=y**-3*sum(q_j(t)*y**j)``.

At fixed ``m=i+j`` the Jacobian equation is linear in the new pair
``p_m,q_m``; all nonlinear terms involve already-computed lower layers.  This
module preserves exceptional parameter values by taking complete left kernels
over the coefficient field, rather than solving over a rational-function
field.  The modular_case_i_probe routine is retained for discovery and
regression; exact_case_i_probe regenerates the nine compatibility polynomials
directly over the quintic number field.  A modular contradiction is never
promoted to a characteristic-zero theorem: the terminal unit-ideal lift is
computed and checked separately over that number field.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from typing import Any

import sympy as sp
from sympy.polys.matrices import DomainMatrix


_PARAMETER_NAMES = ("u", "w", "r", "s", "v")
_PARAMETER_COUNT = len(_PARAMETER_NAMES)
_SparsePolynomial = dict[tuple[int, ...], Any]


@dataclass(frozen=True)
class CaseIModularStage:
    stage: int
    row_count: int
    column_count: int
    rank: int
    nullity: int
    new_condition_count: int
    maximum_condition_degree: int | None
    condition_term_count: int


@dataclass(frozen=True)
class CaseIModularProbe:
    prime: int
    a2_through_a7: tuple[int, ...]
    parameter_names: tuple[str, ...]
    parameter_symbols: tuple[sp.Symbol, ...]
    stages: tuple[CaseIModularStage, ...]
    conditions: tuple[sp.Poly, ...]


@dataclass(frozen=True)
class CaseIExactProbe:
    field: Any
    parameter_ring: Any
    parameter_names: tuple[str, ...]
    parameters: tuple[Any, ...]
    stages: tuple[CaseIModularStage, ...]
    conditions: tuple[Any, ...]


class _SparseArithmetic:
    def __init__(self, field: Any):
        self.field = field
        self.zero = field.zero
        self.one = field.one

    def clean(self, polynomial: _SparsePolynomial) -> _SparsePolynomial:
        return {
            monomial: coefficient
            for monomial, coefficient in polynomial.items()
            if coefficient != self.zero
        }

    def add(
        self, left: _SparsePolynomial, right: _SparsePolynomial
    ) -> _SparsePolynomial:
        result = dict(left)
        for monomial, coefficient in right.items():
            result[monomial] = result.get(monomial, self.zero) + coefficient
        return self.clean(result)

    def scale(self, scalar: Any, polynomial: _SparsePolynomial) -> _SparsePolynomial:
        if scalar == self.zero:
            return {}
        return self.clean(
            {
                monomial: scalar * coefficient
                for monomial, coefficient in polynomial.items()
            }
        )

    def multiply(
        self, left: _SparsePolynomial, right: _SparsePolynomial
    ) -> _SparsePolynomial:
        result: _SparsePolynomial = {}
        for left_monomial, left_coefficient in left.items():
            for right_monomial, right_coefficient in right.items():
                monomial = tuple(
                    left_degree + right_degree
                    for left_degree, right_degree in zip(
                        left_monomial, right_monomial
                    )
                )
                result[monomial] = (
                    result.get(monomial, self.zero)
                    + left_coefficient * right_coefficient
                )
        return self.clean(result)

    def constant(self, value: Any) -> _SparsePolynomial:
        return {} if value == self.zero else {(0,) * _PARAMETER_COUNT: value}

    def parameter(self, index: int, scalar: Any) -> _SparsePolynomial:
        exponents = [0] * _PARAMETER_COUNT
        exponents[index] = 1
        return {tuple(exponents): scalar}


def _domain_matrix(rows: list[list[Any]], field: Any) -> DomainMatrix:
    return DomainMatrix(rows, (len(rows), len(rows[0])), field)


def _rank_data(
    matrix: list[list[Any]], field: Any
) -> tuple[list[list[Any]], tuple[int, ...], tuple[int, ...]]:
    reduced, pivot_columns = _domain_matrix(matrix, field).rref()
    _, pivot_rows = _domain_matrix(matrix, field).transpose().rref()
    return reduced.to_list(), pivot_columns, pivot_rows


def _null_basis(matrix: list[list[Any]], field: Any) -> list[list[Any]]:
    rows, pivots, _ = _rank_data(matrix, field)
    column_count = len(matrix[0])
    free = [index for index in range(column_count) if index not in pivots]
    basis: list[list[Any]] = []
    for free_column in free:
        vector = [field.zero] * column_count
        vector[free_column] = field.one
        for row_index, pivot in enumerate(pivots):
            vector[pivot] = -rows[row_index][free_column]
        basis.append(vector)
    return basis


def _solve_square(
    matrix: list[list[Any]], rhs: list[Any], field: Any
) -> list[Any]:
    size = len(matrix)
    augmented = [row + [value] for row, value in zip(matrix, rhs)]
    reduced, pivots = _domain_matrix(augmented, field).rref()
    if len(pivots) != size or size in pivots:
        raise AssertionError("selected Case-I minor is not invertible")
    rows = reduced.to_list()
    solution = [field.zero] * size
    for row_index, pivot in enumerate(pivots):
        solution[pivot] = rows[row_index][size]
    return solution


def _solve_polynomial_rhs(
    matrix: list[list[Any]],
    rhs: list[_SparsePolynomial],
    field: Any,
) -> tuple[list[_SparsePolynomial], tuple[int, ...], tuple[int, ...]]:
    _, pivot_columns, pivot_rows = _rank_data(matrix, field)
    if len(pivot_columns) != len(pivot_rows):
        raise AssertionError("row and column ranks disagree")
    minor = [
        [matrix[row][column] for column in pivot_columns] for row in pivot_rows
    ]
    monomials = sorted(set().union(*(polynomial.keys() for polynomial in rhs)))
    solutions: list[_SparsePolynomial] = [{} for _ in matrix[0]]
    for monomial in monomials:
        coefficient_rhs = [rhs[row].get(monomial, field.zero) for row in pivot_rows]
        coefficient_solution = _solve_square(minor, coefficient_rhs, field)
        for column, coefficient in zip(pivot_columns, coefficient_solution):
            if coefficient != field.zero:
                solutions[column][monomial] = coefficient
    return solutions, pivot_columns, pivot_rows


def _P_support(stage: int) -> range:
    if stage in (0, 1):
        return range(1, 9)
    if stage == 2:
        return range(0, 9)
    if 3 <= stage <= 10:
        return range(0, 11 - stage)
    return range(0)


def _Q_support(stage: int) -> range:
    if stage in (0, 1):
        return range(2, 13)
    if stage == 2:
        return range(1, 13)
    if stage == 3:
        return range(0, 13)
    if 4 <= stage <= 15:
        return range(0, 16 - stage)
    return range(0)


def _constant_coefficient(
    polynomial: _SparsePolynomial, arithmetic: _SparseArithmetic
) -> Any:
    return polynomial.get((0,) * _PARAMETER_COUNT, arithmetic.zero)


def _known_stage_coefficient(
    stage: int,
    t_degree: int,
    P_layers: dict[int, list[_SparsePolynomial]],
    Q_layers: dict[int, list[_SparsePolynomial]],
    arithmetic: _SparseArithmetic,
) -> _SparsePolynomial:
    result: _SparsePolynomial = {}
    field = arithmetic.field
    for P_stage in range(1, stage):
        Q_stage = stage - P_stage
        if P_stage not in P_layers or Q_stage not in Q_layers:
            continue
        for P_degree, P_coefficient in enumerate(P_layers[P_stage]):
            if not P_coefficient:
                continue
            for Q_degree, Q_coefficient in enumerate(Q_layers[Q_stage]):
                if not Q_coefficient or P_degree + Q_degree - 1 != t_degree:
                    continue
                scalar = field.convert(
                    (2 - P_stage) * Q_degree
                    + (Q_stage - 3) * P_degree
                )
                result = arithmetic.add(
                    result,
                    arithmetic.scale(
                        scalar,
                        arithmetic.multiply(P_coefficient, Q_coefficient),
                    ),
                )
    return result


def _pure_stage_conditions(
    stage: int,
    P_layers: dict[int, list[_SparsePolynomial]],
    Q_layers: dict[int, list[_SparsePolynomial]],
    arithmetic: _SparseArithmetic,
) -> list[_SparsePolynomial]:
    return [
        coefficient
        for t_degree in range(25)
        if (
            coefficient := _known_stage_coefficient(
                stage, t_degree, P_layers, Q_layers, arithmetic
            )
        )
    ]


def _case_i_sparse_probe(
    field: Any,
    a: list[Any],
    max_stage: int,
) -> tuple[tuple[CaseIModularStage, ...], tuple[_SparsePolynomial, ...]]:
    arithmetic = _SparseArithmetic(field)
    b = [field.one]
    for degree in range(1, 11):
        known = sum(
            (1 + 2 * degree - 5 * index) * a[index] * b[degree - index]
            for index in range(1, min(degree, 7) + 1)
        )
        b.append(-known / field.convert(1 + 2 * degree))
    for degree in range(11, 18):
        residual = sum(
            (1 + 2 * degree - 5 * index)
            * a[index]
            * b[degree - index]
            for index in range(max(0, degree - 10), min(7, degree) + 1)
        )
        if residual != field.zero:
            raise ValueError("the supplied coefficients are not a first-layer branch")

    A = [{} for _ in range(9)]
    B = [{} for _ in range(13)]
    for degree in range(1, 9):
        A[degree] = arithmetic.constant(a[degree - 1])
    for degree in range(2, 13):
        B[degree] = arithmetic.constant(b[degree - 2])
    P_layers: dict[int, list[_SparsePolynomial]] = {0: A}
    Q_layers: dict[int, list[_SparsePolynomial]] = {0: B}

    parameter_slots = {1: (0,), 2: (1,), 3: (2, 3), 4: (4,)}
    stages: list[CaseIModularStage] = []
    conditions: list[_SparsePolynomial] = []

    for stage in range(1, min(max_stage, 15) + 1):
        P_degrees = list(_P_support(stage))
        Q_degrees = list(_Q_support(stage))
        fixed_P: dict[int, _SparsePolynomial] = {}
        fixed_Q: dict[int, _SparsePolynomial] = {}
        if stage == 1:
            fixed_P[8] = arithmetic.scale(field.convert(2), A[8])
            fixed_Q[12] = arithmetic.scale(field.convert(3), B[12])
        elif stage == 2:
            fixed_P[8] = A[8]
            fixed_Q[12] = arithmetic.scale(field.convert(3), B[12])
        elif stage == 3:
            fixed_Q[12] = B[12]

        unknown_P = [degree for degree in P_degrees if degree not in fixed_P]
        unknown_Q = [degree for degree in Q_degrees if degree not in fixed_Q]
        variables = [*(('P', degree) for degree in unknown_P),
                     *(('Q', degree) for degree in unknown_Q)]
        matrix: list[list[Any]] = []
        rhs: list[_SparsePolynomial] = []

        for t_degree in range(25):
            known = _known_stage_coefficient(
                stage, t_degree, P_layers, Q_layers, arithmetic
            )
            for P_degree, P_coefficient in fixed_P.items():
                for Q_degree, Q_coefficient in enumerate(Q_layers[0]):
                    if Q_coefficient and P_degree + Q_degree - 1 == t_degree:
                        scalar = field.convert(
                            (2 - stage) * Q_degree - 3 * P_degree
                        )
                        known = arithmetic.add(
                            known,
                            arithmetic.scale(
                                scalar,
                                arithmetic.multiply(P_coefficient, Q_coefficient),
                            ),
                        )
            for Q_degree, Q_coefficient in fixed_Q.items():
                for P_degree, P_coefficient in enumerate(P_layers[0]):
                    if P_coefficient and P_degree + Q_degree - 1 == t_degree:
                        scalar = field.convert(
                            2 * Q_degree + (stage - 3) * P_degree
                        )
                        known = arithmetic.add(
                            known,
                            arithmetic.scale(
                                scalar,
                                arithmetic.multiply(P_coefficient, Q_coefficient),
                            ),
                        )

            row: list[Any] = []
            for layer, degree in variables:
                coefficient = field.zero
                if layer == 'P':
                    for Q_degree, Q_coefficient in enumerate(Q_layers[0]):
                        if Q_coefficient and degree + Q_degree - 1 == t_degree:
                            coefficient += field.convert(
                                (2 - stage) * Q_degree - 3 * degree
                            ) * _constant_coefficient(Q_coefficient, arithmetic)
                else:
                    for P_degree, P_coefficient in enumerate(P_layers[0]):
                        if P_coefficient and P_degree + degree - 1 == t_degree:
                            coefficient += field.convert(
                                2 * degree + (stage - 3) * P_degree
                            ) * _constant_coefficient(P_coefficient, arithmetic)
                row.append(coefficient)
            if any(row) or known:
                matrix.append(row)
                rhs.append(arithmetic.scale(-field.one, known))

        solution, pivots, _ = _solve_polynomial_rhs(matrix, rhs, field)
        null_basis = _null_basis(matrix, field)
        new_conditions: list[_SparsePolynomial] = []
        left_kernel = _domain_matrix(matrix, field).transpose().nullspace(
            divide_last=True
        )
        for vector in left_kernel.to_list():
            condition: _SparsePolynomial = {}
            for coefficient, rhs_entry in zip(vector, rhs):
                condition = arithmetic.add(
                    condition, arithmetic.scale(coefficient, rhs_entry)
                )
            if condition:
                new_conditions.append(condition)
        conditions.extend(new_conditions)

        essential_directions: list[list[Any]] = []
        for vector in null_basis:
            nonzero = [
                index for index, coefficient in enumerate(vector)
                if coefficient != field.zero
            ]
            irrelevant = (
                stage == 2
                and len(nonzero) == 1
                and variables[nonzero[0]] == ('P', 0)
            ) or (
                stage == 3
                and len(nonzero) == 1
                and variables[nonzero[0]] == ('Q', 0)
            )
            if not irrelevant:
                essential_directions.append(vector)
        slots = parameter_slots.get(stage, ())
        if len(essential_directions) != len(slots):
            raise AssertionError("unexpected essential Case-I nullity")
        for vector, slot in zip(essential_directions, slots):
            for index, coefficient in enumerate(vector):
                if coefficient != field.zero:
                    solution[index] = arithmetic.add(
                        solution[index], arithmetic.parameter(slot, coefficient)
                    )

        P_layer = [{} for _ in range(max(P_degrees, default=-1) + 1)]
        Q_layer = [{} for _ in range(max(Q_degrees, default=-1) + 1)]
        for degree, coefficient in fixed_P.items():
            P_layer[degree] = coefficient
        for degree, coefficient in fixed_Q.items():
            Q_layer[degree] = coefficient
        for index, (layer, degree) in enumerate(variables):
            (P_layer if layer == 'P' else Q_layer)[degree] = solution[index]
        P_layers[stage] = P_layer
        Q_layers[stage] = Q_layer

        maximum_degree = max(
            (sum(monomial) for condition in new_conditions for monomial in condition),
            default=None,
        )
        stages.append(
            CaseIModularStage(
                stage=stage,
                row_count=len(matrix),
                column_count=len(variables),
                rank=len(pivots),
                nullity=len(variables) - len(pivots),
                new_condition_count=len(new_conditions),
                maximum_condition_degree=maximum_degree,
                condition_term_count=sum(map(len, new_conditions)),
            )
        )

    for stage in range(16, max_stage + 1):
        new_conditions = _pure_stage_conditions(
            stage, P_layers, Q_layers, arithmetic
        )
        conditions.extend(new_conditions)
        maximum_degree = max(
            (sum(monomial) for condition in new_conditions for monomial in condition),
            default=None,
        )
        stages.append(
            CaseIModularStage(
                stage=stage,
                row_count=len(new_conditions),
                column_count=0,
                rank=0,
                nullity=0,
                new_condition_count=len(new_conditions),
                maximum_condition_degree=maximum_degree,
                condition_term_count=sum(map(len, new_conditions)),
            )
        )

    return tuple(stages), tuple(conditions)


@lru_cache(maxsize=32)
def modular_case_i_probe(
    prime: int,
    a2_through_a7: tuple[int, ...],
    max_stage: int = 15,
) -> CaseIModularProbe:
    """Propagate a split first-layer branch through Case I modulo ``prime``."""

    if not sp.isprime(prime):
        raise ValueError("prime must be prime")
    if len(a2_through_a7) != 6:
        raise ValueError("expected a_2,...,a_7")
    if not 1 <= max_stage <= 25:
        raise ValueError("max_stage must lie between 1 and 25")

    field = sp.GF(prime)
    a = [field.one, field.one, *(field.convert(value) for value in a2_through_a7)]
    stages, conditions = _case_i_sparse_probe(field, a, max_stage)
    symbols = sp.symbols(" ".join(_PARAMETER_NAMES))
    sympy_conditions: list[sp.Poly] = []
    for condition in conditions:
        expression = sum(
            int(coefficient)
            * sp.prod(symbol**degree for symbol, degree in zip(symbols, monomial))
            for monomial, coefficient in condition.items()
        )
        sympy_conditions.append(
            sp.Poly(expression, *symbols, modulus=prime)
        )
    return CaseIModularProbe(
        prime=prime,
        a2_through_a7=tuple(a2_through_a7),
        parameter_names=_PARAMETER_NAMES,
        parameter_symbols=symbols,
        stages=tuple(stages),
        conditions=tuple(sympy_conditions),
    )


def _exact_case_i_probe_from_a(
    field: Any,
    a: list[Any],
    max_stage: int,
) -> CaseIExactProbe:
    """Build the exact probe from one already normalized first-layer point."""

    stages, sparse_conditions = _case_i_sparse_probe(field, a, max_stage)
    parameter_symbols = sp.symbols(" ".join(_PARAMETER_NAMES))
    parameter_ring = field.poly_ring(*parameter_symbols)
    conditions = tuple(
        parameter_ring.dtype(condition) for condition in sparse_conditions
    )
    return CaseIExactProbe(
        field=field,
        parameter_ring=parameter_ring,
        parameter_names=_PARAMETER_NAMES,
        parameters=parameter_ring.gens,
        stages=stages,
        conditions=conditions,
    )


def _exact_first_layer_field_and_a() -> tuple[Any, list[Any]]:
    """Return the quintic coefficient field and the archived first layer."""

    # Import lazily so the finite-field discovery probe stays lightweight.
    from first_layer import reduced_first_layer_certificate

    first_layer = reduced_first_layer_certificate()
    theta = first_layer.theta
    field = sp.QQ.alg_field_from_poly(
        sp.Poly(first_layer.minimal_polynomial, theta, domain=sp.QQ),
        alias="theta",
    )

    def convert(expression: sp.Expr) -> Any:
        return field.new(sp.Poly(expression, theta, domain=sp.QQ).rep)

    return field, [convert(coefficient) for coefficient in first_layer.a_coefficients]


@lru_cache(maxsize=8)
def exact_case_i_probe(max_stage: int = 7) -> CaseIExactProbe:
    """Propagate the ``a_1=1`` quintic first layer exactly over ``QQ(theta)``."""

    if not 1 <= max_stage <= 25:
        raise ValueError("max_stage must lie between 1 and 25")
    field, a = _exact_first_layer_field_and_a()
    return _exact_case_i_probe_from_a(field, a, max_stage)


@lru_cache(maxsize=8)
def exact_case_i_probe_height_reduced(max_stage: int = 7) -> CaseIExactProbe:
    """Propagate after the lossless scaling making ``a_6=a_7``.

    Starting from the archived ``a_1=1`` point, the source scaling
    ``t -> gamma*t`` with ``gamma=a_6/a_7`` sends ``a_i`` to
    ``a_i*gamma**i``.  Both ``a_6`` and ``a_7`` are nonzero, and this
    normalization sharply reduces coefficient heights without changing the
    Newton supports or the bracket equation.
    """

    if not 1 <= max_stage <= 25:
        raise ValueError("max_stage must lie between 1 and 25")
    field, a = _exact_first_layer_field_and_a()
    if a[6] == field.zero or a[7] == field.zero:
        raise AssertionError("the height-reducing first-layer scale vanished")
    gamma = a[6] / a[7]
    scaled_a = [coefficient * gamma**degree for degree, coefficient in enumerate(a)]
    if scaled_a[6] != scaled_a[7]:
        raise AssertionError("the height-reducing scale failed to equate a6 and a7")
    return _exact_case_i_probe_from_a(field, scaled_a, max_stage)
