"""Characteristic-zero obstruction for the normalized Case-II layers.

This module continues :mod:`first_layer` after the first ODE has been
solved in the quintic field ``K = QQ(theta)``.  All subsequent operations are
exact field and polynomial-ring operations:

* solve E1 with one parameter ``u``;
* solve E2 with the irrelevant constant ``D_0`` set to zero and the remaining
  parameter named ``w``;
* take the left kernel of the E3 coefficient matrix, retaining all seven
  special-parameter compatibility conditions;
* eliminate ``w`` from the first three conditions and certify that the two
  resulting quartics in ``u`` are coprime by an explicit Bezout identity.

Thus this is not a generic-parameter calculation: parameter specializations
are retained throughout.  The certificate addresses the nondegenerate
``a_1=1`` chart of Case II only; it is not by itself a proof of JC2.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from typing import Any

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from first_layer import reduced_first_layer_certificate


@dataclass(frozen=True)
class ExactCaseIILayerCertificate:
    """Executable exact certificate for E1--E3 in the quintic field."""

    field: Any
    parameter_ring: Any
    univariate_ring: Any
    u: Any
    w: Any
    A_coefficients: tuple[Any, ...]
    B_coefficients: tuple[Any, ...]
    C_coefficients: tuple[Any, ...]
    D_coefficients: tuple[Any, ...]
    E_coefficients: tuple[Any, ...]
    F_coefficients: tuple[Any, ...]
    E1_residuals: tuple[Any, ...]
    E2_residuals: tuple[Any, ...]
    E3_compatibility_conditions: tuple[Any, ...]
    layer_ranks: tuple[int, int, int]
    h12: Any
    h13: Any
    bezout_s: Any
    bezout_t: Any
    bezout_gcd: Any


_ParamPolynomial = dict[tuple[int, int], Any]


def _domain_matrix(rows: list[list[Any]], field: Any) -> DomainMatrix:
    """Construct without re-coercing already canonical algebraic numbers."""

    return DomainMatrix(rows, (len(rows), len(rows[0])), field)


def _rref_solve(
    matrix: list[list[Any]], rhs: list[Any], field: Any
) -> tuple[list[Any], tuple[int, ...], tuple[int, ...]]:
    column_count = len(matrix[0])
    augmented = [row + [value] for row, value in zip(matrix, rhs)]
    reduced, pivots = _domain_matrix(augmented, field).rref()
    if column_count in pivots:
        raise ValueError("inconsistent exact layer system")

    rows = reduced.to_list()
    solution = [field.zero] * column_count
    for row_index, pivot in enumerate(pivots):
        if pivot < column_count:
            solution[pivot] = rows[row_index][column_count]
    free = tuple(index for index in range(column_count) if index not in pivots)
    return solution, free, pivots


def _null_basis(
    matrix: list[list[Any]], field: Any
) -> tuple[list[list[Any]], tuple[int, ...], tuple[int, ...]]:
    reduced, pivots = _domain_matrix(matrix, field).rref()
    rows = reduced.to_list()
    column_count = len(matrix[0])
    free = tuple(index for index in range(column_count) if index not in pivots)
    basis: list[list[Any]] = []
    for free_column in free:
        vector = [field.zero] * column_count
        vector[free_column] = field.one
        for row_index, pivot in enumerate(pivots):
            vector[pivot] = -rows[row_index][free_column]
        basis.append(vector)
    return basis, pivots, free


def _clean(polynomial: _ParamPolynomial, field: Any) -> _ParamPolynomial:
    return {
        monomial: coefficient
        for monomial, coefficient in polynomial.items()
        if coefficient != field.zero
    }


def _add(
    left: _ParamPolynomial, right: _ParamPolynomial, field: Any
) -> _ParamPolynomial:
    result = dict(left)
    for monomial, coefficient in right.items():
        result[monomial] = result.get(monomial, field.zero) + coefficient
    return _clean(result, field)


def _scale(
    scalar: Any, polynomial: _ParamPolynomial, field: Any
) -> _ParamPolynomial:
    if scalar == field.zero:
        return {}
    return _clean(
        {monomial: scalar * coefficient for monomial, coefficient in polynomial.items()},
        field,
    )


def _multiply(
    left: _ParamPolynomial, right: _ParamPolynomial, field: Any
) -> _ParamPolynomial:
    result: _ParamPolynomial = {}
    for (left_u, left_w), left_coefficient in left.items():
        for (right_u, right_w), right_coefficient in right.items():
            monomial = (left_u + right_u, left_w + right_w)
            result[monomial] = (
                result.get(monomial, field.zero)
                + left_coefficient * right_coefficient
            )
    return _clean(result, field)


def _constant(value: Any, field: Any) -> _ParamPolynomial:
    return {} if value == field.zero else {(0, 0): value}


def _solve_polynomial_rhs(
    matrix: list[list[Any]],
    rhs: list[_ParamPolynomial],
    field: Any,
) -> list[_ParamPolynomial]:
    monomials = sorted(set().union(*(polynomial.keys() for polynomial in rhs)))
    solutions: list[_ParamPolynomial] = [{} for _ in matrix[0]]
    for monomial in monomials:
        coefficient_rhs = [polynomial.get(monomial, field.zero) for polynomial in rhs]
        coefficient_solution, _, _ = _rref_solve(matrix, coefficient_rhs, field)
        for index, coefficient in enumerate(coefficient_solution):
            if coefficient != field.zero:
                solutions[index][monomial] = coefficient
    return solutions


def _first_layer_field() -> tuple[Any, list[Any], list[Any]]:
    certificate = reduced_first_layer_certificate()
    theta = certificate.theta
    field = sp.QQ.alg_field_from_poly(
        sp.Poly(certificate.minimal_polynomial, theta, domain=sp.QQ),
        alias="theta",
    )

    def convert(expression: sp.Expr) -> Any:
        # Every stored first-layer element is already the canonical polynomial
        # representative of degree < 5.  Constructing its ANP directly avoids
        # expensive algebraic-number root simplification.
        return field.new(sp.Poly(expression, theta, domain=sp.QQ).rep)

    A = [field.zero] * 9
    B = [field.zero] * 13
    for degree in range(1, 9):
        A[degree] = convert(certificate.a_coefficients[degree - 1])
    for degree in range(2, 13):
        B[degree] = convert(certificate.b_coefficients[degree - 2])
    return field, A, B


def _solve_E1(
    field: Any, A: list[Any], B: list[Any]
) -> tuple[list[_ParamPolynomial], list[_ParamPolynomial], int, tuple[Any, ...]]:
    variables = [*(('C', degree) for degree in range(1, 8)),
                 *(('E', degree) for degree in range(2, 12))]
    matrix: list[list[Any]] = []
    rhs: list[Any] = []

    for t_degree in range(20):
        row: list[Any] = []
        for layer, degree in variables:
            coefficient = field.zero
            if layer == 'C':
                for B_degree in range(2, 13):
                    if degree + B_degree - 1 == t_degree:
                        coefficient += (B_degree - 3 * degree) * B[B_degree]
            else:
                for A_degree in range(1, 9):
                    if A_degree + degree - 1 == t_degree:
                        coefficient += 2 * (degree - A_degree) * A[A_degree]
            row.append(coefficient)

        fixed = field.zero
        for B_degree in range(2, 13):
            if 8 + B_degree - 1 == t_degree:
                fixed += (B_degree - 24) * (2 * A[8]) * B[B_degree]
        for A_degree in range(1, 9):
            if A_degree + 12 - 1 == t_degree:
                fixed += 2 * (12 - A_degree) * A[A_degree] * (3 * B[12])
        if any(row) or fixed != field.zero:
            matrix.append(row)
            rhs.append(-fixed)

    particular, free, pivots = _rref_solve(matrix, rhs, field)
    null_basis, _, _ = _null_basis(matrix, field)
    if len(free) != 1 or len(null_basis) != 1:
        raise AssertionError("E1 must have exactly one free parameter")

    C: list[_ParamPolynomial] = [{} for _ in range(9)]
    E: list[_ParamPolynomial] = [{} for _ in range(13)]
    C[8] = _constant(2 * A[8], field)
    E[12] = _constant(3 * B[12], field)
    direction = null_basis[0]
    for index, (layer, degree) in enumerate(variables):
        value = _constant(particular[index], field)
        if direction[index] != field.zero:
            value = _add(value, {(1, 0): direction[index]}, field)
        (C if layer == 'C' else E)[degree] = value

    residuals: list[_ParamPolynomial] = []
    for t_degree in range(20):
        residual: _ParamPolynomial = {}
        for A_degree in range(1, 9):
            for B_degree in range(2, 13):
                if A_degree + B_degree - 1 != t_degree:
                    continue
                residual = _add(
                    residual,
                    _scale(
                        2 * (B_degree - A_degree) * A[A_degree],
                        E[B_degree],
                        field,
                    ),
                    field,
                )
                residual = _add(
                    residual,
                    _scale(
                        (B_degree - 3 * A_degree) * B[B_degree],
                        C[A_degree],
                        field,
                    ),
                    field,
                )
        residuals.append(residual)
    return C, E, len(pivots), tuple(residuals)


def _solve_E2(
    field: Any,
    A: list[Any],
    B: list[Any],
    C: list[_ParamPolynomial],
    E: list[_ParamPolynomial],
) -> tuple[list[_ParamPolynomial], list[_ParamPolynomial], int, tuple[Any, ...]]:
    variables = [*(('D', degree) for degree in range(8)),
                 *(('F', degree) for degree in range(1, 12))]
    matrix: list[list[Any]] = []
    rhs: list[_ParamPolynomial] = []

    for t_degree in range(20):
        row: list[Any] = []
        for layer, degree in variables:
            coefficient = field.zero
            if layer == 'D':
                for B_degree in range(2, 13):
                    if degree + B_degree - 1 == t_degree:
                        coefficient += -3 * degree * B[B_degree]
            else:
                for A_degree in range(1, 9):
                    if A_degree + degree - 1 == t_degree:
                        coefficient += (2 * degree - A_degree) * A[A_degree]
            row.append(coefficient)

        fixed: _ParamPolynomial = {}
        for B_degree in range(2, 13):
            if 8 + B_degree - 1 == t_degree:
                fixed = _add(
                    fixed, _constant(-24 * A[8] * B[B_degree], field), field
                )
        for A_degree in range(1, 9):
            if A_degree + 12 - 1 == t_degree:
                fixed = _add(
                    fixed,
                    _constant(
                        (24 - A_degree) * A[A_degree] * (3 * B[12]), field
                    ),
                    field,
                )
        for C_degree in range(1, 9):
            for E_degree in range(2, 13):
                if C_degree + E_degree - 1 == t_degree:
                    fixed = _add(
                        fixed,
                        _scale(
                            E_degree - 2 * C_degree,
                            _multiply(C[C_degree], E[E_degree], field),
                            field,
                        ),
                        field,
                    )
        if any(row) or fixed:
            matrix.append(row)
            rhs.append(_scale(-field.one, fixed, field))

    null_basis, pivots, free = _null_basis(matrix, field)
    particular = _solve_polynomial_rhs(matrix, rhs, field)
    if len(free) != 2 or variables[free[0]] != ('D', 0):
        raise AssertionError("E2 must have only D_0 and one essential parameter")
    essential_direction = next(
        vector
        for vector in null_basis
        if any(vector[index] != field.zero for index in range(1, len(vector)))
    )

    D: list[_ParamPolynomial] = [{} for _ in range(9)]
    F: list[_ParamPolynomial] = [{} for _ in range(13)]
    D[8] = _constant(A[8], field)
    F[12] = _constant(3 * B[12], field)
    for index, (layer, degree) in enumerate(variables):
        value = particular[index]
        if essential_direction[index] != field.zero:
            value = _add(value, {(0, 1): essential_direction[index]}, field)
        (D if layer == 'D' else F)[degree] = value

    residuals: list[_ParamPolynomial] = []
    for t_degree in range(20):
        residual: _ParamPolynomial = {}
        for A_degree in range(1, 9):
            for F_degree in range(1, 13):
                if A_degree + F_degree - 1 == t_degree:
                    residual = _add(
                        residual,
                        _scale(
                            (2 * F_degree - A_degree) * A[A_degree],
                            F[F_degree],
                            field,
                        ),
                        field,
                    )
            for E_degree in range(2, 13):
                if A_degree + E_degree - 1 != t_degree:
                    continue
                residual = _add(
                    residual,
                    _scale(
                        E_degree - 2 * A_degree,
                        _multiply(C[A_degree], E[E_degree], field),
                        field,
                    ),
                    field,
                )
                residual = _add(
                    residual,
                    _scale(-3 * A_degree * B[E_degree], D[A_degree], field),
                    field,
                )
        residuals.append(residual)
    return D, F, len(pivots), tuple(residuals)


def _E3_compatibility_conditions(
    field: Any,
    A: list[Any],
    B: list[Any],
    C: list[_ParamPolynomial],
    D: list[_ParamPolynomial],
    E: list[_ParamPolynomial],
    F: list[_ParamPolynomial],
) -> tuple[list[_ParamPolynomial], int]:
    matrix: list[list[Any]] = []
    rhs: list[_ParamPolynomial] = []
    for t_degree in range(20):
        row: list[Any] = []
        for G_degree in range(1, 12):
            coefficient = field.zero
            for A_degree in range(1, 9):
                if A_degree + G_degree - 1 == t_degree:
                    coefficient += 2 * G_degree * A[A_degree]
            row.append(coefficient)

        fixed: _ParamPolynomial = {}
        for A_degree in range(1, 9):
            if A_degree + 12 - 1 == t_degree:
                fixed = _add(
                    fixed, _constant(24 * A[A_degree] * B[12], field), field
                )
            for F_degree in range(1, 13):
                if A_degree + F_degree - 1 == t_degree:
                    fixed = _add(
                        fixed,
                        _scale(
                            F_degree - A_degree,
                            _multiply(C[A_degree], F[F_degree], field),
                            field,
                        ),
                        field,
                    )
            for E_degree in range(2, 13):
                if A_degree + E_degree - 1 == t_degree:
                    fixed = _add(
                        fixed,
                        _scale(
                            -2 * A_degree,
                            _multiply(D[A_degree], E[E_degree], field),
                            field,
                        ),
                        field,
                    )
        if any(row) or fixed:
            matrix.append(row)
            rhs.append(_scale(-field.one, fixed, field))

    coefficient_matrix = _domain_matrix(matrix, field)
    _, pivots = coefficient_matrix.rref()
    left_kernel = coefficient_matrix.transpose().nullspace(divide_last=True)
    conditions: list[_ParamPolynomial] = []
    for vector in left_kernel.to_list():
        condition: _ParamPolynomial = {}
        for coefficient, rhs_entry in zip(vector, rhs):
            condition = _add(
                condition, _scale(coefficient, rhs_entry, field), field
            )
        if condition:
            conditions.append(condition)
    return conditions, len(pivots)


def _split_w(
    polynomial: _ParamPolynomial,
) -> tuple[dict[int, Any], dict[int, Any]]:
    if any(w_degree > 1 for _, w_degree in polynomial):
        raise AssertionError("E3 condition unexpectedly nonlinear in w")
    w_coefficient = {
        u_degree: coefficient
        for (u_degree, w_degree), coefficient in polynomial.items()
        if w_degree == 1
    }
    constant = {
        u_degree: coefficient
        for (u_degree, w_degree), coefficient in polynomial.items()
        if w_degree == 0
    }
    return w_coefficient, constant


def _univariate_multiply(
    left: dict[int, Any], right: dict[int, Any], field: Any
) -> dict[int, Any]:
    result: dict[int, Any] = {}
    for left_degree, left_coefficient in left.items():
        for right_degree, right_coefficient in right.items():
            degree = left_degree + right_degree
            result[degree] = (
                result.get(degree, field.zero)
                + left_coefficient * right_coefficient
            )
    return {degree: value for degree, value in result.items() if value != field.zero}


def _compatibility_determinant(
    left: _ParamPolynomial, right: _ParamPolynomial, field: Any
) -> dict[int, Any]:
    left_w, left_constant = _split_w(left)
    right_w, right_constant = _split_w(right)
    positive = _univariate_multiply(left_w, right_constant, field)
    negative = _univariate_multiply(right_w, left_constant, field)
    result = dict(positive)
    for degree, coefficient in negative.items():
        result[degree] = result.get(degree, field.zero) - coefficient
    return {degree: value for degree, value in result.items() if value != field.zero}


@lru_cache(maxsize=1)
def exact_case_ii_layer_certificate() -> ExactCaseIILayerCertificate:
    """Compute and return the exact E1--E3 incompatibility certificate."""

    field, A, B = _first_layer_field()
    C, E, rank_E1, E1_residual_dicts = _solve_E1(field, A, B)
    D, F, rank_E2, E2_residual_dicts = _solve_E2(field, A, B, C, E)
    conditions, rank_E3 = _E3_compatibility_conditions(
        field, A, B, C, D, E, F
    )
    if len(conditions) != 7:
        raise AssertionError("E3 must leave exactly seven nonzero conditions")

    u_symbol, w_symbol = sp.symbols("u w")
    parameter_ring = field.poly_ring(u_symbol, w_symbol)
    u, w = parameter_ring.gens
    to_parameter_ring = parameter_ring.dtype

    univariate_ring = field.poly_ring(u_symbol)
    h12_dict = _compatibility_determinant(conditions[0], conditions[1], field)
    h13_dict = _compatibility_determinant(conditions[0], conditions[2], field)
    h12 = univariate_ring.dtype(
        {(degree,): coefficient for degree, coefficient in h12_dict.items()}
    )
    h13 = univariate_ring.dtype(
        {(degree,): coefficient for degree, coefficient in h13_dict.items()}
    )
    bezout_s, bezout_t, bezout_gcd = h12.gcdex(h13)
    if bezout_gcd.degree() != 0:
        raise AssertionError("the E3 determinant polynomials are not coprime")
    if bezout_gcd != univariate_ring.one:
        constant = bezout_gcd[(0,)]
        inverse = field.one / constant
        bezout_s *= inverse
        bezout_t *= inverse
        bezout_gcd *= inverse

    constants = lambda coefficients: tuple(
        to_parameter_ring(_constant(coefficient, field)) for coefficient in coefficients
    )
    parameters = lambda coefficients: tuple(
        to_parameter_ring(coefficient) for coefficient in coefficients
    )
    return ExactCaseIILayerCertificate(
        field=field,
        parameter_ring=parameter_ring,
        univariate_ring=univariate_ring,
        u=u,
        w=w,
        A_coefficients=constants(A),
        B_coefficients=constants(B),
        C_coefficients=parameters(C),
        D_coefficients=parameters(D),
        E_coefficients=parameters(E),
        F_coefficients=parameters(F),
        E1_residuals=parameters(E1_residual_dicts),
        E2_residuals=parameters(E2_residual_dicts),
        E3_compatibility_conditions=parameters(conditions),
        layer_ranks=(rank_E1, rank_E2, rank_E3),
        h12=h12,
        h13=h13,
        bezout_s=bezout_s,
        bezout_t=bezout_t,
        bezout_gcd=bezout_gcd,
    )
