"""Generate the self-checking characteristic-zero Case-I lift program."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import hashlib
import math
from pathlib import Path

import sympy as sp

from case_i import (
    CaseIExactProbe,
    exact_case_i_probe,
    exact_case_i_probe_height_reduced,
)


@dataclass(frozen=True)
class CaseITwoChartInput:
    """Exact data used by the two-chart characteristic-zero certificate."""

    square_coefficient: object
    linear_factor: object
    alpha: object
    row_coefficients: tuple[object, object]
    hyperplane_conditions: tuple[object, ...]
    v_coefficients: tuple[object, ...]
    v_constants: tuple[object, ...]
    closed_conditions: tuple[object, ...]
    a1_leading_coefficient: object
    a1_root: object
    resultants: tuple[object, ...]
    resultant_row_coefficients: tuple[object, object]
    open_conditions: tuple[object, ...]
    translated_open_conditions: tuple[object, ...]


def _number_field_coefficient(coefficient: object) -> str:
    values = coefficient.to_list()
    highest_power = len(values) - 1
    terms: list[str] = []
    for index, value in enumerate(values):
        if not value:
            continue
        power = highest_power - index
        term = f"({value})"
        if power:
            term += "*theta"
            if power != 1:
                term += f"^{power}"
        terms.append(term)
    return "(" + "+".join(terms) + ")" if terms else "(0)"


def _parameter_polynomial(polynomial: object, names: tuple[str, ...]) -> str:
    terms: list[str] = []
    for monomial, coefficient in sorted(polynomial.items(), reverse=True):
        term = _number_field_coefficient(coefficient)
        for name, power in zip(names, monomial):
            if power:
                term += f"*{name}" + (f"^{power}" if power != 1 else "")
        terms.append(term)
    return "+".join(terms) if terms else "0"


def _polynomial_height_score(polynomial: object) -> tuple[int, int]:
    """Return a deterministic bit-height/serialized-size proxy."""

    rationals = [
        value
        for coefficient in polynomial.coeffs()
        for value in coefficient.to_list()
        if value
    ]
    maximum_bits = max(
        max(
            abs(int(value.numerator)).bit_length(),
            int(value.denominator).bit_length(),
        )
        for value in rationals
    )
    serialized_digits = sum(
        len(str(abs(int(value.numerator)))) + len(str(int(value.denominator)))
        for value in rationals
    )
    return maximum_bits, serialized_digits


def _height_normalize_with_divisor(polynomial: object) -> tuple[object, object]:
    """Return the smallest-height scalar multiple and its exact divisor.

    The returned pair ``(normalized, divisor)`` satisfies
    ``normalized = polynomial / divisor``.  Recording the divisor makes the
    otherwise harmless generator rescaling independently auditable.
    """

    candidates = (
        (polynomial / coefficient, coefficient)
        for coefficient in polynomial.coeffs()
    )
    return min(candidates, key=lambda item: _polynomial_height_score(item[0]))


def _height_normalize(polynomial: object) -> object:
    """Scale by the coefficient giving the smallest exact height proxy."""

    return _height_normalize_with_divisor(polynomial)[0]


def _sparse_polynomial_block(
    label: str,
    polynomial: object,
    names: tuple[str, ...],
) -> list[str]:
    """Serialize one exact polynomial as a surveyable sparse coefficient table."""

    lines = [
        f"{label}: degree={polynomial.degree()} terms={len(polynomial.terms())}",
        "variables=" + ",".join(names),
    ]
    for monomial, coefficient in sorted(polynomial.terms(), reverse=True):
        exponent = ",".join(str(value) for value in monomial)
        lines.append(f"  ({exponent}) : {_number_field_coefficient(coefficient)}")
    return lines


def _cancel_proportional_top_degree(left: object, right: object) -> tuple[object, object]:
    """Cancel a top homogeneous part known to be proportional."""

    degree = right.degree()
    left_top = {
        monomial: coefficient
        for monomial, coefficient in left.terms()
        if sum(monomial) == degree
    }
    right_top = {
        monomial: coefficient
        for monomial, coefficient in right.terms()
        if sum(monomial) == degree
    }
    common = set(left_top) & set(right_top)
    if not common:
        raise AssertionError("top homogeneous parts have disjoint support")
    monomial = next(iter(common))
    ratio = left_top[monomial] / right_top[monomial]
    if any(
        left_top.get(term, 0) != ratio * right_top.get(term, 0)
        for term in set(left_top) | set(right_top)
    ):
        raise AssertionError("top homogeneous parts are not proportional")
    return left - ratio * right, ratio


def _substitute(polynomial: object, index: int, replacement: object) -> object:
    """Substitute in a sparse polynomial without changing its ambient ring."""

    coefficients: list[object] = []
    derivative = polynomial
    for power in range(polynomial.degree(index) + 1):
        coefficients.append(derivative.evaluate(index, 0) / math.factorial(power))
        derivative = derivative.diff(index)
    if callable(replacement):
        replacement = replacement(coefficients[0].ring)
    return sum(
        (
            coefficient * replacement**power
            for power, coefficient in enumerate(coefficients)
        ),
        coefficients[0].ring.zero,
    )


def _translate_first_variable(polynomial: object, constant: object) -> object:
    """Replace the first variable by itself plus a field constant."""

    first, *others = polynomial.ring.gens
    translated_first = first + constant
    return sum(
        (
            coefficient
            * translated_first ** monomial[0]
            * math.prod(
                variable**power
                for variable, power in zip(others, monomial[1:])
            )
            for monomial, coefficient in polynomial.items()
        ),
        polynomial.ring.zero,
    )


def case_i_two_chart_input(
    probe: CaseIExactProbe | None = None,
) -> CaseITwoChartInput:
    """Derive and check the exact square/hyperplane/two-chart reduction."""

    probe = probe or exact_case_i_probe(max_stage=7)
    F = probe.conditions
    square = F[8] - sp.Rational(4, 9) * F[0]
    square_coefficient, factors = square.factor_list()
    if len(factors) != 1 or factors[0][1] != 2 or not square_coefficient:
        raise AssertionError("the Case-I square factorization changed")
    linear_factor = factors[0][0]
    u, w, _, s, _ = linear_factor.ring.gens
    alpha = linear_factor.get((0, 0, 0, 0, 0), probe.field.zero)
    expected_linear = u - sp.Rational(2, 3) * w + sp.Rational(1, 3) * s + alpha
    if linear_factor != expected_linear or square != square_coefficient * linear_factor**2:
        raise AssertionError("the exact Case-I square identity failed")

    third, lambda_3 = _cancel_proportional_top_degree(F[2], F[1])
    sixth, lambda_6 = _cancel_proportional_top_degree(F[5], F[4])
    derived = (F[0], F[1], third, F[4], sixth)
    hyperplane = tuple(
        _substitute(
            polynomial,
            3,
            lambda ring: -3 * ring.gens[0] + 2 * ring.gens[1] - 3 * alpha,
        )
        for polynomial in derived
    )
    if tuple(polynomial.degree() for polynomial in hyperplane) != (5, 6, 5, 7, 6):
        raise AssertionError("the Case-I hyperplane degree profile changed")
    if any(polynomial.degree(3) != 1 for polynomial in hyperplane):
        raise AssertionError("a Case-I hyperplane equation is not linear in v")

    v_coefficients = tuple(
        polynomial.diff(3).evaluate(3, 0) for polynomial in hyperplane
    )
    v_constants = tuple(polynomial.evaluate(3, 0) for polynomial in hyperplane)
    A1 = v_coefficients[0]
    u_coefficient = A1.get((1, 0, 0), probe.field.zero)
    constant = A1.get((0, 0, 0), probe.field.zero)
    if not u_coefficient:
        raise AssertionError("the distinguished v-coefficient lost its u term")
    u_root = -constant / u_coefficient
    if A1 != u_coefficient * (A1.ring.gens[0] - u_root):
        raise AssertionError("the distinguished v-coefficient is not linear in u alone")

    closed = tuple(_substitute(polynomial, 0, u_root) for polynomial in hyperplane)
    resultants = tuple(
        A1 * v_constants[index] - v_coefficients[index] * v_constants[0]
        for index in range(1, len(hyperplane))
    )
    if tuple((value.degree(), len(value.terms())) for value in resultants) != (
        (7, 31),
        (7, 31),
        (8, 40),
        (8, 40),
    ):
        raise AssertionError("the Case-I resultant profile changed")
    open_conditions = list(resultants)
    open_conditions[1], rho_3 = _cancel_proportional_top_degree(
        open_conditions[1], open_conditions[0]
    )
    open_conditions[3], rho_5 = _cancel_proportional_top_degree(
        open_conditions[3], open_conditions[2]
    )
    if tuple((value.degree(), len(value.terms())) for value in open_conditions) != (
        (7, 31),
        (6, 30),
        (8, 40),
        (7, 39),
    ):
        raise AssertionError("the Case-I row-reduced open profile changed")
    translated_open = tuple(
        _translate_first_variable(value, u_root) for value in open_conditions
    )
    if tuple((value.degree(), len(value.terms())) for value in translated_open) != (
        (7, 30),
        (6, 29),
        (8, 40),
        (7, 39),
    ):
        raise AssertionError("the Case-I translated open profile changed")

    return CaseITwoChartInput(
        square_coefficient=square_coefficient,
        linear_factor=linear_factor,
        alpha=alpha,
        row_coefficients=(lambda_3, lambda_6),
        hyperplane_conditions=hyperplane,
        v_coefficients=v_coefficients,
        v_constants=v_constants,
        closed_conditions=closed,
        a1_leading_coefficient=u_coefficient,
        a1_root=u_root,
        resultants=resultants,
        resultant_row_coefficients=(rho_3, rho_5),
        open_conditions=tuple(open_conditions),
        translated_open_conditions=translated_open,
    )


def build_direct_lift_program(
    probe: CaseIExactProbe | None = None,
    *,
    xi_membership: bool = False,
    monic_inputs: bool = False,
    height_normalized_inputs: bool = False,
) -> str:
    """Return the fail-closed two-chart characteristic-zero lift program."""

    probe = probe or exact_case_i_probe(max_stage=7)
    data = case_i_two_chart_input(probe)
    closed_input = data.closed_conditions
    open_input = data.translated_open_conditions
    if monic_inputs and height_normalized_inputs:
        raise ValueError("choose at most one terminal input normalization")
    if monic_inputs:
        closed_input = tuple(polynomial / polynomial.LC for polynomial in closed_input)
        open_input = tuple(polynomial / polynomial.LC for polynomial in open_input)
    elif height_normalized_inputs:
        closed_input = tuple(map(_height_normalize, closed_input))
        open_input = tuple(map(_height_normalize, open_input))
    closed_conditions = [
        _parameter_polynomial(condition, ("w", "r", "v"))
        for condition in closed_input
    ]
    resultants = [
        _parameter_polynomial(
            condition,
            (("xi", "w", "r") if xi_membership else ("u", "w", "r")),
        )
        for condition in open_input
    ]
    lines = [
            "// Generated exactly from the universal Case-I layer recurrence.",
            "// Python checks the square factorization and the two-chart derivation.",
            (
                "// Singular proves the closed unit identity and open xi-membership "
                "identity directly in characteristic zero."
                if xi_membership
                else "// Singular proves both terminal unit identities directly in characteristic zero."
            ),
            "",
            "// Closed chart A1=0, equivalently u=u0.",
            "ring R_closed=(0,theta),(w,r,v),dp;",
            "minpoly=theta^5-theta^4-9*theta^3+theta^2+24*theta-18;",
            "ideal I_closed=" + ",".join(closed_conditions) + ";",
            "option(redSB);",
            "option(redTail);",
            "matrix T_closed=lift(I_closed,ideal(1));",
            "if ((nrows(T_closed)!=size(I_closed)) || (ncols(T_closed)!=1))",
            "{",
            '  print("FAIL: closed-chart lift returned a matrix of the wrong shape");',
            "  exit(1);",
            "}",
            "poly check_closed=-1;",
            "int i;",
            "for (i=1;i<=nrows(T_closed);i=i+1)",
            "{",
            "  check_closed=check_closed+I_closed[i]*T_closed[i,1];",
            "}",
            "if (check_closed!=0)",
            "{",
            '  print("FAIL: the closed-chart characteristic-zero lift identity is false");',
            "  exit(1);",
            "}",
            'print("PASS Case I A1=0 chart: direct characteristic-zero lift identity");',
            "for (i=1;i<=nrows(T_closed);i=i+1)",
            "{",
            '  print("closed_multiplier_"+string(i)+"_degree="',
            '        +string(deg(T_closed[i,1]))+" terms="+string(size(T_closed[i,1])));',
            "}",
            "",
    ]
    if xi_membership:
        lines.extend(
            (
            "// Open chart A1!=0; translate u by u0 and prove xi is in the ideal.",
            "ring R_open=(0,theta),(w,r,xi),dp;",
            "minpoly=theta^5-theta^4-9*theta^3+theta^2+24*theta-18;",
            "ideal I_open=" + ",".join(resultants) + ";",
            "option(redSB);",
            "option(redTail);",
            "matrix T_open;",
            "ideal G_open=liftstd(I_open,T_open);",
            "int target=0;",
            "int j;",
            "for (j=1;j<=size(G_open);j=j+1)",
            "{",
            "  if (G_open[j]==xi) { target=j; }",
            "}",
            "if (target==0)",
            "{",
            '  print("FAIL: open-chart reduced basis omitted xi");',
            "  exit(1);",
            "}",
            "if (nrows(T_open)!=size(I_open))",
            "{",
            '  print("FAIL: open-chart transformation matrix has the wrong shape");',
            "  exit(1);",
            "}",
            "poly check_open=-xi;",
            "for (j=1;j<=nrows(T_open);j=j+1)",
            "{",
            "  check_open=check_open+I_open[j]*T_open[j,target];",
            "}",
            "if (check_open!=0)",
            "{",
            '  print("FAIL: the open-chart characteristic-zero xi-membership identity is false");',
            "  exit(1);",
            "}",
            'print("PASS Case I A1!=0 chart: direct characteristic-zero xi-membership identity");',
            "for (j=1;j<=nrows(T_open);j=j+1)",
            "{",
            '  print("open_multiplier_"+string(j)+"_degree="',
            '        +string(deg(T_open[j,target]))+" terms="+string(size(T_open[j,target])));',
            "}",
            "quit;",
            "",
            )
        )
    else:
        lines.extend(
            (
            "// Open chart A1!=0; translate u by u0 and rescale the inverse.",
            "ring R_open=(0,theta),(h,w,r,u),dp;",
            "minpoly=theta^5-theta^4-9*theta^3+theta^2+24*theta-18;",
            "ideal I_open=" + ",".join(resultants) + ",h*u-1;",
            "option(redSB);",
            "option(redTail);",
            "matrix T_open=lift(I_open,ideal(1));",
            "if ((nrows(T_open)!=size(I_open)) || (ncols(T_open)!=1))",
            "{",
            '  print("FAIL: open-chart lift returned a matrix of the wrong shape");',
            "  exit(1);",
            "}",
            "poly check_open=-1;",
            "int j;",
            "for (j=1;j<=nrows(T_open);j=j+1)",
            "{",
            "  check_open=check_open+I_open[j]*T_open[j,1];",
            "}",
            "if (check_open!=0)",
            "{",
            '  print("FAIL: the open-chart characteristic-zero lift identity is false");',
            "  exit(1);",
            "}",
            'print("PASS Case I A1!=0 chart: direct characteristic-zero lift identity");',
            "for (j=1;j<=nrows(T_open);j=j+1)",
            "{",
            '  print("open_multiplier_"+string(j)+"_degree="',
            '        +string(deg(T_open[j,1]))+" terms="+string(size(T_open[j,1])));',
            "}",
            "quit;",
            "",
            )
        )
    return "\n".join(lines)


def build_compatibility_data(probe: CaseIExactProbe | None = None) -> str:
    """Return the exact Case-I input and the two terminal chart ideals."""

    probe = probe or exact_case_i_probe(max_stage=7)
    data = case_i_two_chart_input(probe)
    lines = [
        "Exact Case-I compatibility data for the degree-125 theorem",
        "==========================================================",
        "",
        "Coefficient field:",
        "  K=QQ(theta),",
        "  theta^5-theta^4-9*theta^3+theta^2+24*theta-18=0.",
        "",
        "Sparse-table convention:",
        "  (e1,...,en) : c records c*x1^e1*...*xn^en.",
        "  Every coefficient c is written in the power basis 1,theta,...,theta^4.",
        "  The parameter order for F1,...,F9 is (u,w,r,s,v).",
        "",
        "Exact reduction scalars:",
        "  square_coefficient=" + _number_field_coefficient(data.square_coefficient),
        "  alpha=" + _number_field_coefficient(data.alpha),
        "  lambda3=" + _number_field_coefficient(data.row_coefficients[0]),
        "  lambda6=" + _number_field_coefficient(data.row_coefficients[1]),
        "  A1_leading_coefficient="
        + _number_field_coefficient(data.a1_leading_coefficient),
        "  u0=" + _number_field_coefficient(data.a1_root),
        "  rho3=" + _number_field_coefficient(data.resultant_row_coefficients[0]),
        "  rho5=" + _number_field_coefficient(data.resultant_row_coefficients[1]),
        "",
        "Reduction identities:",
        "  F9-(4/9)F1=square_coefficient*(u-(2/3)w+(1/3)s+alpha)^2.",
        "  Fhat3=F3-lambda3*F2; Fhat6=F6-lambda6*F5.",
        "  Substitute s=-3u+2w-3alpha and set",
        "  (H1,...,H5)=(F1,F2,Fhat3,F5,Fhat6).",
        "  Write Hi=Ai*v+Bi. Then A1=A1_leading_coefficient*(u-u0).",
        "  For i=2,...,5 set Ri=A1*Bi-Ai*B1.",
        "  Set S2=R2, S3=R3-rho3*R2, S4=R4, S5=R5-rho5*R4.",
        "  Translate xi=u-u0 in S2,...,S5.",
        "",
        "NINE COMPATIBILITY POLYNOMIALS",
        "--------------------------------",
    ]
    for index, condition in enumerate(probe.conditions, 1):
        lines.extend(
            _sparse_polynomial_block(
                f"F{index}", condition, probe.parameter_names
            )
        )
        lines.append("")

    lines.extend(
        (
            "CLOSED-CHART TERMINAL IDEAL",
            "---------------------------",
            "The variables are (w,r,v), and Ji=Hi(u0,w,r,v).",
        )
    )
    for index, condition in enumerate(data.closed_conditions, 1):
        lines.extend(
            _sparse_polynomial_block(f"J{index}", condition, ("w", "r", "v"))
        )
        lines.append("")

    lines.extend(
        (
            "OPEN-CHART TERMINAL IDEAL",
            "-------------------------",
            "The variables are (xi,w,r); an inverse h is adjoined by h*xi-1.",
        )
    )
    for index, condition in enumerate(data.translated_open_conditions, 2):
        lines.extend(
            _sparse_polynomial_block(
                f"Stilde{index}", condition, ("xi", "w", "r")
            )
        )
        lines.append("")
    lines.extend(
        (
            "Terminal certificates:",
            "  1 belongs to (J1,J2,J3,J4,J5) in K[w,r,v].",
            "  1 belongs to (Stilde2,Stilde3,Stilde4,Stilde5,h*xi-1)",
            "    in K[h,w,r,xi].",
            "  The direct lifting input expands both membership identities",
            "  over K before it prints a success marker.",
            "",
        )
    )
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("case_i_direct_lift.sing"),
        help="destination for the generated Singular source",
    )
    parser.add_argument(
        "--data-output",
        type=Path,
        help="optional destination for the human-readable exact input tables",
    )
    parser.add_argument(
        "--height-reduced",
        action="store_true",
        help="apply the lossless first-layer scaling a6=a7",
    )
    parser.add_argument(
        "--xi-membership",
        action="store_true",
        help="prove xi belongs to the four open-chart equations instead of adjoining an inverse",
    )
    parser.add_argument(
        "--monic-inputs",
        action="store_true",
        help="divide each terminal generator by its nonzero leading coefficient",
    )
    parser.add_argument(
        "--height-normalized-inputs",
        action="store_true",
        help="scale each terminal generator by the coefficient minimizing an exact height proxy",
    )
    args = parser.parse_args()
    probe = (
        exact_case_i_probe_height_reduced(max_stage=7)
        if args.height_reduced
        else exact_case_i_probe(max_stage=7)
    )
    program = build_direct_lift_program(
        probe,
        xi_membership=args.xi_membership,
        monic_inputs=args.monic_inputs,
        height_normalized_inputs=args.height_normalized_inputs,
    )
    args.output.write_text(program, encoding="utf-8")
    print(f"program_sha256={hashlib.sha256(program.encode()).hexdigest()}")
    print(f"program_characters={len(program)}")
    if args.data_output:
        data = build_compatibility_data(probe)
        args.data_output.write_text(data, encoding="utf-8")
        print(f"compatibility_data_characters={len(data)}")


if __name__ == "__main__":
    main()
