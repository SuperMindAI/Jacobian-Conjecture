"""Exact structural reduction of the Case-I open chart.

This module derives the common quadratic visible on the special fibre
``xi=0`` directly from the four exact open-chart equations.  It then forms
one equation ``G`` with ``G|_{xi=0}=g`` and divides the remaining, visibly
``xi``-divisible remainders.  No modular calculation is used in the
derivation.  A generated Singular program can test the smaller terminal
ideal and, in characteristic zero, verify a returned Bezout identity.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import hashlib
from pathlib import Path

from case_i import exact_case_i_probe_height_reduced
from generate_case_i_lift import (
    _height_normalize_with_divisor,
    _number_field_coefficient,
    _parameter_polynomial,
    _sparse_polynomial_block,
    case_i_two_chart_input,
)


@dataclass(frozen=True)
class CaseIOpenStructuralInput:
    """Exact polynomials in the common-quadratic reduction."""

    compatibility_conditions: tuple[object, ...]
    closed_conditions: tuple[object, ...]
    closed_normalization_divisors: tuple[object, ...]
    open_conditions: tuple[object, ...]
    open_normalization_divisors: tuple[object, ...]
    special_fibre_conditions: tuple[object, ...]
    common_quadratic: object
    linear_factors: tuple[object, ...]
    first_pair_determinant: object
    normalized_quadratic_equation: object
    quadratic_correction: object
    residual_conditions: tuple[object, ...]
    height_normalized_terminal_conditions: tuple[object, ...]
    terminal_normalization_divisors: tuple[object, ...]


def exact_case_i_open_structure() -> CaseIOpenStructuralInput:
    """Derive and check the common-quadratic structural reduction over K."""

    probe = exact_case_i_probe_height_reduced(max_stage=7)
    chart = case_i_two_chart_input(probe)
    closed_pairs = tuple(
        _height_normalize_with_divisor(polynomial)
        for polynomial in chart.closed_conditions
    )
    closed = tuple(pair[0] for pair in closed_pairs)
    condition_pairs = tuple(
        _height_normalize_with_divisor(polynomial)
        for polynomial in chart.translated_open_conditions
    )
    conditions = tuple(pair[0] for pair in condition_pairs)
    special = tuple(polynomial.evaluate(0, 0) for polynomial in conditions)

    common = special[0]
    for polynomial in special[1:]:
        common = common.gcd(polynomial)
    common = common.monic()
    if common.degree() != 2 or len(common.terms()) != 5:
        raise AssertionError("the Case-I special-fibre gcd is not the expected quadratic")

    linear = tuple(polynomial.exquo(common) for polynomial in special)
    if tuple((value.degree(), len(value.terms())) for value in linear) != (
        (1, 2),
        (1, 2),
        (1, 3),
        (1, 3),
    ):
        raise AssertionError("the Case-I special-fibre linear-factor profile changed")

    # Here "different linear factors" is literal: no two of the four affine
    # forms define the same projective coefficient vector in (w,r,1).
    coefficient_vectors = tuple(
        (
            value.get((1, 0), probe.field.zero),
            value.get((0, 1), probe.field.zero),
            value.get((0, 0), probe.field.zero),
        )
        for value in linear
    )
    for left_index, left in enumerate(coefficient_vectors):
        for right in coefficient_vectors[left_index + 1 :]:
            minors = (
                left[0] * right[1] - left[1] * right[0],
                left[0] * right[2] - left[2] * right[0],
                left[1] * right[2] - left[2] * right[1],
            )
            if all(value == probe.field.zero for value in minors):
                raise AssertionError("two Case-I special-fibre linear factors coincide")

    # The first pair is affine-linear in w alone.  Its coefficient determinant
    # is nonzero, so a constant linear combination of the two equations has
    # special fibre exactly g.
    w_coefficient_0 = linear[0].get((1, 0), probe.field.zero)
    constant_0 = linear[0].get((0, 0), probe.field.zero)
    w_coefficient_1 = linear[1].get((1, 0), probe.field.zero)
    constant_1 = linear[1].get((0, 0), probe.field.zero)
    if (
        linear[0] != w_coefficient_0 * linear[0].ring.gens[0] + constant_0
        or linear[1] != w_coefficient_1 * linear[1].ring.gens[0] + constant_1
    ):
        raise AssertionError("the first two Case-I factors unexpectedly involve r")
    determinant = w_coefficient_1 * constant_0 - w_coefficient_0 * constant_1
    if determinant == probe.field.zero:
        raise AssertionError("the first two Case-I linear factors coincide")

    ambient = conditions[0].ring
    xi = ambient.gens[0]
    quadratic_equation = (
        w_coefficient_1 * conditions[0] - w_coefficient_0 * conditions[1]
    ) / determinant
    if quadratic_equation.evaluate(0, 0) != common:
        raise AssertionError("the normalized Case-I equation does not specialize to g")
    common_ambient = common.set_ring(ambient)
    correction = (quadratic_equation - common_ambient).exquo(xi)

    residuals = tuple(
        (
            condition
            - linear_factor.set_ring(ambient) * quadratic_equation
        ).exquo(xi)
        for condition, linear_factor in zip(conditions, linear)
    )
    if w_coefficient_1 * residuals[0] != w_coefficient_0 * residuals[1]:
        raise AssertionError("the first two Case-I residual equations are inconsistent")
    for condition, linear_factor, residual in zip(conditions, linear, residuals):
        if (
            condition
            != linear_factor.set_ring(ambient) * quadratic_equation + xi * residual
        ):
            raise AssertionError("a Case-I structural division identity failed")

    terminal_pairs = tuple(
        _height_normalize_with_divisor(polynomial)
        for polynomial in (
            quadratic_equation,
            residuals[0],
            residuals[2],
            residuals[3],
        )
    )
    terminal = tuple(pair[0] for pair in terminal_pairs)

    return CaseIOpenStructuralInput(
        compatibility_conditions=probe.conditions,
        closed_conditions=closed,
        closed_normalization_divisors=tuple(pair[1] for pair in closed_pairs),
        open_conditions=conditions,
        open_normalization_divisors=tuple(pair[1] for pair in condition_pairs),
        special_fibre_conditions=special,
        common_quadratic=common,
        linear_factors=linear,
        first_pair_determinant=determinant,
        normalized_quadratic_equation=quadratic_equation,
        quadratic_correction=correction,
        residual_conditions=residuals,
        height_normalized_terminal_conditions=terminal,
        terminal_normalization_divisors=tuple(
            pair[1] for pair in terminal_pairs
        ),
    )


def _profile(polynomial: object) -> str:
    return f"degree={polynomial.degree()} terms={len(polynomial.terms())}"


def build_structural_data(
    structure: CaseIOpenStructuralInput | None = None,
) -> str:
    """Return the exact sparse tables for the structural Case-I terminal."""

    structure = structure or exact_case_i_open_structure()
    lines = [
        "Exact structural Case-I data for the degree-125 theorem",
        "=======================================================",
        "",
        "Coefficient field:",
        "  K=QQ(theta),",
        "  theta^5-theta^4-9*theta^3+theta^2+24*theta-18=0.",
        "",
        "All displayed equalities are literal in the indicated polynomial ring.",
        "A normalization divisor d means normalized=original/d; every listed d",
        "is a nonzero element of K and therefore does not change the generated ideal.",
        "",
        "Normalization divisors:",
    ]
    for index, divisor in enumerate(structure.closed_normalization_divisors, 1):
        lines.append(f"  closed_d{index}=" + _number_field_coefficient(divisor))
    for index, divisor in enumerate(structure.open_normalization_divisors, 2):
        lines.append(f"  open_d{index}=" + _number_field_coefficient(divisor))
    for index, divisor in enumerate(structure.terminal_normalization_divisors, 1):
        lines.append(f"  terminal_d{index}=" + _number_field_coefficient(divisor))
    lines.extend(
        (
            "",
            "HEIGHT-REDUCED NINE COMPATIBILITY POLYNOMIALS",
            "------------------------------------------------",
            "The variables are (u,w,r,s,v).  These equations are regenerated",
            "after the lossless source scaling gamma=a6/a7, so that a6=a7.",
        )
    )
    for index, polynomial in enumerate(structure.compatibility_conditions, 1):
        lines.extend(
            _sparse_polynomial_block(
                f"F{index}", polynomial, ("u", "w", "r", "s", "v")
            )
        )
        lines.append("")
    lines.extend(("CLOSED CHART", "------------"))
    for index, polynomial in enumerate(structure.closed_conditions, 1):
        lines.extend(
            _sparse_polynomial_block(f"J{index}", polynomial, ("w", "r", "v"))
        )
        lines.append("")
    lines.extend(
        (
            "OPEN SPECIAL FIBRE AND STRUCTURAL DIVISION",
            "------------------------------------------",
            "Variables for Stilde_i, G, and V_i are (xi,w,r).",
            "Variables for g and ell_i are (w,r).",
            "The terminal degree-reverse-lexicographic monomial order is (w,r,xi);",
            "the preceding tuples specify only the sparse-table exponent order.",
            "Identities: Stilde_i(0,w,r)=ell_i*g and",
            "            Stilde_i=ell_i*G+xi*V_i.",
            "The first two linears satisfy delta=a3*b2-a2*b3 != 0,",
            "where ell2=a2*w+b2 and ell3=a3*w+b3.",
            "",
        )
    )
    for index, polynomial in enumerate(structure.open_conditions, 2):
        lines.extend(
            _sparse_polynomial_block(
                f"Stilde{index}", polynomial, ("xi", "w", "r")
            )
        )
        lines.append("")
    lines.extend(
        _sparse_polynomial_block(
            "g", structure.common_quadratic, ("w", "r")
        )
    )
    lines.append("")
    for index, polynomial in enumerate(structure.linear_factors, 2):
        lines.extend(_sparse_polynomial_block(f"ell{index}", polynomial, ("w", "r")))
        lines.append("")
    lines.extend(
        (
            "Pairwise nonproportionality witnesses:",
            "  Each line gives one nonzero 2-by-2 minor of the coefficient",
            "  vectors in the ordered coordinates (w,r,1).",
        )
    )
    coefficient_zero = (
        structure.first_pair_determinant - structure.first_pair_determinant
    )
    coefficient_vectors = tuple(
        (
            polynomial.get((1, 0), coefficient_zero),
            polynomial.get((0, 1), coefficient_zero),
            polynomial.get((0, 0), coefficient_zero),
        )
        for polynomial in structure.linear_factors
    )
    coordinate_pairs = (("w", "r", 0, 1), ("w", "1", 0, 2), ("r", "1", 1, 2))
    for left_index, left in enumerate(coefficient_vectors):
        for right_index, right in enumerate(
            coefficient_vectors[left_index + 1 :], left_index + 1
        ):
            for first_name, second_name, first, second in coordinate_pairs:
                minor = left[first] * right[second] - left[second] * right[first]
                if minor != coefficient_zero:
                    lines.append(
                        f"  ell{left_index + 2},ell{right_index + 2}: "
                        f"minor({first_name},{second_name})="
                        + _number_field_coefficient(minor)
                    )
                    break
            else:
                raise AssertionError("two Case-I linear factors became proportional")
    lines.append("")
    lines.append(
        "delta=" + _number_field_coefficient(structure.first_pair_determinant)
    )
    lines.append("")
    lines.extend(
        _sparse_polynomial_block(
            "G", structure.normalized_quadratic_equation, ("xi", "w", "r")
        )
    )
    lines.append("")
    for index, polynomial in enumerate(structure.residual_conditions, 2):
        lines.extend(
            _sparse_polynomial_block(f"V{index}", polynomial, ("xi", "w", "r"))
        )
        lines.append("")
    lines.extend(
        (
            "HEIGHT-NORMALIZED TERMINAL IDEAL",
            "--------------------------------",
            "The variables are (xi,w,r).  The four entries are nonzero scalar",
            "multiples of G,V2,V4,V5, respectively.",
        )
    )
    for index, polynomial in enumerate(
        structure.height_normalized_terminal_conditions, 1
    ):
        lines.extend(
            _sparse_polynomial_block(f"T{index}", polynomial, ("xi", "w", "r"))
        )
        lines.append("")
    lines.extend(
        (
            "Terminal certificate:",
            "  1 belongs to (T1,T2,T3,T4) in K[xi,w,r].",
            "  The exact core (T1,T2,T3) has quotient dimension 52.  Its 52",
            "  standard monomials survive lucky reduction modulo 67, where",
            "  multiplication by T4 has rank 52.  Hence T4 is invertible in",
            "  the characteristic-zero core quotient.",
            "  An optional direct lifting program is retained as a redundant",
            "  resource-intensive audit.",
            "",
        )
    )
    return "\n".join(lines)


def build_structural_lift_program(
    structure: CaseIOpenStructuralInput | None = None,
    *,
    prime: int | None = None,
    terminal: str = "lift",
) -> str:
    """Return a self-checking Singular program for the residual ideal."""

    structure = structure or exact_case_i_open_structure()
    if terminal not in {"lift", "direct_std", "good_reduction"}:
        raise ValueError(f"unknown structural terminal: {terminal}")
    if prime is not None and terminal != "lift":
        raise ValueError("non-lift structural terminals start in characteristic zero")
    characteristic = "0" if prime is None else str(prime)
    names = ("xi", "w", "r")
    small_names = ("w", "r")
    closed_names = ("w", "r", "v")
    closed = [
        _parameter_polynomial(polynomial, closed_names)
        for polynomial in structure.closed_conditions
    ]
    S = [
        _parameter_polynomial(polynomial, names)
        for polynomial in structure.open_conditions
    ]
    ell = [
        _parameter_polynomial(polynomial, small_names)
        for polynomial in structure.linear_factors
    ]
    g = _parameter_polynomial(structure.common_quadratic, small_names)
    G = _parameter_polynomial(structure.normalized_quadratic_equation, names)
    V = [
        _parameter_polynomial(polynomial, names)
        for polynomial in structure.residual_conditions
    ]
    terminal_polynomials = [
        _parameter_polynomial(polynomial, names)
        for polynomial in structure.height_normalized_terminal_conditions
    ]
    terminal_divisors = [
        _number_field_coefficient(value)
        for value in structure.terminal_normalization_divisors
    ]
    determinant = _number_field_coefficient(structure.first_pair_determinant)

    lines = [
        "// Exact structural terminal for the degree-125 Case-I open chart.",
        f"ring R_closed=({characteristic},theta),(w,r,v),dp;",
        "minpoly=theta^5-theta^4-9*theta^3+theta^2+24*theta-18;",
        "ideal I_closed=" + ",".join(closed) + ";",
    ]
    if prime is None:
        lines.extend(
            (
                "matrix T_closed=lift(I_closed,ideal(1));",
                "if ((nrows(T_closed)!=size(I_closed)) || (ncols(T_closed)!=1))",
                "{ print(\"FAIL: closed lift has the wrong shape\"); exit(1); }",
                "poly check_closed=-1; int i;",
                "for (i=1;i<=nrows(T_closed);i=i+1)",
                "{ check_closed=check_closed+I_closed[i]*T_closed[i,1]; }",
                "if (check_closed!=0)",
                "{ print(\"FAIL: closed characteristic-zero identity\"); exit(1); }",
                "print(\"PASS Case I A1=0 chart: direct characteristic-zero lift identity\");",
            )
        )
    else:
        lines.extend(
            (
                "option(redSB); option(redTail);",
                "ideal B_closed=std(I_closed);",
                "if ((size(B_closed)!=1) || (B_closed[1]!=1))",
                "{ print(\"FAIL: closed residual ideal is not the unit ideal\"); exit(1); }",
            )
        )
    lines.extend(
        (
        f"ring R=({characteristic},theta),(w,r,xi),dp;",
        "minpoly=theta^5-theta^4-9*theta^3+theta^2+24*theta-18;",
        )
    )
    for index, polynomial in enumerate(S, 2):
        lines.append(f"poly S{index}={polynomial};")
    for index, polynomial in enumerate(ell, 2):
        lines.append(f"poly ell{index}={polynomial};")
    lines.extend(
        (
            f"number delta={determinant};",
            f"poly g={g};",
            f"poly G={G};",
        )
    )
    for index, polynomial in enumerate(V, 2):
        lines.append(f"poly V{index}={polynomial};")
    for index, polynomial in enumerate(terminal_polynomials, 1):
        lines.append(f"poly J{index}={polynomial};")
    for index, divisor in enumerate(terminal_divisors, 1):
        lines.append(f"number terminal_d{index}={divisor};")
    lines.extend(
        (
            "proc proportional(poly f,poly h)",
            "{",
            "  poly fw=diff(f,w); poly fr=diff(f,r);",
            "  poly fc=subst(subst(f,w,0),r,0);",
            "  poly hw=diff(h,w); poly hr=diff(h,r);",
            "  poly hc=subst(subst(h,w,0),r,0);",
            "  if ((fw*hr-fr*hw==0) && (fw*hc-fc*hw==0) && (fr*hc-fc*hr==0)) { return(1); }",
            "  return(0);",
            "}",
            "if (delta==0) { print(\"FAIL: delta vanished\"); exit(1); }",
            "if ((diff(ell2,r)!=0) || (diff(ell3,r)!=0))",
            "{ print(\"FAIL: the first two factors acquired r terms\"); exit(1); }",
            "poly a2=subst(ell2,w,1)-subst(ell2,w,0);",
            "poly a3=subst(ell3,w,1)-subst(ell3,w,0);",
            "poly b2=subst(ell2,w,0); poly b3=subst(ell3,w,0);",
            "if (delta-(a3*b2-a2*b3)!=0) { print(\"FAIL: delta definition\"); exit(1); }",
            "if (delta*G-(a3*S2-a2*S3)!=0) { print(\"FAIL: G combination\"); exit(1); }",
            "if (proportional(ell2,ell3) || proportional(ell2,ell4) || proportional(ell2,ell5)",
            "    || proportional(ell3,ell4) || proportional(ell3,ell5) || proportional(ell4,ell5))",
            "{ print(\"FAIL: two linear factors became proportional\"); exit(1); }",
            "if (subst(S2,xi,0)-ell2*g!=0) { print(\"FAIL: S2 special fibre\"); exit(1); }",
            "if (subst(S3,xi,0)-ell3*g!=0) { print(\"FAIL: S3 special fibre\"); exit(1); }",
            "if (subst(S4,xi,0)-ell4*g!=0) { print(\"FAIL: S4 special fibre\"); exit(1); }",
            "if (subst(S5,xi,0)-ell5*g!=0) { print(\"FAIL: S5 special fibre\"); exit(1); }",
            "if (subst(G,xi,0)-g!=0) { print(\"FAIL: G special fibre\"); exit(1); }",
            "if (S2-ell2*G-xi*V2!=0) { print(\"FAIL: S2 division\"); exit(1); }",
            "if (S3-ell3*G-xi*V3!=0) { print(\"FAIL: S3 division\"); exit(1); }",
            "if (S4-ell4*G-xi*V4!=0) { print(\"FAIL: S4 division\"); exit(1); }",
            "if (S5-ell5*G-xi*V5!=0) { print(\"FAIL: S5 division\"); exit(1); }",
            "if (subst(ell3,w,1)-subst(ell3,w,0)==0) { print(\"FAIL: ell3 lost its w coefficient\"); exit(1); }",
            "if ((subst(ell3,w,1)-subst(ell3,w,0))*V2-(subst(ell2,w,1)-subst(ell2,w,0))*V3!=0)",
            "{ print(\"FAIL: weighted residual mismatch\"); exit(1); }",
            "if (terminal_d1*J1-G!=0) { print(\"FAIL: J1 normalization\"); exit(1); }",
            "if (terminal_d2*J2-V2!=0) { print(\"FAIL: J2 normalization\"); exit(1); }",
            "if (terminal_d3*J3-V4!=0) { print(\"FAIL: J3 normalization\"); exit(1); }",
            "if (terminal_d4*J4-V5!=0) { print(\"FAIL: J4 normalization\"); exit(1); }",
            "ideal J=J1,J2,J3,J4;",
        )
    )
    if prime is None:
        lines.extend(
            (
                "option(redSB); option(redTail);",
                "ideal core=std(ideal(J1,J2,J3));",
                "int quotient_dimension=vdim(core);",
                "if ((size(core)!=23) || (quotient_dimension!=52))",
                "{ print(\"FAIL: structural core profile changed\"); exit(1); }",
                "print(\"PASS Case I structural core: basis=23 quotient=52\");",
            )
        )
        if terminal == "lift":
            lines.extend(
                (
                "matrix T=lift(J,ideal(1));",
                "if ((nrows(T)!=size(J)) || (ncols(T)!=1))",
                "{ print(\"FAIL: residual lift has the wrong shape\"); exit(1); }",
                "poly check=-1; int j;",
                "for (j=1;j<=nrows(T);j=j+1) { check=check+J[j]*T[j,1]; }",
                "if (check!=0) { print(\"FAIL: residual Bezout identity\"); exit(1); }",
                "print(\"PASS Case I structural residual identity over QQ(theta)\");",
                "for (j=1;j<=nrows(T);j=j+1)",
                "{ print(\"residual_multiplier_\"+string(j)+\"_degree=\"+string(deg(T[j,1]))+\" terms=\"+string(size(T[j,1]))); }",
                )
            )
        elif terminal == "direct_std":
            lines.extend(
                (
                    "ideal full_basis=std(J);",
                    "if ((size(full_basis)!=1) || (full_basis[1]!=1))",
                    "{ print(\"FAIL: direct characteristic-zero residual standard basis\"); exit(1); }",
                    "print(\"PASS Case I structural direct characteristic-zero standard basis {1}\");",
                )
            )
        else:
            lines.extend(
                (
                    "LIB \"rootsmr.lib\";",
                    "ideal Qbasis=qbase(core);",
                    "print(\"quotient_basis=\"+string(Qbasis));",
                    "string core_text=\"ideal corep=\"+string(core)+\";\";",
                    "string basis_text=\"ideal Bp=\"+string(Qbasis)+\";\";",
                    "string j4_text=\"poly J4p=\"+string(J4)+\";\";",
                    "ring R_dummy=0,z,dp; kill R;",
                    "ring Rp=(67,theta),(w,r,xi),dp;",
                    "minpoly=theta^5-theta^4-9*theta^3+theta^2+24*theta-18;",
                    "execute(core_text); execute(basis_text); execute(j4_text);",
                    "option(redSB); option(redTail);",
                    "ideal mapped_leading_ideal=std(lead(corep));",
                    "ideal Bp_leading=qbase(mapped_leading_ideal);",
                    "if (size(Bp_leading)!=52)",
                    "{ print(\"FAIL: mapped leading ideal changed quotient size modulo 67\"); exit(1); }",
                    "int k; for (k=1;k<=52;k=k+1)",
                    "{ if (Bp_leading[k]-Bp[k]!=0) { print(\"FAIL: mapped leading ideal changed standard monomials modulo 67\"); exit(1); } }",
                    "ideal corep_std=std(corep);",
                    "if ((size(corep_std)!=23) || (vdim(corep_std)!=52))",
                    "{ print(\"FAIL: reduced core profile changed modulo 67\"); exit(1); }",
                    "ideal Bp_check=qbase(corep_std);",
                    "if (size(Bp_check)!=52)",
                    "{ print(\"FAIL: quotient basis size changed modulo 67\"); exit(1); }",
                    "for (k=1;k<=52;k=k+1)",
                    "{ if (Bp_check[k]-Bp[k]!=0) { print(\"FAIL: quotient monomial basis changed modulo 67\"); exit(1); } }",
                    "print(\"PASS Case I lucky reduction: mapped core and specialized ideal have the same 52 standard monomials\");",
                    "attrib(corep,\"isSB\",1);",
                    "matrix Mp=matmult(J4p,Bp,corep);",
                    "if ((nrows(Mp)!=52) || (ncols(Mp)!=52))",
                    "{ print(\"FAIL: multiplication matrix shape\"); exit(1); }",
                    "print(\"PASS Case I multiplication matrix: shape 52 by 52\");",
                    "int multiplication_rank=rank(Mp);",
                    "if (multiplication_rank!=52)",
                    "{ print(\"FAIL: multiplication matrix lost rank modulo 67\"); exit(1); }",
                    "print(\"multiplication_rank_mod_67=\"+string(multiplication_rank));",
                    "print(\"PASS Case I structural lucky-reduction full-rank witness\");",
                )
            )
    else:
        lines.extend(
            (
                "option(redSB); option(redTail);",
                "ideal B=std(J);",
                "if ((size(B)!=1) || (B[1]!=1))",
                "{ print(\"FAIL: residual ideal is not the unit ideal\"); exit(1); }",
                f"print(\"PASS Case I structural residual unit ideal modulo {prime}\");",
            )
        )
    lines.extend(("quit;", ""))
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    parser.add_argument("--data-output", type=Path)
    parser.add_argument("--prime", type=int)
    parser.add_argument("--summary", action="store_true")
    parser.add_argument(
        "--terminal",
        choices=("lift", "direct_std", "good_reduction"),
        default="lift",
    )
    args = parser.parse_args()
    structure = exact_case_i_open_structure()
    if args.summary:
        for index, polynomial in enumerate(structure.closed_conditions, 1):
            print(f"closed_{index} " + _profile(polynomial))
        print("common_quadratic " + _profile(structure.common_quadratic))
        for index, polynomial in enumerate(structure.linear_factors, 2):
            print(f"linear_factor_{index} " + _profile(polynomial))
        print(
            "first_pair_determinant="
            + _number_field_coefficient(structure.first_pair_determinant)
        )
        print(
            "normalized_quadratic_equation "
            + _profile(structure.normalized_quadratic_equation)
        )
        for index, polynomial in enumerate(structure.residual_conditions, 2):
            print(f"residual_{index} " + _profile(polynomial))
        for index, polynomial in enumerate(
            structure.height_normalized_terminal_conditions, 1
        ):
            print(f"terminal_{index} " + _profile(polynomial))
    program = build_structural_lift_program(
        structure,
        prime=args.prime,
        terminal=args.terminal,
    )
    print("program_sha256=" + hashlib.sha256(program.encode()).hexdigest())
    print(f"program_characters={len(program)}")
    if args.output:
        args.output.write_text(program, encoding="utf-8")
    if args.data_output:
        data = build_structural_data(structure)
        args.data_output.write_text(data, encoding="utf-8")
        print(f"data_characters={len(data)}")


if __name__ == "__main__":
    main()
