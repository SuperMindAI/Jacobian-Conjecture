"""Fail-closed exact verifier for the degree-125 manuscript supplement."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
import subprocess
import sys

import sympy as sp

from case_i import exact_case_i_probe
from case_i_structure import (
    build_structural_data,
    build_structural_lift_program,
    exact_case_i_open_structure,
)
from case_ii import exact_case_ii_layer_certificate
from first_layer import (
    first_layer_coefficient_residuals,
    reduce_in_first_layer_field,
    reduced_first_layer_certificate,
)
from first_layer_hurwitz import first_layer_hurwitz_certificate
from generate_case_i_lift import (
    build_compatibility_data,
    case_i_two_chart_input,
)
from export_certificate_data import build_data


CODE_DIR = Path(__file__).resolve().parent


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def polynomial_power_mod(
    base: sp.Poly,
    exponent: int,
    modulus: sp.Poly,
) -> sp.Poly:
    """Return base**exponent modulo modulus without constructing a huge power."""

    result = sp.Poly(1, *modulus.gens, modulus=modulus.get_modulus())
    value = base % modulus
    while exponent:
        if exponent & 1:
            result = (result * value) % modulus
        value = (value * value) % modulus
        exponent //= 2
    return result


def verify_quick_certificates() -> None:
    first = reduced_first_layer_certificate()
    theta = first.theta
    quintic = sp.Poly(first.minimal_polynomial, theta, domain=sp.QQ)
    require(
        quintic.is_irreducible,
        "the first-layer quintic is reducible",
    )
    quadratic_5 = sp.Poly(theta**2 - 2, theta, modulus=5)
    cubic_5 = sp.Poly(theta**3 - theta**2 - 2 * theta - 1, theta, modulus=5)
    require(
        sp.Poly(quintic.as_expr(), theta, modulus=5) == quadratic_5 * cubic_5,
        "the displayed factorization modulo 5 is false",
    )
    require(
        quadratic_5.is_irreducible and cubic_5.is_irreducible,
        "a displayed factor modulo 5 is reducible",
    )
    linear_23 = sp.Poly(theta + 9, theta, modulus=23)
    quartic_23 = sp.Poly(
        theta**4 - 10 * theta**3 - 11 * theta**2 + 8 * theta - 2,
        theta,
        modulus=23,
    )
    require(
        sp.Poly(quintic.as_expr(), theta, modulus=23)
        == linear_23 * quartic_23,
        "the displayed factorization modulo 23 is false",
    )
    remainder_23 = (sp.Poly(theta ** (23**2) - theta, theta, modulus=23)
                    % quartic_23)
    archived_remainder_23 = sp.Poly(
        4 * theta**3 - 8 * theta**2 + 6 * theta + 4,
        theta,
        modulus=23,
    )
    require(
        remainder_23 == archived_remainder_23,
        "the displayed Frobenius remainder modulo 23 is false",
    )

    quintic_67 = sp.Poly(quintic.as_expr(), theta, modulus=67)
    theta_67 = sp.Poly(theta, theta, modulus=67)
    frobenius_67 = (polynomial_power_mod(theta_67, 67, quintic_67)
                      - theta_67) % quintic_67
    archived_frobenius_67 = sp.Poly(
        -15 * theta**4 - 22 * theta**3 + 29 * theta**2 - 6 * theta + 30,
        theta,
        modulus=67,
    )
    require(
        frobenius_67 == archived_frobenius_67,
        "the displayed Frobenius remainder modulo 67 is false",
    )
    require(
        sp.gcd(quintic_67, frobenius_67) == sp.Poly(1, theta, modulus=67),
        "the degree-one Frobenius gcd modulo 67 is nontrivial",
    )
    require(
        (polynomial_power_mod(theta_67, 67**5, quintic_67) - theta_67)
        % quintic_67
        == sp.Poly(0, theta, modulus=67),
        "the fifth Frobenius power modulo 67 is not the identity",
    )
    bezout_23 = (
        sp.Poly(-3 * theta**2 + 11 * theta + 11, theta, modulus=23)
        * quartic_23
        + sp.Poly(-5 * theta**3 - 3 * theta**2 - 5 * theta, theta, modulus=23)
        * archived_remainder_23
    )
    require(
        bezout_23 == sp.Poly(1, theta, modulus=23),
        "the displayed quartic Bezout identity modulo 23 is false",
    )
    require(quartic_23.is_irreducible, "the displayed quartic modulo 23 is reducible")
    print("PASS quintic: displayed mod-5 and mod-23 irreducibility certificate")

    hurwitz = first_layer_hurwitz_certificate()
    require(
        hurwitz.character_sum == sp.Rational(31104, 19019),
        "the first-layer Frobenius character sum changed",
    )
    require(
        hurwitz.weighted_orbit_count == 5,
        "the first-layer Hurwitz number is not five",
    )
    require(
        sum(row.transpose_multiplicity for row in hurwitz.rows) == 19,
        "the number of nonzero character rows changed",
    )
    hurwitz_rows = tuple(
        (
            row.partition,
            row.transpose_multiplicity,
            row.chi_zero,
            row.chi_infinity,
            row.chi_third,
            row.dimension,
            row.contribution.numerator,
            row.contribution.denominator,
        )
        for row in hurwitz.rows
    )
    require(
        hurwitz_rows
        == (
            ((21,), 2, 1, 1, 1, 1, 1, 1),
            ((19, 1, 1), 2, -10, 1, 3, 190, -3, 19),
            ((17, 4), 2, 35, -7, -3, 4655, 3, 19),
            ((15, 5, 1), 2, -120, -21, 1, 175560, 3, 209),
            ((15, 3, 3), 2, -315, 42, 2, 181545, -36, 247),
            ((15, 2, 2, 2), 2, 280, 35, -1, 186200, -1, 19),
            ((13, 3, 2, 2, 1), 2, -420, 21, 3, 7987980, -9, 2717),
            ((11, 4, 2, 1, 1, 1, 1), 2, 1680, 35, 3, 53253200, 9, 2717),
            ((9, 5, 1, 1, 1, 1, 1, 1, 1), 2, 2100, -105, 1, 28528500, -21, 2717),
            ((9, 3, 3, 1, 1, 1, 1, 1, 1), 1, 4032, 140, 2, 59643584, 360, 19019),
        ),
        "the displayed first-layer character table changed",
    )
    require(
        hurwitz.column_orthogonality == (3715891200, 11022480, 408),
        "a symmetric-group column-orthogonality audit changed",
    )
    require(
        sp.Poly(first.a_coefficients[2], theta, domain=sp.QQ).degree() > 0,
        "the displayed a2 coordinate no longer generates the prime-degree field",
    )
    print("PASS first layer Hurwitz count: exact weighted orbit count = 5")

    residuals = first_layer_coefficient_residuals(
        first.a_coefficients, first.b_coefficients
    )
    require(len(residuals) == 18, "the first-layer residual count changed")
    require(
        all(reduce_in_first_layer_field(value) == 0 for value in residuals),
        "a first-layer coefficient does not vanish",
    )
    require(
        reduce_in_first_layer_field(first.a_coefficients[6]) != 0
        and reduce_in_first_layer_field(first.a_coefficients[7]) != 0
        and reduce_in_first_layer_field(first.b_coefficients[10]) != 0,
        "a required first-layer endpoint vanished",
    )
    require(
        reduce_in_first_layer_field(
            first.a7_eliminant.subs(first.z, first.a_coefficients[7])
        )
        == 0,
        "a7 does not satisfy its archived eliminant",
    )
    print("PASS first layer: 18 exact coefficients and nonzero endpoints")

    case_ii = exact_case_ii_layer_certificate()
    require(case_ii.layer_ranks == (16, 17, 11), "Case-II ranks changed")
    require(
        all(not value for value in case_ii.E1_residuals),
        "an E1 residual is nonzero",
    )
    require(
        all(not value for value in case_ii.E2_residuals),
        "an E2 residual is nonzero",
    )
    require(
        len(case_ii.E3_compatibility_conditions) == 7,
        "the E3 compatibility count changed",
    )
    support = set()
    for condition in case_ii.E3_compatibility_conditions:
        support.update(monomial for monomial, _ in condition.terms())
    require(
        support <= {(0, 0), (1, 0), (2, 0), (3, 0), (0, 1), (1, 1)},
        "an E3 condition left the stated support",
    )
    require(
        case_ii.h12.degree() == case_ii.h13.degree() == 4,
        "the Case-II eliminants are not both quartic",
    )
    require(
        case_ii.bezout_s.degree() == case_ii.bezout_t.degree() == 3,
        "the Case-II Bezout multipliers are not both cubic",
    )
    require(
        case_ii.bezout_s * case_ii.h12
        + case_ii.bezout_t * case_ii.h13
        == case_ii.univariate_ring.one,
        "the Case-II Bezout identity failed",
    )
    print("PASS Case II: ranks 16,17,11; seven conditions; quartic Bezout identity")
    archived_data = (CODE_DIR.parent / "data" / "exact_certificate_data.txt").read_text(
        encoding="utf-8"
    )
    require(build_data() == archived_data, "the archived first-layer/Case-II data are stale")

    case_i = exact_case_i_probe(max_stage=7)
    profile = tuple(
        (
            stage.stage,
            stage.row_count,
            stage.column_count,
            stage.rank,
            stage.nullity,
            stage.new_condition_count,
        )
        for stage in case_i.stages
    )
    require(
        profile
        == (
            (1, 17, 17, 16, 1, 0),
            (2, 18, 19, 17, 2, 0),
            (3, 18, 20, 17, 3, 0),
            (4, 19, 19, 18, 1, 0),
            (5, 18, 17, 17, 0, 1),
            (6, 18, 15, 15, 0, 3),
            (7, 18, 13, 13, 0, 5),
        ),
        "the Case-I propagation profile changed",
    )
    degrees = tuple(condition.degree() for condition in case_i.conditions)
    terms = tuple(len(condition.terms()) for condition in case_i.conditions)
    require(degrees == (5, 6, 6, 5, 7, 7, 7, 6, 5), "Case-I degrees changed")
    require(terms == (22, 35, 35, 23, 52, 52, 52, 45, 23), "Case-I supports changed")
    two_chart = case_i_two_chart_input(case_i)
    require(
        tuple((value.degree(), len(value.terms())) for value in two_chart.hyperplane_conditions)
        == ((5, 18), (6, 27), (5, 26), (7, 38), (6, 37)),
        "the Case-I hyperplane profile changed",
    )
    require(
        tuple((value.degree(), len(value.terms())) for value in two_chart.closed_conditions)
        == ((2, 5), (3, 9), (3, 9), (3, 11), (3, 11)),
        "the Case-I closed-chart profile changed",
    )
    require(
        tuple((value.degree(), len(value.terms())) for value in two_chart.resultants)
        == ((7, 31), (7, 31), (8, 40), (8, 40)),
        "the Case-I open-chart profile changed",
    )
    require(
        tuple((value.degree(), len(value.terms())) for value in two_chart.open_conditions)
        == ((7, 31), (6, 30), (8, 40), (7, 39)),
        "the Case-I row-reduced open-chart profile changed",
    )
    require(
        tuple(
            (value.degree(), len(value.terms()))
            for value in two_chart.translated_open_conditions
        )
        == ((7, 30), (6, 29), (8, 40), (7, 39)),
        "the Case-I translated open-chart profile changed",
    )
    archived_case_i_data = (
        CODE_DIR.parent / "data" / "case_i_compatibility_data.txt"
    ).read_text(encoding="utf-8")
    require(
        build_compatibility_data(case_i) == archived_case_i_data,
        "the archived Case-I compatibility data are stale",
    )

    structure = exact_case_i_open_structure()
    require(
        (structure.common_quadratic.degree(), len(structure.common_quadratic.terms()))
        == (2, 5),
        "the Case-I common quadratic changed",
    )
    require(
        tuple(
            (value.degree(), len(value.terms()))
            for value in structure.linear_factors
        )
        == ((1, 2), (1, 2), (1, 3), (1, 3)),
        "the Case-I linear-factor profiles changed",
    )
    require(
        bool(structure.first_pair_determinant),
        "the two distinguished Case-I linear factors coincide",
    )
    require(
        tuple(
            (value.degree(), len(value.terms()))
            for value in (
                structure.normalized_quadratic_equation,
                structure.residual_conditions[0],
                structure.residual_conditions[2],
                structure.residual_conditions[3],
            )
        )
        == ((7, 28), (6, 35), (7, 47), (6, 46)),
        "the Case-I structural terminal profiles changed",
    )
    generated = build_structural_lift_program(
        structure,
        terminal="good_reduction",
    )
    archived = (CODE_DIR / "case_i_structural_good_reduction.sing").read_text(
        encoding="utf-8"
    )
    require(
        generated == archived,
        "the archived structural Case-I good-reduction input is stale",
    )
    generated_lift = build_structural_lift_program(structure)
    archived_lift = (CODE_DIR / "case_i_structural_lift.sing").read_text(
        encoding="utf-8"
    )
    require(
        generated_lift == archived_lift,
        "the optional structural Case-I lift input is stale",
    )
    require(
        "matrix T=lift(J,ideal(1));" in generated_lift
        and "PASS Case I structural residual identity over QQ(theta)" in generated_lift,
        "the optional structural Case-I lift input lost its direct-lift terminal",
    )
    require(
        "multiplication_rank_mod_67" in generated
        and "PASS Case I structural lucky-reduction full-rank witness" in generated,
        "the structural Case-I good-reduction input lost its full-rank terminal",
    )
    generated_direct_std = build_structural_lift_program(
        structure,
        terminal="direct_std",
    )
    archived_direct_std = (
        CODE_DIR / "case_i_structural_direct_std.sing"
    ).read_text(encoding="utf-8")
    require(
        generated_direct_std == archived_direct_std,
        "the optional structural Case-I direct-standard-basis input is stale",
    )
    require(
        "ideal full_basis=std(J);" in generated_direct_std
        and "PASS Case I structural direct characteristic-zero standard basis {1}"
        in generated_direct_std,
        "the optional structural Case-I direct-standard-basis input lost its terminal",
    )
    require(
        len({generated, generated_direct_std, generated_lift}) == 3,
        "the three structural Case-I terminal programs unexpectedly coincide",
    )
    archived_structural_data = (
        CODE_DIR.parent / "data" / "case_i_structural_data.txt"
    ).read_text(encoding="utf-8")
    require(
        build_structural_data(structure) == archived_structural_data,
        "the archived structural Case-I data are stale",
    )
    digest = hashlib.sha256(archived.encode()).hexdigest()
    print(
        "PASS Case I input: square, two charts, and common-quadratic structural division"
    )
    print(f"case_i_program_sha256={digest}")


def run_singular(executable: Path, script: str, markers: tuple[str, ...]) -> None:
    completed = subprocess.run(
        [str(executable), "-q", script],
        cwd=CODE_DIR,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )
    sys.stdout.write(completed.stdout)
    require(completed.returncode == 0, f"Singular returned {completed.returncode}")
    require("FAIL:" not in completed.stdout, f"{script} reported failure")
    require(
        "error occurred" not in completed.stdout,
        f"{script} contained a Singular parse or runtime error",
    )
    require("\n   ?" not in completed.stdout, f"{script} reported a diagnostic")
    require("// **" not in completed.stdout, f"{script} reported a warning")
    for marker in markers:
        require(marker in completed.stdout, f"{script} omitted marker: {marker}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--singular-executable",
        type=Path,
        help="also rerun the exact Case-I good-reduction certificate",
    )
    parser.add_argument(
        "--include-redundant-first-layer-basis",
        action="store_true",
        help="also run the unnecessary but independent first-layer standard-basis audit",
    )
    parser.add_argument(
        "--include-redundant-case-i-direct-std",
        action="store_true",
        help="also run the direct characteristic-zero Case-I standard-basis audit",
    )
    parser.add_argument(
        "--include-redundant-case-i-lift",
        action="store_true",
        help="also run the unnecessary direct Case-I open-chart lift",
    )
    args = parser.parse_args()

    print(f"python={sys.version.split()[0]}")
    print(f"sympy={sp.__version__}")
    verify_quick_certificates()
    if args.singular_executable:
        require(args.singular_executable.is_file(), "Singular executable not found")
        if args.include_redundant_first_layer_basis:
            run_singular(
                args.singular_executable,
                "first_layer_direct.sing",
                (
                    "PASS a1=1,a7!=0: direct QQ standard basis with quotient dimension 5",
                    "PASS a1=0,a7=1: direct QQ lift identity for the unit ideal",
                ),
            )
        run_singular(
            args.singular_executable,
            "case_i_structural_good_reduction.sing",
            (
                "PASS Case I A1=0 chart: direct characteristic-zero lift identity",
                "PASS Case I structural core: basis=23 quotient=52",
                "PASS Case I lucky reduction: mapped core and specialized ideal have the same 52 standard monomials",
                "PASS Case I multiplication matrix: shape 52 by 52",
                "multiplication_rank_mod_67=52",
                "PASS Case I structural lucky-reduction full-rank witness",
            ),
        )
        if args.include_redundant_case_i_direct_std:
            run_singular(
                args.singular_executable,
                "case_i_structural_direct_std.sing",
                (
                    "PASS Case I A1=0 chart: direct characteristic-zero lift identity",
                    "PASS Case I structural core: basis=23 quotient=52",
                    "PASS Case I structural direct characteristic-zero standard basis {1}",
                ),
            )
        if args.include_redundant_case_i_lift:
            run_singular(
                args.singular_executable,
                "case_i_structural_lift.sing",
                (
                    "PASS Case I A1=0 chart: direct characteristic-zero lift identity",
                    "PASS Case I structural core: basis=23 quotient=52",
                    "PASS Case I structural residual identity over QQ(theta)",
                ),
            )


if __name__ == "__main__":
    main()
