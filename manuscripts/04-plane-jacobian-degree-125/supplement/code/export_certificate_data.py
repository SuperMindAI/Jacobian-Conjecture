"""Serialize the surveyable first-layer and Case-II exact proof objects."""

from __future__ import annotations

import argparse
from pathlib import Path

import sympy as sp

from case_ii import exact_case_ii_layer_certificate
from first_layer import reduced_first_layer_certificate


def number_field_element(coefficient: object) -> str:
    values = coefficient.to_list()
    highest_power = len(values) - 1
    terms: list[str] = []
    for index, value in enumerate(values):
        if not value:
            continue
        power = highest_power - index
        factor = f"({value})"
        if power:
            factor += "*theta" + (f"^{power}" if power != 1 else "")
        terms.append(factor)
    return "+".join(terms) if terms else "0"


def ring_polynomial(polynomial: object, names: tuple[str, ...]) -> str:
    terms: list[str] = []
    for monomial, coefficient in sorted(polynomial.terms(), reverse=True):
        factor = "(" + number_field_element(coefficient) + ")"
        for name, power in zip(names, monomial):
            if power:
                factor += "*" + name + (f"^{power}" if power != 1 else "")
        terms.append(factor)
    return "+".join(terms) if terms else "0"


def build_data() -> str:
    first = reduced_first_layer_certificate()
    case_ii = exact_case_ii_layer_certificate()
    lines = [
        "Exact certificate data for the degree-125 theorem",
        "=================================================",
        "",
        "All equalities are in QQ(theta), where",
        "f(theta)=theta^5-theta^4-9*theta^3+theta^2+24*theta-18=0.",
        "",
        "FIRST LAYER",
    ]
    for index, value in enumerate(first.a_coefficients):
        lines.append(f"a{index}={sp.sstr(value)}")
    for index, value in enumerate(first.b_coefficients):
        lines.append(f"b{index}={sp.sstr(value)}")
    lines.extend(("", f"a7_eliminant={sp.sstr(first.a7_eliminant)}", "", "CASE II"))
    for index, condition in enumerate(case_ii.E3_compatibility_conditions, 1):
        lines.append(f"q{index}={ring_polynomial(condition, ('u', 'w'))}")
    lines.extend(
        (
            "",
            "h12=" + ring_polynomial(case_ii.h12, ("u",)),
            "h13=" + ring_polynomial(case_ii.h13, ("u",)),
            "S=" + ring_polynomial(case_ii.bezout_s, ("u",)),
            "T=" + ring_polynomial(case_ii.bezout_t, ("u",)),
            "",
            "Terminal identity: S*h12+T*h13=1.",
            "",
        )
    )
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    text = build_data()
    args.output.write_text(text, encoding="utf-8")
    print(f"certificate_data_characters={len(text)}")


if __name__ == "__main__":
    main()
