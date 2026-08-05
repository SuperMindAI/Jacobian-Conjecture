"""Reconstruct and verify the short Case-I open-chart identity.

Finite fields are used only to discover the coefficients of four multipliers.
The script accepts a reconstruction only after the literal identity

    E2*S2 + E3*S3 + E4*S4 + E5*S5 = xi

has been expanded over ``QQ(theta)`` and found to be exact.  Thus no modular
standard-basis assertion is promoted to a characteristic-zero conclusion.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from typing import Any

import sympy as sp
from sympy.polys.domains import QQ

from case_i import exact_case_i_probe_height_reduced
from generate_case_i_lift import (
    _height_normalize,
    _number_field_coefficient,
    _parameter_polynomial,
    case_i_two_chart_input,
)


THETA = sp.Symbol("theta")
W, R, XI = sp.symbols("w r xi")
MINPOLY = THETA**5 - THETA**4 - 9 * THETA**3 + THETA**2 + 24 * THETA - 18
EXPECTED_TERM_COUNTS = (124, 133, 103, 112)

if hasattr(sys, "set_int_max_str_digits"):
    # CRT checkpoints legitimately exceed Python's defensive decimal-string
    # limit once several hundred 29-bit primes have been accumulated.
    sys.set_int_max_str_digits(0)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def modular_program(prime: int, input_expressions: tuple[str, ...]) -> str:
    """Return a parseable modular ``liftstd`` program for the xi column."""

    lines = [
        f"ring R_open=({prime},theta),(w,r,xi),dp;",
        "minpoly=theta^5-theta^4-9*theta^3+theta^2+24*theta-18;",
        "ideal I_open=" + ",".join(input_expressions) + ";",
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
        '  print("FAIL: modular basis omitted xi");',
        "  exit(1);",
        "}",
        "for (j=1;j<=nrows(T_open);j=j+1)",
        "{",
        '  print("MULT_BEGIN_"+string(j));',
        "  print(T_open[j,target]);",
        '  print("MULT_END_"+string(j));',
        "}",
        "quit;",
        "",
    ]
    return "\n".join(lines)


def parse_multiplier(text: str, prime: int) -> dict[tuple[int, int, int], tuple[int, ...]]:
    """Parse one Singular multiplier into power-basis residue vectors."""

    expression = sp.sympify(text.strip().replace("^", "**"), locals={
        "theta": THETA,
        "w": W,
        "r": R,
        "xi": XI,
    })
    polynomial = sp.Poly(expression, W, R, XI, THETA, modulus=prime)
    coefficients: dict[tuple[int, int, int], list[int]] = {}
    for monomial, coefficient in polynomial.terms():
        variable_monomial = monomial[:3]
        theta_degree = monomial[3]
        require(theta_degree < 5, "a modular coefficient escaped the power basis")
        vector = coefficients.setdefault(variable_monomial, [0] * 5)
        vector[theta_degree] = int(coefficient) % prime
    return {monomial: tuple(vector) for monomial, vector in coefficients.items()}


def run_modular_lift(
    singular: Path,
    prime: int,
    input_expressions: tuple[str, ...],
) -> tuple[dict[tuple[int, int, int], tuple[int, ...]], ...]:
    """Run one modular lift and return its four sparse multipliers."""

    completed = subprocess.run(
        [str(singular), "-q"],
        input=modular_program(prime, input_expressions),
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )
    require(completed.returncode == 0, f"Singular returned {completed.returncode}")
    require("FAIL:" not in completed.stdout, "the modular lift reported failure")
    require("error occurred" not in completed.stdout, "the modular lift had a runtime error")
    multipliers = []
    for index in range(1, 5):
        match = re.search(
            rf"MULT_BEGIN_{index}\s*(.*?)\s*MULT_END_{index}",
            completed.stdout,
            flags=re.DOTALL,
        )
        require(match is not None, f"modular multiplier {index} was not printed")
        multipliers.append(parse_multiplier(match.group(1), prime))
    return tuple(multipliers)


def flatten_residues(
    multipliers: tuple[dict[tuple[int, int, int], tuple[int, ...]], ...],
    supports: tuple[tuple[tuple[int, int, int], ...], ...],
) -> list[int]:
    """Flatten four sparse power-basis tables in a fixed support order."""

    values: list[int] = []
    for multiplier, support in zip(multipliers, supports):
        require(set(multiplier) == set(support), "the modular multiplier support changed")
        for monomial in support:
            values.extend(multiplier[monomial])
    return values


def combine_crt(
    old: list[int],
    modulus: int,
    new: list[int],
    prime: int,
) -> tuple[list[int], int]:
    """Combine coordinatewise residues modulo coprime moduli."""

    require(len(old) == len(new), "CRT coordinate count changed")
    inverse = pow(modulus, -1, prime)
    combined = [
        value + modulus * (((residue - value) % prime) * inverse % prime)
        for value, residue in zip(old, new)
    ]
    return combined, modulus * prime


def rational_reconstruct(values: list[int], modulus: int) -> list[Any] | None:
    """Attempt symmetric rational reconstruction of every coordinate."""

    bound = math.isqrt(modulus // 2)
    result: list[Any] = []
    for value in values:
        residue = value % modulus
        old_remainder, remainder = modulus, residue
        old_denominator, denominator = 0, 1
        while abs(remainder) > bound:
            quotient = old_remainder // remainder
            old_remainder, remainder = (
                remainder,
                old_remainder - quotient * remainder,
            )
            old_denominator, denominator = (
                denominator,
                old_denominator - quotient * denominator,
            )
        numerator = remainder
        if denominator < 0:
            numerator = -numerator
            denominator = -denominator
        if (
            denominator == 0
            or abs(numerator) > bound
            or denominator > bound
            or math.gcd(numerator, denominator) != 1
            or (numerator - residue * denominator) % modulus
        ):
            return None
        result.append(QQ(numerator, denominator))
    return result


def unflatten_rationals(
    values: list[Any],
    supports: tuple[tuple[tuple[int, int, int], ...], ...],
) -> tuple[dict[tuple[int, int, int], tuple[Any, ...]], ...]:
    """Undo :func:`flatten_residues` after rational reconstruction."""

    cursor = 0
    result = []
    for support in supports:
        multiplier = {}
        for monomial in support:
            multiplier[monomial] = tuple(values[cursor : cursor + 5])
            cursor += 5
        result.append(multiplier)
    require(cursor == len(values), "unused reconstructed coordinates remain")
    return tuple(result)


def field_element(field: Any, coordinates: tuple[Any, ...]) -> Any:
    """Convert ascending theta coordinates to an exact algebraic-field element."""

    expression = sum(
        sp.Rational(value.numerator, value.denominator) * THETA**power
        for power, value in enumerate(coordinates)
    )
    return field.new(sp.Poly(expression, THETA, domain=sp.QQ).rep)


def exact_multipliers(
    reconstructed: tuple[dict[tuple[int, int, int], tuple[Any, ...]], ...],
    ring: Any,
    field: Any,
) -> tuple[Any, ...]:
    """Build exact multipliers in the open-input ring ``K[xi,w,r]``."""

    result = []
    for multiplier in reconstructed:
        terms = {
            # Singular orders the variables as (w,r,xi); the exact input
            # ring inherited from the layer propagation orders them (xi,w,r).
            (monomial[2], monomial[0], monomial[1]): field_element(field, coordinates)
            for monomial, coordinates in multiplier.items()
            if any(coordinates)
        }
        result.append(ring.dtype(terms))
    return tuple(result)


def exact_identity_holds(open_input: tuple[Any, ...], multipliers: tuple[Any, ...]) -> bool:
    """Expand the candidate identity over the quintic number field."""

    ring = open_input[0].ring
    value = sum(
        (generator * multiplier for generator, multiplier in zip(open_input, multipliers)),
        ring.zero,
    )
    return value == ring.gens[0]


def rational_text(value: Any) -> str:
    numerator = int(value.numerator)
    denominator = int(value.denominator)
    return str(numerator) if denominator == 1 else f"{numerator}/{denominator}"


def write_json_certificate(
    path: Path,
    reconstructed: tuple[dict[tuple[int, int, int], tuple[Any, ...]], ...],
    primes: list[int],
    modulus: int,
) -> None:
    payload = {
        "identity": "sum(E_i*Stilde_i, i=2..5) = xi",
        "coefficient_field": "QQ(theta)/(theta^5-theta^4-9theta^3+theta^2+24theta-18)",
        "normalization": "first-layer scale gamma=a6/a7; terminal generators height-normalized",
        "modular_primes": primes,
        "crt_modulus_bits": modulus.bit_length(),
        "multipliers": [
            [
                {
                    "monomial_w_r_xi": list(monomial),
                    "theta_coordinates_ascending": [rational_text(value) for value in coordinates],
                }
                for monomial, coordinates in sorted(multiplier.items(), reverse=True)
            ]
            for multiplier in reconstructed
        ],
    }
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def singular_exact_program(open_input: tuple[Any, ...], multipliers: tuple[Any, ...]) -> str:
    input_expressions = tuple(
        _parameter_polynomial(polynomial, ("xi", "w", "r"))
        for polynomial in open_input
    )
    multiplier_expressions = tuple(
        _parameter_polynomial(polynomial, ("xi", "w", "r"))
        for polynomial in multipliers
    )
    lines = [
        "// Exact Case-I open-chart identity reconstructed modularly and verified over QQ(theta).",
        "ring R=(0,theta),(w,r,xi),dp;",
        "minpoly=theta^5-theta^4-9*theta^3+theta^2+24*theta-18;",
        "ideal I=" + ",".join(input_expressions) + ";",
    ]
    for index, expression in enumerate(multiplier_expressions, 2):
        lines.append(f"poly E{index}={expression};")
    lines.extend(
        (
            "poly check=-xi+I[1]*E2+I[2]*E3+I[3]*E4+I[4]*E5;",
            "if (check!=0)",
            "{",
            '  print("FAIL: reconstructed characteristic-zero xi identity is false");',
            "  exit(1);",
            "}",
            'print("PASS Case I A1!=0 chart: reconstructed exact xi-membership identity");',
            "quit;",
            "",
        )
    )
    return "\n".join(lines)


def save_checkpoint(
    path: Path,
    input_hash: str,
    supports: tuple[tuple[tuple[int, int, int], ...], ...],
    residues: list[int],
    modulus: int,
    primes: list[int],
) -> None:
    payload = {
        "input_hash": input_hash,
        "supports": [[list(monomial) for monomial in support] for support in supports],
        "residues": [str(value) for value in residues],
        "modulus": str(modulus),
        "primes": primes,
    }
    path.write_text(json.dumps(payload, separators=(",", ":")) + "\n", encoding="utf-8")


def load_checkpoint(
    path: Path,
    input_hash: str,
) -> tuple[
    tuple[tuple[tuple[int, int, int], ...], ...],
    list[int],
    int,
    list[int],
]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    require(payload["input_hash"] == input_hash, "checkpoint belongs to another input")
    supports = tuple(
        tuple(tuple(int(value) for value in monomial) for monomial in support)
        for support in payload["supports"]
    )
    residues = [int(value) for value in payload["residues"]]
    modulus = int(payload["modulus"])
    primes = [int(value) for value in payload["primes"]]
    require(len(residues) == sum(map(len, supports)) * 5, "checkpoint coordinate count changed")
    return supports, residues, modulus, primes


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--singular-executable", type=Path, required=True)
    parser.add_argument("--start-prime", type=int, default=500_000_000)
    parser.add_argument("--max-primes", type=int, default=256)
    parser.add_argument("--attempt-every", type=int, default=4)
    parser.add_argument("--checkpoint", type=Path)
    parser.add_argument("--json-output", type=Path, required=True)
    parser.add_argument("--singular-output", type=Path, required=True)
    args = parser.parse_args()

    require(args.singular_executable.is_file(), "Singular executable not found")
    print("building height-reduced Case-I input", flush=True)
    probe = exact_case_i_probe_height_reduced(max_stage=7)
    chart = case_i_two_chart_input(probe)
    open_input = tuple(map(_height_normalize, chart.translated_open_conditions))
    input_expressions = tuple(
        _parameter_polynomial(polynomial, ("xi", "w", "r"))
        for polynomial in open_input
    )
    input_hash = hashlib.sha256("\n".join(input_expressions).encode()).hexdigest()
    print(f"open_input_sha256={input_hash}", flush=True)

    supports: tuple[tuple[tuple[int, int, int], ...], ...] | None = None
    residues: list[int] = []
    modulus = 1
    accepted_primes: list[int] = []
    if args.checkpoint and args.checkpoint.is_file():
        supports, residues, modulus, accepted_primes = load_checkpoint(
            args.checkpoint, input_hash
        )
        require(accepted_primes, "checkpoint has no accepted prime")
        candidate = sp.nextprime(accepted_primes[-1])
        print(
            f"resumed count={len(accepted_primes)} modulus_bits={modulus.bit_length()}",
            flush=True,
        )
    else:
        candidate = sp.nextprime(args.start_prime - 1)

    while len(accepted_primes) < args.max_primes:
        prime = int(candidate)
        candidate = sp.nextprime(prime)
        if not sp.Poly(MINPOLY, THETA, modulus=prime).is_irreducible:
            continue
        try:
            modular = run_modular_lift(args.singular_executable, prime, input_expressions)
        except (AssertionError, ValueError, sp.SympifyError) as error:
            print(f"skip prime={prime}: {error}", flush=True)
            continue
        modular_supports = tuple(tuple(sorted(value, reverse=True)) for value in modular)
        if supports is None:
            require(
                tuple(len(value) for value in modular_supports) == EXPECTED_TERM_COUNTS,
                "the first modular multiplier profile is unexpected",
            )
            supports = modular_supports
            residues = [0] * (sum(map(len, supports)) * 5)
        if modular_supports != supports:
            print(f"skip prime={prime}: multiplier support changed", flush=True)
            continue
        flattened = flatten_residues(modular, supports)
        residues, modulus = combine_crt(residues, modulus, flattened, prime)
        accepted_primes.append(prime)
        print(
            f"accepted prime={prime} count={len(accepted_primes)} "
            f"modulus_bits={modulus.bit_length()}",
            flush=True,
        )

        if args.checkpoint and (
            len(accepted_primes) == 1
            or len(accepted_primes) % args.attempt_every == 0
        ):
            save_checkpoint(
                args.checkpoint,
                input_hash,
                supports,
                residues,
                modulus,
                accepted_primes,
            )

        if len(accepted_primes) % args.attempt_every:
            continue
        rationals = rational_reconstruct(residues, modulus)
        if rationals is None:
            print("reconstruction incomplete", flush=True)
            continue
        reconstructed = unflatten_rationals(rationals, supports)
        multipliers = exact_multipliers(reconstructed, open_input[0].ring, probe.field)
        print("testing reconstructed identity over QQ(theta)", flush=True)
        if not exact_identity_holds(open_input, multipliers):
            print("candidate failed exact identity; collecting more primes", flush=True)
            continue

        print("PASS exact reconstructed Case-I xi-membership identity", flush=True)
        for index, multiplier in enumerate(multipliers, 2):
            print(
                f"E{index}_degree={multiplier.degree()} terms={len(multiplier.terms())}",
                flush=True,
            )
        write_json_certificate(args.json_output, reconstructed, accepted_primes, modulus)
        program = singular_exact_program(open_input, multipliers)
        args.singular_output.write_text(program, encoding="utf-8")
        print(f"exact_program_sha256={hashlib.sha256(program.encode()).hexdigest()}")
        print(f"exact_program_characters={len(program)}")
        return

    raise RuntimeError("the prime budget ended before exact reconstruction succeeded")


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"FAIL: {error}", file=sys.stderr, flush=True)
        raise
