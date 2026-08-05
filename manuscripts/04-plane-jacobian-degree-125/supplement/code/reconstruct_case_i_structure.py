"""Reconstruct and exactly verify the structural Case-I residual identity.

Finite fields discover four multipliers for the height-normalized generators
``(G,V2,V4,V5)``.  A candidate is accepted only after direct expansion gives
``sum(E_i*J_i) == 1`` over ``QQ(theta)``.  The modular computations therefore
serve only as coefficient discovery, never as the terminal proof.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

import sympy as sp

from case_i_structure import exact_case_i_open_structure
from generate_case_i_lift import _parameter_polynomial
from reconstruct_case_i_xi import (
    MINPOLY,
    R,
    THETA,
    W,
    XI,
    combine_crt,
    exact_multipliers,
    flatten_residues,
    load_checkpoint,
    rational_reconstruct,
    rational_text,
    require,
    save_checkpoint,
    unflatten_rationals,
)


EXPECTED_TERM_COUNTS = (140, 124, 103, 103)


def modular_program(prime: int, input_expressions: tuple[str, ...]) -> str:
    lines = [
        f"ring R=({prime},theta),(w,r,xi),dp;",
        "minpoly=theta^5-theta^4-9*theta^3+theta^2+24*theta-18;",
        "ideal J=" + ",".join(input_expressions) + ";",
        "matrix T=lift(J,ideal(1));",
        "if ((nrows(T)!=size(J)) || (ncols(T)!=1))",
        "{ print(\"FAIL: residual lift has the wrong shape\"); exit(1); }",
        "poly check=-1; int i;",
        "for (i=1;i<=nrows(T);i=i+1)",
        "{",
        "  check=check+J[i]*T[i,1];",
        "  print(\"MULT_BEGIN_\"+string(i));",
        "  print(T[i,1]);",
        "  print(\"MULT_END_\"+string(i));",
        "}",
        "if (check!=0) { print(\"FAIL: residual modular identity\"); exit(1); }",
        "quit;",
        "",
    ]
    return "\n".join(lines)


def parse_multiplier(text: str, prime: int) -> dict[tuple[int, int, int], tuple[int, ...]]:
    expression = sp.sympify(
        text.strip().replace("^", "**"),
        locals={"theta": THETA, "w": W, "r": R, "xi": XI},
    )
    polynomial = sp.Poly(expression, W, R, XI, THETA, modulus=prime)
    coefficients: dict[tuple[int, int, int], list[int]] = {}
    for monomial, coefficient in polynomial.terms():
        variable_monomial = monomial[:3]
        theta_degree = monomial[3]
        require(theta_degree < 5, "a coefficient escaped the theta power basis")
        vector = coefficients.setdefault(variable_monomial, [0] * 5)
        vector[theta_degree] = int(coefficient) % prime
    return {monomial: tuple(vector) for monomial, vector in coefficients.items()}


def run_modular_lift(
    singular: Path,
    prime: int,
    input_expressions: tuple[str, ...],
) -> tuple[dict[tuple[int, int, int], tuple[int, ...]], ...]:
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
    require("error occurred" not in completed.stdout, "the modular lift had an error")
    result = []
    for index in range(1, 5):
        match = re.search(
            rf"MULT_BEGIN_{index}\s*(.*?)\s*MULT_END_{index}",
            completed.stdout,
            flags=re.DOTALL,
        )
        require(match is not None, f"residual multiplier {index} was not printed")
        result.append(parse_multiplier(match.group(1), prime))
    return tuple(result)


def exact_identity_holds(generators: tuple[object, ...], multipliers: tuple[object, ...]) -> bool:
    ring = generators[0].ring
    value = sum(
        (generator * multiplier for generator, multiplier in zip(generators, multipliers)),
        ring.zero,
    )
    return value == ring.one


def write_json_certificate(
    path: Path,
    reconstructed: tuple[dict[tuple[int, int, int], tuple[object, ...]], ...],
    primes: list[int],
    modulus: int,
) -> None:
    payload = {
        "identity": "E1*G + E2*V2 + E3*V4 + E4*V5 = 1",
        "coefficient_field": "QQ(theta)/(theta^5-theta^4-9theta^3+theta^2+24theta-18)",
        "normalization": "gamma=a6/a7; original and structural generators height-normalized",
        "modular_primes": primes,
        "crt_modulus_bits": modulus.bit_length(),
        "multipliers": [
            [
                {
                    "monomial_w_r_xi": list(monomial),
                    "theta_coordinates_ascending": [
                        rational_text(value) for value in coordinates
                    ],
                }
                for monomial, coordinates in sorted(multiplier.items(), reverse=True)
            ]
            for multiplier in reconstructed
        ],
    }
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def singular_exact_program(generators: tuple[object, ...], multipliers: tuple[object, ...]) -> str:
    generator_expressions = tuple(
        _parameter_polynomial(polynomial, ("xi", "w", "r"))
        for polynomial in generators
    )
    multiplier_expressions = tuple(
        _parameter_polynomial(polynomial, ("xi", "w", "r"))
        for polynomial in multipliers
    )
    lines = [
        "// Reconstructed and literally verified Case-I structural identity.",
        "ring R=(0,theta),(w,r,xi),dp;",
        "minpoly=theta^5-theta^4-9*theta^3+theta^2+24*theta-18;",
        "ideal J=" + ",".join(generator_expressions) + ";",
    ]
    for index, expression in enumerate(multiplier_expressions, 1):
        lines.append(f"poly E{index}={expression};")
    lines.extend(
        (
            "poly check=-1+J[1]*E1+J[2]*E2+J[3]*E3+J[4]*E4;",
            "if (check!=0)",
            "{ print(\"FAIL: structural characteristic-zero identity\"); exit(1); }",
            "print(\"PASS Case I structural residual identity over QQ(theta)\");",
            "quit;",
            "",
        )
    )
    return "\n".join(lines)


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
    print("building exact Case-I structural generators", flush=True)
    structure = exact_case_i_open_structure()
    generators = structure.height_normalized_terminal_conditions
    input_expressions = tuple(
        _parameter_polynomial(polynomial, ("xi", "w", "r"))
        for polynomial in generators
    )
    input_hash = hashlib.sha256("\n".join(input_expressions).encode()).hexdigest()
    print(f"structural_input_sha256={input_hash}", flush=True)

    supports = None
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
                "the structural multiplier profile is unexpected",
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
        multipliers = exact_multipliers(
            reconstructed, generators[0].ring, generators[0].ring.domain
        )
        print("testing structural identity over QQ(theta)", flush=True)
        if not exact_identity_holds(generators, multipliers):
            print("candidate failed exact identity; collecting more primes", flush=True)
            continue

        print("PASS exact reconstructed Case-I structural identity", flush=True)
        for index, multiplier in enumerate(multipliers, 1):
            print(
                f"E{index}_degree={multiplier.degree()} terms={len(multiplier.terms())}",
                flush=True,
            )
        write_json_certificate(args.json_output, reconstructed, accepted_primes, modulus)
        program = singular_exact_program(generators, multipliers)
        args.singular_output.write_text(program, encoding="utf-8")
        print(f"exact_program_sha256={hashlib.sha256(program.encode()).hexdigest()}")
        print(f"exact_program_characters={len(program)}")
        return

    raise RuntimeError("the prime budget ended before exact reconstruction succeeded")


if __name__ == "__main__":
    main()
