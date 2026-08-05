"""Exact one-variable reduction for the open ``(8, 28)`` degree case.

For the case-II Newton polygons in Guccione--Guccione--Horruitiner--Valqui,
put ``t = x*y**2`` and write

``P = y**-2 A(t) + y**-1 C(t) + D(t)`` and
``Q = y**-3 B(t) + y**-2 E(t) + y**-1 F(t) + G(t)``.

The apparent Laurent powers cancel under the polygon valuation bounds.  The
Jacobian equation ``[P,Q] = x**2`` is then equivalent to five polynomial ODEs
in ``t``.  This module keeps that reduction executable over exact SymPy
coefficient domains.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from typing import Iterable, Mapping

import sympy as sp


X, Y, T = sp.symbols("x y t")
_FIRST_LAYER_THETA, _FIRST_LAYER_Z = sp.symbols("theta z")
_FIRST_LAYER_MINIMAL_POLYNOMIAL = (
    _FIRST_LAYER_THETA**5
    - _FIRST_LAYER_THETA**4
    - 9 * _FIRST_LAYER_THETA**3
    + _FIRST_LAYER_THETA**2
    + 24 * _FIRST_LAYER_THETA
    - 18
)


@dataclass(frozen=True)
class CaseIISupportValidation:
    valid: bool
    violations: tuple[str, ...]


@dataclass(frozen=True)
class ReducedFirstLayerCertificate:
    """Exact rational-univariate certificate for the nondegenerate layer.

    The tuple entries are ordered by increasing powers: ``a_coefficients[i]``
    is ``a_i`` in ``a(t)=sum(a_i*t**i)``, and likewise for ``b``.
    Every element is represented in ``QQ[theta]/(minimal_polynomial)``.
    """

    theta: sp.Symbol
    z: sp.Symbol
    minimal_polynomial: sp.Expr
    a_coefficients: tuple[sp.Expr, ...]
    b_coefficients: tuple[sp.Expr, ...]
    a7_eliminant: sp.Expr


_CASE_II_RANGES: tuple[tuple[str, int, int], ...] = (
    ("A", 1, 8),
    ("C", 1, 8),
    ("D", 0, 8),
    ("B", 2, 12),
    ("E", 2, 12),
    ("F", 1, 12),
    ("G", 0, 12),
)


def case_i_support_ranges() -> tuple[dict[int, tuple[int, int]], dict[int, tuple[int, int]]]:
    """Return the integer ``t``-degree slices of the two Case-I polygons.

    A layer indexed by ``r`` represents ``y**r * P_r(t)`` with
    ``t=x*y**2``.  The ranges follow by intersecting the polygon with the
    lines ``y-2*x=r``.
    """

    P_ranges = {
        -2: (1, 8),
        -1: (1, 8),
        0: (0, 8),
        **{layer: (0, 8 - layer) for layer in range(1, 9)},
    }
    Q_ranges = {
        -3: (2, 12),
        -2: (2, 12),
        -1: (1, 12),
        0: (0, 12),
        **{layer: (0, 12 - layer) for layer in range(1, 13)},
    }
    return P_ranges, Q_ranges


def layered_jacobian_coefficients(
    P_layers: Mapping[int, sp.Expr],
    Q_layers: Mapping[int, sp.Expr],
) -> dict[int, sp.Expr]:
    """Convolve arbitrary ``t=x*y**2`` layers of a Jacobian bracket.

    For ``y**r*P_r(t)`` and ``y**s*Q_s(t)``, the coefficient at
    ``y**(r+s+1)`` is

    ``s*P_r'(t)*Q_s(t) - r*P_r(t)*Q_s'(t)``.

    The cancellation of the two terms containing ``2*t`` is the structural
    reason the Case-I and Case-II polygon equations remain one-variable ODEs.
    Zero output layers are omitted.
    """

    P = {int(layer): _as_t_polynomial(value).as_expr() for layer, value in P_layers.items()}
    Q = {int(layer): _as_t_polynomial(value).as_expr() for layer, value in Q_layers.items()}
    result: dict[int, sp.Expr] = {}
    for P_layer, P_polynomial in P.items():
        for Q_layer, Q_polynomial in Q.items():
            output_layer = P_layer + Q_layer + 1
            contribution = (
                Q_layer * sp.diff(P_polynomial, T) * Q_polynomial
                - P_layer * P_polynomial * sp.diff(Q_polynomial, T)
            )
            result[output_layer] = sp.expand(
                result.get(output_layer, sp.Integer(0)) + contribution
            )
    return {
        layer: coefficient
        for layer, coefficient in sorted(result.items())
        if coefficient != 0
    }


def reduce_in_first_layer_field(expression: sp.Expr) -> sp.Expr:
    """Return the canonical degree-<5 representative in ``QQ(theta)``.

    The defining relation is
    ``theta**5-theta**4-9*theta**3+theta**2+24*theta-18 = 0``.
    Rational functions of ``theta`` are accepted whenever their denominator
    is invertible modulo this irreducible polynomial.
    """

    expression = sp.cancel(sp.sympify(expression))
    extra_symbols = expression.free_symbols - {_FIRST_LAYER_THETA}
    if extra_symbols:
        extra = ", ".join(sorted(str(symbol) for symbol in extra_symbols))
        raise ValueError(f"expected an element of QQ(theta); found {extra}")

    numerator, denominator = sp.fraction(expression)
    modulus = sp.Poly(
        _FIRST_LAYER_MINIMAL_POLYNOMIAL,
        _FIRST_LAYER_THETA,
        domain=sp.QQ,
    )
    try:
        numerator_poly = sp.Poly(numerator, _FIRST_LAYER_THETA, domain=sp.QQ)
        denominator_poly = sp.Poly(denominator, _FIRST_LAYER_THETA, domain=sp.QQ)
    except sp.PolynomialError as error:
        raise ValueError("expected a rational function of theta over QQ") from error

    try:
        inverse = sp.invert(denominator_poly, modulus)
    except sp.polys.polyerrors.NotInvertible as error:
        raise ZeroDivisionError(
            "denominator vanishes in the reduced first-layer field"
        ) from error
    return sp.cancel((numerator_poly * inverse).rem(modulus).as_expr())


def first_layer_b_coefficients(
    a_coefficients: Iterable[sp.Expr],
) -> tuple[sp.Expr, ...]:
    """Solve the triangular coefficients ``b_0,...,b_10`` of equation (B)."""

    a = tuple(map(sp.sympify, a_coefficients))
    if len(a) != 8:
        raise ValueError("expected a_0,...,a_7")
    if reduce_in_first_layer_field(a[0] - 1) != 0:
        raise ValueError("the normalized recurrence requires a_0=1")

    b: list[sp.Expr] = [sp.Integer(1)]
    for n in range(1, 11):
        known = sum(
            (1 + 2 * n - 5 * i) * a[i] * b[n - i]
            for i in range(1, min(n, 7) + 1)
        )
        b.append(reduce_in_first_layer_field(-known / (1 + 2 * n)))
    return tuple(b)


def first_layer_coefficient_residuals(
    a_coefficients: Iterable[sp.Expr],
    b_coefficients: Iterable[sp.Expr],
) -> tuple[sp.Expr, ...]:
    """Return coefficients 0 through 17 of the normalized first ODE.

    These are the coefficients of
    ``a*b+t*(2*a*b'-3*a'*b)-1``.  Keeping all 18 (including the
    identically dependent top coefficient) makes the executable certificate
    independent of any elimination choices used during discovery.
    """

    a = tuple(map(sp.sympify, a_coefficients))
    b = tuple(map(sp.sympify, b_coefficients))
    if len(a) != 8 or len(b) != 11:
        raise ValueError("expected a_0,...,a_7 and b_0,...,b_10")

    residuals: list[sp.Expr] = []
    for n in range(18):
        coefficient = sum(
            (1 + 2 * n - 5 * i) * a[i] * b[n - i]
            for i in range(max(0, n - 10), min(7, n) + 1)
        )
        residuals.append(sp.expand(coefficient - (1 if n == 0 else 0)))
    return tuple(residuals)


def _theta_element(
    numerators: tuple[int, int, int, int, int],
    denominators: int | tuple[int, int, int, int, int],
) -> sp.Expr:
    if isinstance(denominators, int):
        denominators = (denominators,) * 5
    return sum(
        sp.Rational(numerator, denominator) * _FIRST_LAYER_THETA**power
        for power, (numerator, denominator) in enumerate(
            zip(numerators, denominators)
        )
    )


@lru_cache(maxsize=1)
def reduced_first_layer_certificate() -> ReducedFirstLayerCertificate:
    """Build the exact quintic certificate reconstructed from split primes."""

    a2_denominator = 60579126468209266677769
    a2 = _theta_element(
        (
            21995854318342035856872,
            -2742229351290711013256,
            -3360244772597346816504,
            -154253065727484259228,
            418809822471975137098,
        ),
        a2_denominator,
    )
    a3 = _theta_element(
        (
            1635510328722286423437060473309650,
            -1220092881618319053758934713766350,
            -498122941652355201061029041045126,
            -65066100000769006755330384354433,
            374365193036732452299615172249619,
        ),
        (
            14910235740333931684983450989464603,
            44730707221001795054950352968393809,
            14910235740333931684983450989464603,
            44730707221001795054950352968393809,
            89461414442003590109900705936787618,
        ),
    )
    a4 = _theta_element(
        (
            66525074819558591957485426776764939044080160,
            -77815972204394571050733006338228086642790240,
            -31779038376353857171920266840771937507937472,
            -3645040173438167359452119306514796984237936,
            12031325800491170317288050311672894193170344,
        ),
        (
            3669830563651292540100256702722208474478817361,
            11009491690953877620300770108166625423436452083,
            3669830563651292540100256702722208474478817361,
            11009491690953877620300770108166625423436452083,
            11009491690953877620300770108166625423436452083,
        ),
    )
    a5 = _theta_element(
        (
            842137884750668702706066176509575558276915510448602560,
            -1393089305023341326101503731169007402554240500657083456,
            -566495609296617326274192069380648059960673633880922048,
            -21884986811497614425365702628614300643328352420361312,
            220356462175421378380625887815004988420925234444393104,
        ),
        (
            903249056584503071594417102016234211800722097289832510707,
            2709747169753509214783251306048702635402166291869497532121,
            903249056584503071594417102016234211800722097289832510707,
            2709747169753509214783251306048702635402166291869497532121,
            2709747169753509214783251306048702635402166291869497532121,
        ),
    )
    a6 = _theta_element(
        (
            83046640647735995718626551252622124518887995222265477979935301120,
            -394218252341610062472272889149770072413603292089378836811949722112,
            -128876480071700458416459837515821350438377646849165811585255791616,
            43332103675371085496678393894715846604720335820937131210543111936,
            55057872350765959832218221693654408477973079431726967125080695168,
        ),
        (
            11338071621448898742309871598550685909881895284377132344725930087328059,
            34014214864346696226929614795652057729645685853131397034177790261984177,
            11338071621448898742309871598550685909881895284377132344725930087328059,
            34014214864346696226929614795652057729645685853131397034177790261984177,
            34014214864346696226929614795652057729645685853131397034177790261984177,
        ),
    )
    a7_denominator = (
        8371859941161867903745277395101235008159282172658956966129955110187397607740020499
    )
    a7 = _theta_element(
        (
            -1061660097560505984888428052743328395772595186925822703382390261996369743360,
            -1147480503117329459559469559032440010621155373677598001299071488684277586432,
            202591075191487253066279704680584833671648522781744622412591174825138393600,
            576778635623492600981161194074204333789713810030994166275230731527229263104,
            100616481709763412217826182047058751964806908914440911366009178439992300672,
        ),
        a7_denominator,
    )

    a = tuple(
        reduce_in_first_layer_field(coefficient)
        for coefficient in (sp.Integer(1), sp.Integer(1), a2, a3, a4, a5, a6, a7)
    )
    b = first_layer_b_coefficients(a)

    eliminant_denominator = (
        930206660129096433749475266122359445351031352517661885125550567798599734193335611
    )
    eliminant_numerators = (
        -2419327446396921250927947382299550515503991095316771187749320719639052502144,
        -1237781539078909858338290542300930711454790682861991293593776119332864,
        -344441584702591633271258969281268771087358180440968435133841408,
        -65062739516770841146036374449381894864326252512971587584,
        -5515523528689697521685932802788985662696864088064,
    )
    a7_eliminant = _FIRST_LAYER_Z**5 + sum(
        sp.Rational(numerator, eliminant_denominator)
        * _FIRST_LAYER_Z ** (4 - index)
        for index, numerator in enumerate(eliminant_numerators)
    )

    return ReducedFirstLayerCertificate(
        theta=_FIRST_LAYER_THETA,
        z=_FIRST_LAYER_Z,
        minimal_polynomial=_FIRST_LAYER_MINIMAL_POLYNOMIAL,
        a_coefficients=a,
        b_coefficients=b,
        a7_eliminant=sp.expand(a7_eliminant),
    )


def _as_t_polynomial(expression: sp.Expr) -> sp.Poly:
    expression = sp.cancel(sp.sympify(expression))
    if expression.free_symbols - {T}:
        extra = ", ".join(sorted(str(symbol) for symbol in expression.free_symbols - {T}))
        raise ValueError(f"expected a polynomial in t only; found {extra}")
    try:
        return sp.Poly(expression, T)
    except sp.PolynomialError as error:
        raise ValueError("expected a polynomial in t") from error


def _degree_interval(expression: sp.Expr) -> tuple[int, int] | None:
    polynomial = _as_t_polynomial(expression)
    if polynomial.is_zero:
        return None
    exponents = [monomial[0] for monomial, _ in polynomial.terms()]
    return min(exponents), max(exponents)


def validate_case_ii_supports(
    A: sp.Expr,
    C: sp.Expr,
    D: sp.Expr,
    B: sp.Expr,
    E: sp.Expr,
    F: sp.Expr,
    G: sp.Expr,
) -> CaseIISupportValidation:
    """Check precisely the seven valuation/degree intervals of case II.

    The zero polynomial is allowed in every layer.  This is useful for exact
    boundary tests and for studying degenerations of the full polygon.
    """

    expressions: Iterable[sp.Expr] = (A, C, D, B, E, F, G)
    violations: list[str] = []
    for expression, (name, lower, upper) in zip(expressions, _CASE_II_RANGES):
        interval = _degree_interval(expression)
        if interval is None:
            continue
        actual_lower, actual_upper = interval
        if actual_lower < lower or actual_upper > upper:
            violations.append(
                f"{name}: expected t-degrees {lower}..{upper}, "
                f"got {actual_lower}..{actual_upper}"
            )
    return CaseIISupportValidation(not violations, tuple(violations))


def first_ode_residual(A: sp.Expr, B: sp.Expr) -> sp.Expr:
    """Return ``2*A*B' - 3*A'*B - t**2`` in expanded exact form."""

    return sp.expand(2 * A * sp.diff(B, T) - 3 * sp.diff(A, T) * B - T**2)


def case_ii_ode_residuals(
    A: sp.Expr,
    C: sp.Expr,
    D: sp.Expr,
    B: sp.Expr,
    E: sp.Expr,
    F: sp.Expr,
    G: sp.Expr,
) -> tuple[sp.Expr, sp.Expr, sp.Expr, sp.Expr, sp.Expr]:
    """Return the five exact ODE residuals equivalent to ``[P,Q]=x**2``."""

    derivative = lambda polynomial: sp.diff(polynomial, T)
    residuals = (
        first_ode_residual(A, B),
        2 * (A * derivative(E) - derivative(A) * E)
        + C * derivative(B)
        - 3 * derivative(C) * B,
        2 * A * derivative(F)
        - derivative(A) * F
        + C * derivative(E)
        - 2 * derivative(C) * E
        - 3 * derivative(D) * B,
        2 * A * derivative(G)
        + C * derivative(F)
        - derivative(C) * F
        - 2 * derivative(D) * E,
        C * derivative(G) - derivative(D) * F,
    )
    return tuple(sp.expand(residual) for residual in residuals)


def _xy_layer(y_power: int, polynomial: sp.Expr) -> sp.Expr:
    return sp.expand(Y**y_power * sp.sympify(polynomial).subs(T, X * Y**2))


def layered_components(
    P_layers: Mapping[int, sp.Expr],
    Q_layers: Mapping[int, sp.Expr],
) -> tuple[sp.Expr, sp.Expr]:
    """Lift two dictionaries of one-variable layers back to ``x,y``."""

    P = sum(
        (_xy_layer(layer, polynomial) for layer, polynomial in P_layers.items()),
        sp.Integer(0),
    )
    Q = sum(
        (_xy_layer(layer, polynomial) for layer, polynomial in Q_layers.items()),
        sp.Integer(0),
    )
    return sp.expand(P), sp.expand(Q)


def case_ii_components(
    A: sp.Expr,
    C: sp.Expr,
    D: sp.Expr,
    B: sp.Expr,
    E: sp.Expr,
    F: sp.Expr,
    G: sp.Expr,
) -> tuple[sp.Expr, sp.Expr]:
    """Lift the seven one-variable layers back to the two components."""

    return layered_components(
        {-2: A, -1: C, 0: D},
        {-3: B, -2: E, -1: F, 0: G},
    )


def case_ii_jacobian_decomposition(
    A: sp.Expr,
    C: sp.Expr,
    D: sp.Expr,
    B: sp.Expr,
    E: sp.Expr,
    F: sp.Expr,
    G: sp.Expr,
) -> sp.Expr:
    """Reconstruct the full Jacobian from its five ``y``-layers."""

    r0, r1, r2, r3, r4 = case_ii_ode_residuals(A, C, D, B, E, F, G)
    in_t_y = (
        (r0 + T**2) * Y**-4
        + r1 * Y**-3
        + r2 * Y**-2
        + r3 * Y**-1
        + r4
    )
    return sp.expand(in_t_y.subs(T, X * Y**2))
