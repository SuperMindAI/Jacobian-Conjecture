# Supplement: exact certificates for the degree-125 theorem

This archive certifies the finite algebra used in *The degree of a possible
counterexample to the plane Jacobian conjecture is at least 125*.

## Scope

The archive checks the first-layer classification and the exact exclusions
of the two residual Newton supports.  It does not reprove the upstream
small-degree and support-reduction theorems of
Guccione--Guccione--Horruitiner--Valqui.  It does not prove the plane
Jacobian conjecture in degree at least 125.

## Mathematical method

The first-layer Hurwitz number is computed exactly from symmetric-group
characters, and its explicit solutions are checked in the exact quintic
field below.
Later layers use
\[
 K=\mathbb Q(\theta),\qquad
 \theta^5-\theta^4-9\theta^3+\theta^2+24\theta-18=0.
\]
Case II terminates with an explicit Bézout identity between two quartics.
For Case I an exact square relation first forces a hyperplane.  The closed
chart of a distinguished linear coefficient terminates with a direct
ideal-membership lift.  On the open chart, all four special-fibre equations
factor as pairwise nonproportional affine-linear forms times one common
quadratic.  Exact division reduces the terminal to four smaller generators.
The first three have a 52-dimensional quotient over \(K\).  Lucky reduction
modulo 67 preserves all 52 standard monomials, and multiplication by the
fourth generator has rank 52 in the special fibre.  Hence its specified
characteristic-zero multiplication determinant is nonzero and the residual
ideal is the unit ideal.

Modular calculations may accelerate discovery, but a finite-field unit ideal
or modular reconstruction marker is not an accepted terminal result.  The
rank calculation above is logically different: good specialization is
checked first, so nonzero reduction certifies nonvanishing of a defined
characteristic-zero determinant.

## Files

- `certificates.tex` compiles the two human-readable certificate
  specifications into a standalone supplementary PDF.
- `case-ii-certificate.tex` states the first-layer and Case-II arithmetic
  contract in mathematical form, including the terminal quartic Bézout
  identity.
- `case-i-certificate.tex` states the nine-equation, square, hyperplane, and
  exhaustive two-chart certificate in mathematical form.
- `code/first_layer.py` derives the universal layer identity, constructs the
  rational first-layer equations, and stores the exact quintic coordinates.
- `code/first_layer_hurwitz.py` computes the exact Frobenius character sum,
  checks symmetric-group column orthogonality, and returns Hurwitz number
  five for the passport in the paper.
- `code/first_layer_direct.sing` is an optional, resource-intensive redundant
  standard-basis audit; it is not a logical input to the theorem.
- `code/case_ii.py` performs the exact E1--E3 row reductions and constructs
  the terminal quartic Bézout identity.
- `code/case_i.py` regenerates the nine Case-I conditions from the universal
  layer recurrence, retaining complete left kernels at every stage.
- `code/generate_case_i_lift.py` verifies the square and two-chart
  derivation and serializes the unreduced chart ideals.
- `code/case_i_structure.py` derives the common quadratic, the four
  affine-linear cofactors, and the exact residual divisions; it serializes
  the closed and structural terminal ideals.
- `code/case_i_structural_good_reduction.sing` is the primary open-chart
  certificate.  It computes the exact 23-element core, checks preservation of
  its 52 standard monomials modulo 67, and verifies multiplication rank 52.
- `code/case_i_structural_direct_std.sing` separately computes the reduced
  standard basis of the same four-generator ideal over the quintic field and
  checks that it is exactly `{1}`.  It is a redundant, resource-intensive
  audit rather than a logical input to the theorem.
- `code/case_i_structural_lift.sing` computes a direct open-chart lift over
  the quintic field.  It is retained as an optional, resource-intensive
  redundant audit and is not a logical input to the theorem.
- `code/case_i_direct_lift.sing` is retained only as the earlier unreduced
  inverse-chart input.  It is not invoked by the verifier and is not a
  logical input to the theorem.
- `data/case_i_compatibility_data.txt` lists the nine Case-I conditions and
  both terminal chart ideals in the original first-layer normalization.  It
  is retained as an independent trace of the preconditioning step.
- `data/case_i_structural_data.txt` lists the height-reduced closed ideal,
  all nine height-reduced compatibility equations, four open equations,
  common quadratic, affine-linear factors, one nonzero coefficient-minor
  witness for each of their six pairs, residual generators, and every terminal
  normalization divisor as exact sparse power-basis tables.
- `code/export_certificate_data.py` regenerates the surveyable first-layer
  coordinates and Case-II proof objects in
  `data/exact_certificate_data.txt`.
- `code/verify.py` is the fail-closed entry point for all shorter exact checks
  and, when requested, the two direct Singular computations.
- `output/verification_quick.txt` records the concise short-check transcript;
  `output/verification_singular.txt` records the primary Singular replay plus
  the redundant direct characteristic-zero standard-basis replay.
- `requirements.txt` pins the sole nonstandard Python dependency, and
  `CHECKSUMS.sha256` authenticates every source, data, and output file.

## Reproduction

In a clean environment, from the `supplement` directory run:

```text
latexmk -pdf -interaction=nonstopmode -halt-on-error certificates.tex
python -m pip install -r requirements.txt
cd code
python verify.py
```

The concise output must equal `../output/verification_quick.txt`.  To replay
the primary Singular certificate (including the closed-chart direct
characteristic-zero identity and the open-chart good-reduction witness), run

```text
python verify.py --singular-executable /path/to/Singular
```

A relocatable or nonstandard Singular installation may not discover its
library directory automatically.  In that case set `SINGULARPATH` to the
installation's `share/singular/LIB` directory before running the same
command.  The path is an environment setting only; it is not part of the
certificate.

The archived reference run used Python 3.13.12, SymPy 1.14.0, and Singular
4.4.1.  These versions are recorded for reproducibility; the mathematical
checks use only exact operations specified below.

The invariant terminal markers are

```text
PASS Case I A1=0 chart: direct characteristic-zero lift identity
PASS Case I structural core: basis=23 quotient=52
PASS Case I lucky reduction: mapped core and specialized ideal have the same 52 standard monomials
PASS Case I multiplication matrix: shape 52 by 52
multiplication_rank_mod_67=52
PASS Case I structural lucky-reduction full-rank witness
```

To additionally run the unnecessary first-layer standard-basis audit, append
`--include-redundant-first-layer-basis`.  The optional Case-I direct lift may
require several hours on one core; append
`--include-redundant-case-i-lift` to invoke it.  To replay the independent
direct characteristic-zero standard basis of the final four-generator ideal,
append `--include-redundant-case-i-direct-std`; its required success marker is

```text
PASS Case I structural direct characteristic-zero standard basis {1}
```

Runtime and intermediate protocol output are not part of the certificate.

Each success marker is guarded by a literal remainder, standard-monomial, or
matrix-rank check.  Singular's top-level ERROR command stops a failing script but may
return shell status zero; the Python entry point therefore treats every
FAIL diagnostic, parser/runtime-error diagnostic, missing success marker, and
nonzero subprocess status as a failure and itself exits nonzero.  From the
supplement directory, authenticate the archive with

```text
shasum -a 256 -c CHECKSUMS.sha256
```

## Human audit

A verifier may ignore the implementation and reconstruct every input from
the manuscript's layer-convolution formula.  The decisive objects are:

1. the first-layer Belyi passport and exact Hurwitz character table;
2. the six first-layer tail coefficients and quintic power-basis
   representation;
3. seven Case-II compatibility equations and their two quartic eliminants;
4. nine Case-I compatibility equations and their square/hyperplane
   reduction;
5. the Case-I closed-chart unit identity, common-quadratic divisions,
   lucky-specialization comparison, and structural full-rank witness.

For Case I, an independent implementation should form the integer polygon
slices, use the displayed formula for (L_m), select pivot minors over the
quintic field, and pair every right-hand side with a complete left-kernel
basis.  The resulting rank profile, degrees, support sizes, and nine literal
polynomials can then be compared with the archive before checking the square
relation, the four special-fibre factorizations, the four exact divisions,
the closed unit identity, and the open full-rank witness.  This separates
mathematical input generation from the terminal Gröbner calculations.
