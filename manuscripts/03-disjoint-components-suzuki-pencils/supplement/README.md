# Supplement to Paper 3: exact finite certificate

This archive supplies the source, verification entry point, dependency pin,
and expected output for the program-assisted degree-two-through-nine
classification in *Common pencils and Suzuki saturation for affine-disjoint
nonproper components of plane Keller maps*.

## Scope and claim boundary

Only the finite-range theorem in Section 5 is computer assisted.  The
all-degree exclusion theorem in Section 6 is a separate mathematical proof
and does not depend on this archive.  The program therefore reports
`all_degree_source_filling_closed = false` and
`nodal_cubic_support_excluded_all_degrees = false`: these fields delimit the
certificate rather than contradicting the manuscript.  The computation does
not prove the two-dimensional Jacobian conjecture.

## Files

- `code/search/jc2_affine_disjoint_pencil_marked_group_certificate.py`
  implements exact permutation operations, the semidirect-product relations,
  normalized relation-tuple enumeration, and the earlier marked fixtures.
- `code/search/jc2_affine_disjoint_degree8_source_filling_certificate.py`
  provides the normalized relation tuples imported by the final search; it
  also contains independent exact integer-homology calibration routines.
- `code/search/jc2_affine_disjoint_peripheral_actual_invariance_certificate.py`
  exhausts the peripheral-invariant actual-page markings in degrees four and
  eight and performs the degree-nine capacity check.
- `code/verify.py` checks every number used in the manuscript and fails closed
  if the truth-boundary fields are accidentally promoted.
- `output/verification.txt` is the expected concise transcript.
- `requirements.txt` pins the sole non-standard dependency.
- `CHECKSUMS.sha256` authenticates the source, dependency pin, and expected
  output files.

## Mathematical enumeration method

A permutation is an exact tuple of integers.  For each degree, the first
vertical permutation (A) is replaced by one representative of its cycle
type under simultaneous sheet relabelling.  Given a transitive tuple, a
simultaneous intertwiner is determined by the image of one sheet, so at most
(d) candidate intertwiners must be tested.  This proves that normalization
does not discard any isomorphism class.

Every remaining tuple is checked by literal permutation composition against
the four displayed semidirect-product relations.  The generated orbit tests
vertical transitivity.  Fixed rows are computed literally.  Every nonempty
subset of each fixed row is then listed and tested for invariance under the
corresponding peripheral longitude.  Finally the Ferrand--Euler equality and
the two transported-intersection capacities are evaluated as integer
equalities and set intersections.  In degree nine, the maximum number of
actual pages is compared directly with the Euler minimum.

Thus the finite search consists of complete lists of finite sets.  It uses no
randomness, floating-point arithmetic, continuation, external data, or
network access.

## Reproduction

The archived run used CPython 3.13.12 and SymPy 1.14.0.  In a clean virtual
environment, from the `supplement` directory run:

```text
python -m pip install -r requirements.txt
cd code
python verify.py
```

The output must agree line-for-line with `../output/verification.txt`.  The
complete deterministic report is produced by:

```text
python -m search.jc2_affine_disjoint_peripheral_actual_invariance_certificate
```

From the `supplement` directory, verify the archived bytes with:

```text
shasum -a 256 -c CHECKSUMS.sha256
```

The final-layer diagnostic report required about 1.8 seconds on the reference
machine.  The verification entry point, which also reruns every prior
degree-two-through-nine relation search, required about 24 seconds.  Runtime is
not part of the certificate.

## Human reimplementation checklist

1. list partitions of (d) and choose a canonical permutation of each cycle
   type for (A);
2. list the remaining permutations and test the four presentation relations;
3. quotient only by explicitly reconstructed simultaneous intertwiners;
4. test the generated orbit for transitivity;
5. list every nonempty subset of the two fixed rows;
6. test longitude invariance and the integer/set-theoretic Euler conditions;
7. recover the four, eight, and nine degree rows printed by `verify.py`.

This is sufficient to audit the finite theorem without trusting this
particular implementation.
