# Supplement to Paper 1: exact finite certificates

This archive supplies the source, verification entry point, and expected
output for the finite calculations used in *Projection potentials and
stratified Lyashko--Looijenga rigidity for plane Keller maps*.

## Scope and claim boundary

The programs certify only the finite integer and permutation statements in
Section 6 and Section 7 of the manuscript.  They do not certify the geometric
reduction to those finite sets, the stratified Lyashko--Looijenga theorem, or
the published generic-degree-at-most-five input.  They construct neither a
Keller map nor a proof of the two-dimensional Jacobian conjecture.

The `b1=7` certificate deliberately reports that three formal scalar packets
remain open at the level of that certificate.  The manuscript disposes of
those packets by separate geometric arguments.  This is not a failed test and
prevents the computation from silently claiming more than it proves.

## Files

- `code/search/jc2_b1_seven_atlas_certificate.py` enumerates the twelve
  integer rows for first Betti number seven, the 576 normalized transitive
  degree-six triples of 3-cycles, the five exact Hurwitz fixed-set counts, and
  the ten conjugacy-reduced triples satisfying the displayed braid-group
  relations.
- `code/search/jc2_b1_eight_infinity_ll_certificate.py` enumerates the twenty
  scalar rows for first Betti number eight and performs the two largest
  infinity-braid searches, of sizes (756^2=571536) and
  (112^3=1404928).
- `code/verify.py` checks every numerical value used by the manuscript and
  exits nonzero on any mismatch.
- `output/verification.txt` is the expected concise verification transcript.
- `CHECKSUMS.sha256` authenticates the source and expected output files.

## Why the searches are exhaustive

All permutations are stored as exact tuples of integers.  For the local
quartic search, simultaneous conjugacy sends the first 3-cycle to a fixed
canonical cycle; every ordered choice of the remaining 3-cycles is then
listed.  The code tests transitivity by computing the generated orbit and
applies the manuscript's displayed Hurwitz action by literal permutation
composition.  Conjugating the first cycle back gives a bijection, so the
normalization loses no simultaneous-conjugacy class.

For each infinity-braid search, the first (e)-cycle is likewise fixed by
simultaneous conjugacy and every remaining (e)-cycle is listed.  The braid
word is applied exactly, fixed tuples are retained, and transitivity is tested
by the generated orbit.  The manuscript proves separately that conjugating
the braid and reversing its orientation do not change the relevant fixed-set
and transitivity counts.

The integer atlases use recursive integer partitions subject to the displayed
equalities and inequalities in the manuscript.  Only permutations of
literally identical component atoms are quotiented.  No random sampling,
floating-point arithmetic, external data, or network access is used.

## Reproduction

The archived run used CPython 3.13.12.  Only the Python standard library is
required.  From the `supplement` directory run:

```text
cd code
python verify.py
```

The output must agree line-for-line with `../output/verification.txt`.  For
the complete diagnostic records, run:

```text
python -m search.jc2_b1_seven_atlas_certificate
python -m search.jc2_b1_eight_infinity_ll_certificate
```

From the `supplement` directory, verify the archived bytes with:

```text
shasum -a 256 -c CHECKSUMS.sha256
```

On the archived reference machine the two diagnostic commands required about
1.6 seconds and 20 seconds, respectively.  Runtimes are not part of the
certificate.

## Human reimplementation checklist

An independent implementation can be written directly from the manuscript:

1. generate (k)-cycles by choosing their support and cyclic ordering;
2. normalize the first cycle under simultaneous relabelling;
3. enumerate the remaining ordered tuple;
4. compose the displayed Hurwitz generators literally;
5. retain fixed tuples and compute the generated sheet orbit;
6. compare the counts and orbit-size histograms printed by the modules.

This gives a short, implementation-independent route for auditing the finite
part of the proof.
