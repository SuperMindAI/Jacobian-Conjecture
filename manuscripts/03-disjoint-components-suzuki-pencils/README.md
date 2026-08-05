# Disjoint components and Suzuki pencils

This directory is the self-contained source package for *Common pencils and
Suzuki saturation for affine-disjoint nonproper components of plane Keller
maps*.

The paper proves the common-pencil and Suzuki-saturation structure for an
affine-disjoint pair, derives the all-degree exclusion for its exact clean
nodal-cubic support, and retains an independent finite calibration through
degree nine.  It does not prove that every hypothetical counterexample has
such a pair, so the two-dimensional Jacobian conjecture remains open.

Build the manuscript with:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```

The `supplement/` directory contains the reproducibility archive for the
finite classification.  Its `verify.py` entry point checks the archived
certificates and expected invariants.
