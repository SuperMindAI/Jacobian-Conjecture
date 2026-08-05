# Projection potentials and LL rigidity

This directory is the self-contained source package for *Projection
potentials and Lyashko--Looijenga rigidity for plane Keller maps*.

The paper proves the all-direction projection-potential identities, their
inertia-hypergraph interpretation, exclusion of the zero-potential wall, and
the bounded consequence \(b_1\geq 9\).  It does not control the remaining
positive-potential sector and does not prove the two-dimensional Jacobian
conjecture.

Build the manuscript with:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```

The `supplement/` directory contains the exact finite integer and Hurwitz
certificates used in the paper, together with a fail-closed verification
entry point and recorded output.
