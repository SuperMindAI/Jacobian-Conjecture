# One-place curves and page density

This directory is the self-contained source package for *Singularity budgets
for rational one-place curves and plane Keller maps*.

The paper proves the singularity bound \(N\leq 2R+2\) for rational plane
curves with one point and one branch at infinity.  Under the stated
one-component hypothesis for a plane Keller map, it also proves
\((d-3a)R\leq a+1\).  No reduction of arbitrary Keller maps to that hypothesis
is claimed, and the two-dimensional Jacobian conjecture remains open.

Build the manuscript with:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```
