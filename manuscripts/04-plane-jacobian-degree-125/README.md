# Degree 125 lower bound

This directory is the self-contained source and certificate package for *The
degree of a possible counterexample to the plane Jacobian conjecture is at
least 125*.

The paper starts from the cited Guccione--Guccione--Horruitiner--Valqui
reduction.  It excludes the two remaining Laurent-support configurations by
an exact first-layer classification, a Bézout certificate in one case, and
characteristic-zero plus lucky-reduction certificates in the other.  The
conclusion is a degree lower bound, not a proof of the Jacobian conjecture in
arbitrary degree.

Build the manuscript with:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```

The `supplement/` directory contains:

- human-readable certificate derivations;
- exact coefficient data;
- Python verification and reconstruction programs;
- Singular inputs for direct and redundant checks;
- checksums and recorded expected output.

See `supplement/README.md` for the quick fail-closed verification command and
the optional longer Singular replays.  No floating-point arithmetic is used
in the proof certificates.
