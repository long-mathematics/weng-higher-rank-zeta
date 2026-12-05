# Stability of Weng's composition formula

[Working note (PDF)](stability.pdf) · [TeX source](stability.tex) · [Exact verifier](check_stability.py)

This research line considers formal reciprocal inputs with inverse roots in the open annulus between 1 and the field size. The note proves the fixed-defect disk count in sufficiently large rank for fixed genus at least two and gives an exact central-residue identity at even rank.

From this directory, run the following commands to verify the examples and build the note.

```sh
uv run --with sympy==1.14.0 --with python-flint==0.9.0 python check_stability.py
latexmk -pdf -halt-on-error -outdir=build stability.tex
```

The verifier uses exact arithmetic. Python-FLINT is an optional accelerator. This is an AI-developed research note without external review.
