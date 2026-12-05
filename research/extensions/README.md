# Extensions of Weng’s higher-rank Riemann hypothesis over finite fields

[Working note (PDF)](weng-extensions.pdf) · [LaTeX source](weng-extensions.tex) · [Verification output](verification/verification.txt)

This follow-up studies which maximal parabolics satisfy the circle theorem, how much information the geometric higher-rank zeros retain about the curve, and what the mass formulas imply about sections of bundles. It includes a proof for the isotropic-line parabolic of split Sp₄ and explicit counterexamples for its Lagrangian parabolic and other marked groups.

The note records its dependence on the [geometric RH preprint](../../README.md). The group calculations use the ordinary Weil theorem and the defining Weyl periods. This is an AI-developed working note with internal exact checks and no human or external review recorded.

## Reproduce the results

From this directory, compile the note and run all seven verification programs with the following commands.

```sh
latexmk -pdf -halt-on-error -outdir=build weng-extensions.tex
uv run --with sympy==1.14.0 --with python-flint==0.9.0 python verification/run_checks.py
```

Alternatively, run `python verification/run_checks.py` in an environment with SymPy installed. Python-FLINT accelerates the symbolic calculation. The middle-parabolic sign check for SL₄ runs on its own using only the standard library.

```sh
python verification/check_sl4_middle.py
```
