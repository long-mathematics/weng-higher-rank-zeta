# The Riemann hypothesis for pure higher-rank zeta functions of curves of genus at least three

Christopher D. Long · [ORCID](https://orcid.org/0009-0002-7614-381X)

[Read the paper (PDF)](output/pdf/weng-higher-rank-zeta.pdf) · [LaTeX source](weng-higher-rank-zeta.tex) · [Proof audit](AUDIT.md)

Submitted to Hexagon on December 4, 2026 (Eastern time). [Submission receipt](submissions/2612.00486v1.json) · [Hexagon 2612.00486v1](https://hexagonmath.org/abs/2612.00486v1).

Let $X$ be a smooth projective geometrically connected curve of genus at least three over a finite field of order $q$. The paper proves that every numerator zero of Weng's pure rank-$n$ zeta function has modulus $q^{-n/2}$. In every rank at least two the zeros are simple. It gives an explicit angular estimate at large rank and extends the result to Weng's iterated derived zeta functions in the same genera.

## Reproduce the exact comparisons

From the repository root, run the following commands with Python 3.9 or later. They require only the standard library.

```sh
python3 verification/verify_phase.py
python3 verification/verify_sextics.py
python3 verification/check_phase_independent.py
python3 verification/check_sextics_independent.py
python3 verification/rank3_crosscheck.py
```

The first two programs certify the inequalities in the paper. The other three check them through ordered-composition enumeration in quadratic fields, Taylor expansion, and the rank-three reflection formula. The analytic estimates covering unbounded genus, field size and rank are in the manuscript.

## Build and provenance

```sh
latexmk -pdf -halt-on-error -outdir=build weng-higher-rank-zeta.tex
```

OpenAI ChatGPT and Codex developed the proofs, text and software under Christopher D. Long's direction. The preprint underwent internal AI audits and exact arithmetic checks. The contributor's Hexagon declaration records that no part has been checked and understood by a human. The manuscript is distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## Follow-up research

[Weng’s derived Riemann hypothesis and the genus-two induction](research/derived-rh/README.md) treats every iterated rank tuple in genus two. Combined with the results in the other genera, it gives the derived Riemann hypothesis for smooth projective geometrically connected curves over finite fields. The working note includes an exact audit of all 7,744 quartics in its finite calculation.

[Extensions of Weng’s higher-rank Riemann hypothesis over finite fields](research/extensions/README.md) examines other maximal parabolics, spectral recovery, Brill–Noether masses, and derived positivity. The working note includes its own proofs and reproducible calculations.

[An annulus theorem and the canonical half-sum for Weng’s higher-rank zeta functions](research/stability/annulus-and-half-sum.pdf) proves the disk count and the full-numerator circle theorem in every genus and every rank at least two for formal annular inputs. The [stability research directory](research/stability/) includes the unified manuscript, proof audit and reproducible certificates.
