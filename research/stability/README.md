# An annulus theorem and the canonical half-sum for Weng's higher-rank zeta functions

[Unified paper (PDF)](annulus-and-half-sum.pdf) · [LaTeX source](annulus-and-half-sum.tex) · [Proof and certificate audit](AUDIT.md)

Submitted to Hexagon on December 4, 2026 (Eastern time). [Hexagon 2612.00498v1](https://hexagonmath.org/abs/2612.00498v1) · [Submission receipt](../../submissions/2612.00498v1.json).

For every prime power $q$, every genus $g\ge0$, and every rank $n\ge2$, the canonical cleared half-sum has exactly $\lfloor(n-1)/2\rfloor$ zeros in the open unit disk and none on its boundary. The input is any normalized real $q$-reciprocal polynomial with inverse roots in $1<|\omega|<q$. Reflection then gives $2g$ simple zeros of the full numerator on $|T|=q^{-n/2}$. The paper also determines the asymptotic displacement of the central half-sum root in even rank for fixed positive-mass inputs of genus at least two.

## Reproduce the calculations

Run the following commands from this directory. The first five build the analytic and algebraic certificates and test the examples. The last Python program independently interpolates the rational composition, checks partial residues and low-rank identities, and counts disk roots with an integer Schur recursion. The proof dependencies and coverage of the infinite input class are recorded in the [audit](AUDIT.md).

```sh
uv run --with python-flint==0.9.0 python check_contours.py
uv run --with numpy==2.4.2 --with sympy==1.14.0 --with python-flint==0.9.0 python check_half_families.py
uv run --with python-flint==0.9.0 python check_half_elliptic.py
uv run --with numpy==2.4.2 --with sympy==1.14.0 --with python-flint==0.9.0 python check_families.py
uv run --with sympy==1.14.0 --with python-flint==0.9.0 python check_stability.py
python3 check_composition_audit.py
latexmk -pdf -halt-on-error -outdir=build annulus-and-half-sum.tex
```

The proofs and software were developed with AI. No part has been independently checked and understood by a human. The paper is distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## Certificate-free ranges and the determinant formula

[Follow-up note (PDF)](determinants-and-contours.pdf) · [TeX source](determinants-and-contours.tex) · [Supplementary symbolic cross-check](check_determinants.py)

The follow-up gives a certificate-free proof if the field order is at least 16, the rank is at least 48, or the genus is at least 56. It also handles every field and rank when a reciprocal pair is sufficiently close to the limiting pair, and gives closed positive formulas in elliptic ranks three and four. A Cauchy determinant encodes the signed composition sums. In genus one the cleared blocks have positive real zeros and satisfy a sharp bound at every positive integer shift. The small-field, low-rank cases outside the proved ranges still rely on the unified paper.

Run the supplementary checks and build the follow-up from this directory.

```sh
uv run --with sympy==1.14.0 python check_determinants.py
latexmk -pdf -halt-on-error -outdir=build determinants-and-contours.tex
```

## Boundary cancellation in small fields

[Boundary cancellation paper (PDF)](boundary-cancellation.pdf) · [TeX source](boundary-cancellation.tex) · [Exact algebra cross-check](check_boundary_cancellation.py)

Ranks three and four now have direct proofs for every field and genus. Rank five has a direct proof in genus at least two. In genus one, nested determinants settle every rank for $q\ge3$ and all ranks from ten at $q=2$. Signed composition rows also settle $(q,g,n)=(2,3,6),(2,2,7),(2,2,8)$. Of the original fifteen higher-genus families treated by Bézout matrices, the paper leaves $(2,2,6)$ to that method. Its elliptic argument leaves $q=2$ in ranks five through nine to the interval certificates.

The paper includes a reduction of all mass ratios and shifted numerators to samples of one finite Blaschke product. The supporting script checks the algebra and rational contour bounds; the proofs and the fixed scalar inequalities are in the text.

```sh
uv run --with sympy==1.14.0 python check_boundary_cancellation.py
latexmk -pdf -halt-on-error -outdir=build boundary-cancellation.tex
```

## Exact resultants for the six remaining families

The [resultant calculation](RESULTANTS.md) checks the five elliptic ranks and the genus-two rank-six case directly from the ordered compositions. Both a trace elimination and a full reciprocal resultant exclude boundary roots throughout the open trace domains. These are alternative computational certificates. Other finite contour estimates remain in the full proof.

```sh
uv run --with python-flint==0.9.0 python check_resultants.py --direct
```

## Earlier versions

The three notes preserve the development of the argument. The unified paper above gives the complete proof and the current certificate dependencies.

- [Central residue and large-rank stability](stability.pdf) · [source](stability.tex)
- [All-rank annulus theorem](all-ranks.pdf) · [source](all-ranks.tex)
- [Canonical half-sum](half-sum.pdf) · [source](half-sum.tex)
