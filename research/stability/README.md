# Stability of Weng's composition formula

## Canonical half-sum

[Disk-count proof (PDF)](half-sum.pdf) · [TeX source](half-sum.tex) · [Higher-genus certificate](check_half_families.py) · [Genus-one certificate](check_half_elliptic.py)

For every prime power $q$, genus $g\ge0$, real reciprocal input with inverse roots in $1<|\omega|<q$, and rank $n\ge2$, the canonical cleared half-sum has exactly $\lfloor(n-1)/2\rfloor$ zeros in the open unit disk and none on its boundary. At even rank the central-residue sign fixes which side of the unit circle contains the root near the limiting input. The proof uses the full-numerator theorem below to locate possible boundary zeros.

## Full numerator

[All-rank proof (PDF)](all-ranks.pdf) · [TeX source](all-ranks.tex) · [Contour certificate](check_contours.py) · [Bernstein family certificate](check_families.py)

For every prime power $q$ and every rank $n\ge2$, Weng’s composition takes a real $q$-reciprocal polynomial of degree $2g$ with inverse roots in $1<|\omega|<q$ to a numerator with $2g$ distinct zeros of modulus $q^{-n/2}$. This includes inputs with nonreal off-circle quartets. After normalization the output satisfies the input hypothesis for base $q^n$, so the result iterates.

The proof combines a bound uniform in rank, genus and field size with exact checks of continuous parameter families in the small cases over the fields of order 2 and 3. In those cases the certificate counts zeros of the full numerator.

## Earlier stability note

[Central residue and eventual disk count (PDF)](stability.pdf) · [TeX source](stability.tex) · [Exact example verifier](check_stability.py)

The first note proves an eventual disk count for fixed formal inputs with positive special-value masses and gives an exact sum of squares for the even-rank central residue. The example verifier checks the full numerator and half-sum and isolates two roots extremely close to the unit circle.

## Reproduce the proofs

Run these commands from this directory. The higher-genus half-sum verifier certifies 77 parameter boxes by exact matrix inequalities. The genus-one verifier uses validated real and complex interval arithmetic. The full-numerator family verifier checks 32 parameterizations, certifying 1,864 subcubes. It also cross-checks the interpolated trace against direct rational evaluations of the composition in every parameterization.

```sh
uv run --with python-flint==0.9.0 python check_half_elliptic.py
uv run --with numpy==2.4.2 --with sympy==1.14.0 --with python-flint==0.9.0 python check_half_families.py
uv run --with python-flint==0.9.0 python check_contours.py
uv run --with numpy==2.4.2 --with sympy==1.14.0 --with python-flint==0.9.0 python check_families.py
uv run --with sympy==1.14.0 --with python-flint==0.9.0 python check_stability.py
latexmk -pdf -halt-on-error -outdir=build half-sum.tex all-ranks.tex stability.tex
```

The proofs and software were developed using AI. They have received no independent human review. The research notes use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
