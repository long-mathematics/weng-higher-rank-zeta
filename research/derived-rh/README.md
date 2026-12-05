# Weng’s derived Riemann hypothesis and the genus-two induction

[Read the proof (PDF)](derived-rh.pdf) · [LaTeX source](derived-rh.tex) · [Verification output](verification/verification.txt)

Weng’s construction starts with the zeta function of a curve over a finite field and applies a sequence of positive ranks. For a tuple with product $d$, the derived Riemann hypothesis says that every numerator zero in $T=q^{-ds}$ has modulus $q^{-d/2}$. This note proves the genus-two induction step, where a later operation can take a quartic with nonintegral rational coefficients as its input. [Weng’s Conjecture 2.2](https://arxiv.org/abs/2203.11488v1)

Graham’s theorem gives the first nontrivial rank in genus two. For the later ranks the note proves a uniform estimate from rank 10, and from rank 4 when the effective field size is at least 64. Ranks 2 and 3 at large field follow by reflection. Together with genus zero, Weng’s elliptic theorem and Corollary 7.2 of the repository’s main paper, this gives the result for every genus. [Graham’s genus-two preprint](https://hexagonmath.org/pdf/2612.00439v1) · [Main paper, Corollary 7.2](../../output/pdf/weng-higher-rank-zeta.pdf)

## Finite calculation

Below effective field size 64 there are ten choices of base field and rank prefix. Pairing these with the possible starting quartics gives 704 indexed inputs. The calculation covers all 5,632 outputs in ranks 2 through 9 and another 2,112 in ranks 10 through 12, where it overlaps the uniform proof.

| Check | Result |
| --- | --- |
| Maximum normalized input trace | $9/10$, within the required bound of 1 |
| Minimum of each of the four root-location margins, in the order of equation (4) | $545/16$, $3007/16$, $95/2$, $3025/4$ |
| Taylor coefficients | Both Python calculations agree on all 7,744 outgoing coefficient pairs |
| Full rational functions | The independent PARI/GP audit checks exact cancellation of the interior denominator factors, positivity of the constant term, reciprocity, and root location by Sturm counts for every outgoing quartic |

## Reproduce the proof and checks

Run these commands from `research/derived-rh/`. The two Python programs use only the standard library (Python 3.9 or later). The independent audit uses PARI/GP and also checks the rational bounds at the endpoints of the two analytic ranges and the symbolic rank-three reflection identity.

```sh
python3 -B verification/verify.py
python3 -B verification/crosscheck.py
gp -fq verification/audit.gp
latexmk -pdf -halt-on-error -outdir=build derived-rh.tex
```

The rebuilt manuscript is written to `build/derived-rh.pdf`. Graham’s first-stage calculation has its own reproduction instructions. Its full certificate replay passed for 43,492 starting inputs across 26 fields. [Graham’s verification programs at the audited revision](https://github.com/6/clank-lab/tree/443c2f9c66d31572c0e6563986e5d04eaea2d652/results/weng-genus-two/checks)

Codex developed the note and performed the computational audit. External mathematical review remains outstanding.
