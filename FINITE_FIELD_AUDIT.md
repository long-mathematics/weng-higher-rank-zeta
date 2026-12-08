# Finite-field Weng audit, December 7, 2026

The starting point was [the merge of the boundary-cancellation paper](https://github.com/long-mathematics/weng-higher-rank-zeta/commit/bcf7d1d01e89fe054c86cbe82760c38b631fd40d). The two submitted papers and all their verification programs are unchanged. The [new calculation](research/stability/RESULTANTS.md) independently excludes half-sum boundary roots in six families over the field of order two.

## Proof review

### Curves and derived ranks

The [geometric proof](weng-higher-rank-zeta.tex) uses the factor $q^{-(g-1)k}$ when removing the completion from cut $k$. Its constant term comes from the entire cut at zero, so the non-singleton error must be bounded before dividing by the signed mass. The low ranks use reflection and count the forced roots separately. In the large-rank phase argument the relative error must be below 2 at the extrema used for odd ranks below 20 and below 1 at the shifted samples used otherwise. In particular $619/500$ at $(g,q,n)=(4,2,5)$ is sufficient. The finite inequalities cover the lower corners after the genus and field monotonicity reductions. The decreasing tail begins at rank 20. See the [original audit](AUDIT.md) for the precise reductions.

In the [genus-two induction](research/derived-rh/derived-rh.tex), normalization can produce nonintegral coefficients. The integral enumeration applies only to ordinary seeds. For effective field order $b<64$, deleting identity entries and requiring $b=q^{\prod n_i}$ leaves ten ordered, nonempty prefixes. The computed trace bound supplies the hypothesis for the rank-10 tail. For $b\ge64$ the Weil bound gives $4\sqrt b\le b+1$ directly, the uniform argument starts at rank four, and the two lower ranks use reflection. The quartic test uses the discriminant, vertex location and both endpoint signs of the trace quadratic. The independent Sturm computation checks the resulting root counts.

### Canonical half and full numerator

The [unified proof](research/stability/annulus-and-half-sum.tex) supersedes the earlier stability, all-ranks and half-sum notes. The [proof dependency table](research/stability/AUDIT.md) separates its analytic estimates from its finite computations.

1. **Polynomiality.** After clearing a cut, the two adjacent poles and the possible extra poles from its composition ends have distinct indices. Grouping the partial residues by last parts gives a symmetric double sum. Reflection cancels the opposing contribution at each internal pole. In rank $2j$ the partial residue at the center is strictly negative by a convergent negative sum of squares. Its last-part polynomial has leading coefficient $v_j>0$. Thus the cleared half has sign $(-1)^{j+1}$ at 1.
2. **Counting.** On the two even-rank comparison contours the model counts differ by one. The central sign places this unique real root on the outer side of 1. When only boundary exclusion is available, the open ellipse of traces permits deformation toward $q+1$. After division by $v_{n-1}$ only the singleton at cut zero survives in the limit. The same sign resolves the limiting central root. Genus zero uses the nonzero constant numerator and its own deformation.
3. **Simplicity.** In positive genus let $D=2g+n-1$ and $b=\lfloor(n-1)/2\rfloor$. The phase $D\theta-2\arg U(e^{i\theta})$ advances by $2\pi(D-2b)$. Continuity gives at least $D-2b$ distinct crossings. The $2b$ forced off-circle factors exhaust the remaining degree. Removing the internal factors, including the single forced central factor in even rank, leaves exactly $2g$ simple circle roots. This reasoning requires the half count first.
4. **Iteration.** The strict input annulus follows for curves from Euler-product convergence, reciprocity and point counts. Simultaneous phase approximation permits at most one inverse root of modulus $q$. Such a root is real and quadratic base extension would contradict positivity of the Jacobian order. Each normalized output at rank $n\ge2$ lies strictly inside the next annulus with base $q^n$. Identity entries preserve the input. A tuple consisting only of ones uses ordinary Weil RH and carries no general simplicity assertion.

### Subsequent results and limits

The [determinant note](research/stability/determinants-and-contours.tex) uses a Cauchy determinant for the signed rows and a positive matrix comparison in genus one. The large-field estimate, the decay per additional reciprocal pair and the large-rank composition bound give separate sufficient ranges $q\ge16$, $g\ge56$ or $n\ge48$. The [cancellation note](research/stability/boundary-cancellation.tex) uses Schwarz–Pick in rank three, a common angular parameter in ranks four and five, and signed rows for $(q,g,n)=(2,3,6),(2,2,7),(2,2,8)$. Together these account for 14 of the 15 original higher-genus exceptional triples. The elliptic determinant estimates leave $q=2$, ranks 5 through 9. The new resultants cover these and $(2,2,6)$ by exact arithmetic. Finite contour checks remain elsewhere. A general certificate-free proof is still open.

The [extensions note](research/extensions/weng-extensions.tex) distinguishes the isotropic-line and Lagrangian parabolics of split $\mathrm{Sp}_4$. For the short node, the genus-at-least-two boundary ratio is bounded by $(q+1)\rho^g/q<1$ with $\rho<4/5$, after a separate small-field residue estimate. The genus-one argument bounds the linear coefficient of the normalized reciprocal quadratic strictly between −2 and 2. The counterexamples use exact Weyl residues and trace counts. A circle theorem for every maximal parabolic would contradict these calculations. For the large-rank spectral expansion, interpolation at $2g+1$ fixed nodes away from 1 transfers the estimate to coefficients before evaluating at the center. The error $O_{q,g}(nr^{2g-2})$ is $o(r^g)$ for $g\ge3$. The derived positivity statements retain the hypotheses in the note, including the rational-point condition in its all-ones case.

## Certificate replay

Run [the repository verifier](verify_all.py) as described in the [README](README.md). The audit used CPython 3.13.18, SymPy 1.14.0, NumPy 2.4.2, python-flint 0.9.0 with FLINT 3.6.0 and PARI/GP 2.17.3.

| Calculation | Reproduced result |
|---|---|
| Geometric paper | 17 phase comparisons by two methods, 215 ordinary inputs, 860 strict sextics with exact Taylor agreement and 215 rank-three reflection checks |
| [Derived calculation](research/derived-rh/verification/verification.txt) | 704 indexed inputs, 5,632 required quartics and 2,112 overlap cases. Maximum normalized input trace $9/10$. Minimum margins $545/16,3007/16,95/2,3025/4$ |
| [Extensions](research/extensions/verification/verification.txt) | All seven scripts reproduced the recorded output, including the opposite signs for the middle node of $\mathrm{SL}_4$ and the off-circle trace counts |
| Higher-genus annulus | 32 parameter cubes for 15 triples, 77 terminal Bézout boxes at maximum depth 5, both endpoints on 32 cubes, 1,864 direct trace boxes at maximum depth 15 |
| Genus-one annulus | 26 prime powers below 64 and ranks 3–159, hence 4,082 pairs. Of these, 210 required interval evaluation. The remaining pairs passed the analytic bounds |
| Additional controls | 64 interpolation, residue and Schur examples, central-root isolation at ranks 10 and 12, determinant identities and boundary inequalities |
| [Resultants](research/stability/RESULTANTS.md) | Seven charts for six families. Both elimination methods gave strictly signed polynomials. All seven seed counts agreed. During review, the literal expansion also matched rational interpolation coefficientwise at $(u,v)=(1,1),(3/7,17/6),(19/3,1/15)$ on each chart |

The verifier checks all 14 per-file SHA-256 entries in the [first](submissions/2612.00486v1.json) and [second](submissions/2612.00498v1.json) receipts. The [second deposit's reproduction instructions](submissions/2612.00498v1-reproduction.json) were reconstructed from the original packaging recipe and source commit and match the deposited digest. For both papers the receipts are the local reference for integrity. All nine TeX sources rebuilt successfully and their extracted PDF text matched the checked-in PDFs after removing whitespace.

## Separate source checks

The following checks need materials outside this repository. They were run separately during the audit and are excluded from `verify_all.py`.

- Both original archives matched the [recorded digests](AUDIT.md). The genus-three archive's `verify_all.py` passed all eight checks, covering 28 analytic comparisons and 7,023 sextics. The higher-genus archive's `certify_ranks_ge5.py`, `independent_certificate.py` and `check_rank_four_audit.py` reproduced eleven finite-rank bounds, 78 rank-four diagnostics and ten direct comparisons.
- At [Graham's pinned genus-two source](https://github.com/6/clank-lab/tree/443c2f9c66d31572c0e6563986e5d04eaea2d652/results/weng-genus-two), `python -B checks/verify.py --full` reproduced the two certificate sets for ranks 2–3 and 4–12. Each replay covered the same 43,492 inputs over 26 fields. The curve controls and rejection tests passed. This dependency belongs to the earlier genus-two route. The unified annulus proof has its own argument.

This was an internal AI-assisted review. The arithmetic checks certify the indicated finite steps. They do not mechanize the analytic proofs or establish external peer review.
