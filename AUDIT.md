# Proof audit

## Source manuscripts

The starting manuscripts were the revised 18-page genus-three paper and the revised 19-page paper for genus at least four. The SHA-256 digests below identify the original reproduction archives downloaded from the two research conversations.

| Archive | SHA-256 |
|---|---|
| `genus_three_rh_reproducibility.zip` | `ac742ebd3c1d775a66a04c75aecfcaa01520181953b022a4c7a979a0939a8c45` |
| `higher_genus_all_ranks_proof_package.zip` | `11ce132de791f50f595d33005c1b4079d068854b5d5e18e6e2d673e85fb08c6b` |

The original genus-three programs reproduced 28 analytic comparisons and 7,023 sextics. The two higher-genus programs reproduced the eleven finite-rank comparisons at genus four and field order two. These are checks on the source arguments. The current paper uses its own smaller set of boundary cases.

## Geometric normalization and low ranks

- Weng and Zagier's completed geometric zeta and composition formula give the factor $q^{-(g-1)k}$ after removal of $T^{-(g-1)}$. The constant term $s_n\sigma_{n-1}$ comes from the cut $k=0$ and includes all signed compositions in that cut. The proofs use the joint geometric identification credited to Mozgovoy, Reineke, Weng and Zagier. [Weng and Zagier, Theorems 1–2 and (2), (4), (5)](https://doi.org/10.1073/pnas.1912501117) · [Mozgovoy and Reineke, Theorem 7.2](https://doi.org/10.5802/jep.6)
- In rank two the reflection has degree $2g+1$ with zero interior winding. In rank three the half-sum has one interior zero in the analytic range. The reflected polynomial has degree $2g+2$ and the two forced off-circle zeros exhaust the remaining degree. The rank-four proof uses the corresponding count in degree $2g+3$. Counting distinct boundary crossings before division establishes simplicity.
- The smooth Hermitian quartic over the field of nine elements has 28 rational points and ordinary numerator $(1+3T)^6$. In the normalization used in Section 3 the cleared half-sum changes sign between $1/81$ and $2/81$, with no denominator pole in the open interval. This contradicts the half-sum zero location in Propositions 4.1 and 4.8 of Weng's preprint. The paper independently proves rank-three RH and simplicity. The example also shows why the simplicity conclusion starts at rank two. [Weng, Section 4](https://arxiv.org/abs/2201.03703v1)
- At genus four and field order two, the rank-three bound uses inclusion of rational points in the quadratic extension and concavity of a logarithmic quotient. The rank-four Rouché bound extends to genus three in every field of order at least three. These leave a single common genus and field for enumeration.

## Uniform bounds and finite computations

The logarithmic field derivative of each interior bound is negative on the three ranges in Section 5. The proof accounts separately for the increasing numerator factors, the explicit power of $q$, the outer mass, and each critical denominator. Genus monotonicity already holds at genus three. The proof establishes positivity of the normalizing denominator before dividing by it.

| Check in this version | Result |
|---|---|
| Rational interval evaluation of the phase estimates | All 17 boundary comparisons passed. The rank-20 analytic tail bound is $445859375/1019215872<1/2$, and both bounding terms decrease at each subsequent rank. |
| Independent exact quadratic-field evaluation | Passed all 17 comparisons by directly enumerating 262,143 compositions at $(g,q)=(3,2)$ and 31 at each of the other two boundary pairs. |
| Exceptional genus-three inputs | Exactly 215 integral ordinary Weil polynomials over the field of order two. All 860 interpolated sextics in ranks 3–6 passed five strict rational inequalities. Actual curves are included by the ordinary Weil theorem. |
| Independent coefficient calculation | All 860 coefficient triples from Taylor expansion at zero agree exactly with interpolation at three negative arguments. The rank-three reflected-polynomial calculation also passes on all 215 inputs. |

The angular bound controls the error throughout each phase interval containing a zero. The derived-zeta extension uses Weng's recursion. After the first nontrivial rank the effective field parameter is at least four. Subsequent steps use reciprocity, a polynomial numerator, the Weil-circle location of the preceding roots, and the composition formula. The geometric point count and the genus-three exceptional test occur only at field order two. [Weng, Definition 1.1 and Theorems 2.2 and 2.4](https://arxiv.org/abs/2203.11488v1)

## Literature and review status

The manuscript distinguishes Weil's rank-one theorem, Yoshida's rank-two result, and Weng's rank-three statement. The positive-genus consequence invokes Weng–Zagier in genus one and Graham's preprint in genus two. Graham's proof table and Appendix C treat ranks two and three in genus two separately. Shi's earlier genus-two theorem concerns sufficiently high ranks on each fixed curve. [Weng–Zagier](https://doi.org/10.1073/pnas.1912023117) · [Graham, Theorem 1](https://hexagonmath.org/abs/2612.00439v1) · [Shi, Theorem 20](https://arxiv.org/abs/2511.06729v1)

The proofs and checks are the work of AI systems under the contributor's direction. The preprint has had no external referee review or proof-assistant verification.
