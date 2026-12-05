# Proof and certificate audit

The unified paper proves the canonical half-sum count first in positive genus. The proof applies the winding lemma only after obtaining the count. The projective line has a separate constant-numerator argument. All six verification programs can be run from this directory using the commands in README.md.

## Which results the proof uses

| Step | Input | Conclusion |
| --- | --- | --- |
| Algebra, Section 2 | Ordinary reciprocity and the signed composition weights | Exact polynomial reflection, cancellation at every internal pole, and a strictly negative central partial residue in even rank |
| Disk count by deformation | Boundary exclusion for all inputs at fixed field, rank and genus | The limiting input gives the interior count. The even central sign puts the one nearby root strictly outside |
| Rank two and genus zero | Direct rank-two cancellation, or the nonzero constant numerator of the projective line | The disk count. The projective-line calculation also proves the full claim when the phase has zero net winding |
| Higher genus, Section 3 | Mass-ratio and contour inequalities with the even central sign | Rouché counts the roots directly in the unbounded parameter ranges |
| Exceptional higher genus, Section 4 | Algebraic reflection, exact signs at the two real endpoints, and definiteness of a Bézout matrix | Boundary exclusion throughout each parameter cube. The full numerator enters here through its polynomial coefficients |
| Genus one, Section 5 | The elliptic mass identities, the trace recurrence and a bound for signed compositions | The trace gives two candidate nonreal boundary points. Uniform estimates and interval evaluation exclude both on the full trace interval |
| Full numerator, Section 2 | The established disk count and polynomial reflection in positive genus | The winding lower bound and the explicit factors exhaust the degree, giving simplicity as well as the circle location |
| Applications, Sections 6 and 7 | The residue and fixed-input mass estimates, or ordinary curve zeta identities | The large-rank central-root asymptotic, the curve result and iteration |

The elliptic trace and mass identities extend to formal inputs by a polynomial identity on the Zariski-dense set supplied by extensions of one explicit elliptic curve. The recurrence gives a strict trace bound directly. The higher-genus rank-four estimate is proved in the manuscript. Neither step requires a higher-rank RH as input.

## Coverage and exact comparisons

- In genus at least two the analytic tail starts at rank 80. The contour program covers ranks 11 through 79 uniformly, and ranks 3 through 10 for fields of order at least four. Over the fields of order two and three, the remaining contour ranges and the two explicit low-rank estimates leave the 15 triples tabulated in Section 4. Rank two is explicit for every field.
- Each real trace occupies an interval and each nonreal trace with its conjugate occupies one ellipse. Taking every possible number of conjugate pairs produces 32 parameter cubes for those 15 triples. Interpolation uses exact rational inverses at integer nodes, a proved degree bound and a common positive scale.
- The half-sum certificate checks both real endpoints on each of the 32 original cubes. It compares integer squares with their signs fixed first. The Bézout test certifies 77 terminal cubes, with maximum subdivision depth five. Each control matrix is definite with a common sign on the box. Every common real zero would give an isotropic vector, even after pseudo-division. Zero leading coefficients on the boundary are allowed.
- A second use of the trace coefficients gives alternating signs on 1,864 terminal cubes, with maximum depth 15, proving the full-numerator assertion directly there. The endpoint test uses the trace coefficient constructor from this program. It does not invoke the alternating-sign test. Direct rational evaluations cross-check both the trace polynomial and the projection of the canonical half.
- In genus one the large-field bound starts at 64 and the all-field rank bound starts at 160. The program enumerates every smaller prime power and every rank from 3 through 159. For 210 field/rank pairs it encloses the whole real trace interval by dyadic subdivision using 400-bit outward-rounded balls. The largest interval-tested rank is 111. The other pairs satisfy the uniform inequality. Interval acceptance requires a finite enclosure excluding zero.
- The original exact examples check four rational inputs at field order four and ranks 2 through 10. At ranks 10 and 12 the program isolates the central root on an exact rational interval by sign and root count.
- The independent audit uses only the Python standard library. It interpolates in the original variable at negative integers and tests additional arguments, checks all partial residues including their even central sign, compares the two low-rank closed forms, and runs an integer Schur recursion at squared radius 1/Q. It checks 64 inputs with field orders two and three, genera zero through three and ranks two through nine. These sample checks supplement the whole-family certificates.

## Sources and scope

The geometric translation uses Weng and Zagier, Theorems 1–2 and equations (2), (4), (5), together with Mozgovoy and Reineke, Theorem 7.2. The genus-one identities use Weng and Zagier’s elliptic paper, equations (39), (54) and Proposition 14. The open annulus for actual curves uses ordinary rationality, reciprocity, point counts over extensions and the positive Jacobian order. The paper identifies the group-zeta interpretation for the maximal parabolic of block type (n−1,1) in SL(n).

The certificates verify the finite inequalities described in the paper. The reductions to those inequalities, the arguments in unbounded ranges and the translation to curve zeta functions are mathematical proofs in the manuscript. Verification was internal and AI-assisted. No part has been checked and understood by a human.
