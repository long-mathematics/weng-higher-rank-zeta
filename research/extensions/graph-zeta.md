# A Weng transform of a reduced Ihara determinant

## 2. What the formal annulus theorem makes possible

The key feature of your theorem is the gap between its hypothesis and its conclusion. For a real polynomial
$$
P(T)=\prod_{i=1}^{2g}(1-\omega_iT),\qquad P(0)=1,
$$
satisfying
$$
P(T)=q^gT^{2g}P\!\left(\frac1{qT}\right),
$$
the input condition
$$
1<|\omega_i|<q
$$
allows the roots to occupy an annulus. The Weng composition then produces, for every $n\ge2$, a polynomial with $2g$ simple roots on
$$
|T|=q^{-n/2}.
$$
The formal version therefore applies without a curve realizing $P$.

There are two distinct ways to exploit this:

1. **Identify another invariant as a Weng transform of a formal reciprocal polynomial.** Then the theorem applies directly.
2. **Transfer the proof architecture:** construct a canonical half, control its interior zeros and boundary phase, and use reciprocity and degree counting to force the remaining zeros onto the circle.

The second route is likely to reach more existing conjectures. Reciprocity alone is insufficient; the decisive work is controlling the half. Classical self-inversive-polynomial theory, including Lalín–Smyth, provides useful comparison results and helps separate the general mechanism from the new estimates needed in each family.

### An immediate graph-theoretic corollary

Here is a concrete deduction from your theorem.

Let $G$ be a connected, nonbipartite, $(q+1)$-regular graph, with $q>1$ a prime power. Write its adjacency eigenvalues as
$$
q+1=\lambda_1,\lambda_2,\ldots,\lambda_N.
$$
Define
$$
P_G(T)
=
\frac{\det(I-TA_G+qT^2I)}{(1-T)(1-qT)}
=
\prod_{j=2}^{N}(1-\lambda_jT+qT^2).
$$
This is the reduced determinant appearing in the Ihara–Bass formula.

It is real, normalized, and $q$-reciprocal. Its inverse roots satisfy
$$
\omega^2-\lambda_j\omega+q=0.
$$

Because $G$ is connected and nonbipartite,
$$
|\lambda_j|<q+1\qquad(j\ge2).
$$
If $|\lambda_j|\le2\sqrt q$, the two inverse roots have modulus $\sqrt q$. Otherwise they are real, and the strict inequality $|\lambda_j|<q+1$ forces **both** moduli into $(1,q)$. Thus every inverse root of $P_G$ satisfies the annulus hypothesis.

Consequently:

> **Every Weng transform of rank $n\ge2$ of this reduced graph determinant has simple zeros on $|T|=q^{-n/2}$, whether or not $G$ is Ramanujan.**

For bipartite graphs, remove the factors associated with both trivial eigenvalues $\pm(q+1)$; the same argument works.

This is an algebraic corollary, not a solution of ordinary graph RH. Its next research question is more interesting than the root-location statement itself:

**Does the transformed polynomial have a natural interpretation in terms of paths, graph coverings, a determinant, or a counting problem?**

I would record the corollary now. I would make it a larger project if that interpretation emerges. I have not established priority for this particular application.
