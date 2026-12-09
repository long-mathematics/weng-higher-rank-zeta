# First-order expansion of rank-two Weng zero angles

### 5. Higher-genus Weng zeros

Your RH theorem fixes the radii. It leaves several natural questions:

- Where are the zeros around the circle?
- How do their angles depend on Frobenius traces?
- What happens in vertical families as $q\to\infty$?
- What changes when rank or genus grows?

Shi–Weng’s work on higher-rank zetas of elliptic curves already connects the subject with Sato–Tate phenomena. The higher-genus direction should be compared carefully with that work before claiming novelty.

There is a useful calculation available now.

#### The exact rank-two transform

With constant term normalized to $1$, the rank-two transform is
$$
\boxed{
\mathcal W_2P(T)
=
\frac{P(T)-q^{1-g}T\,P(qT)}{1-qT}.
}
$$

Put $z=qT$ and $U(z)=P(z/q)$. Reciprocity gives
$$
\mathcal W_2P(z/q)
=
\frac{U(z)-z^{2g+1}U(1/z)}{1-z}.
$$

Under the strict annulus hypothesis, $U$ is zero-free on the closed unit disk. Hence
$$
z\,\frac{U^*(z)}{U(z)},
\qquad
U^*(z)=z^{2g}U(1/z),
$$
is a finite Blaschke product of degree $2g+1$. Its boundary argument is strictly increasing. The numerator therefore has $2g+1$ simple circle roots; division by $1-z$ removes exactly one.

This also proves the rank-two statement for **every real $q>1$**. It is a short calculation using the classical mechanism, rather than a claim of a new general theorem.

#### First-order angular fluctuations

For a genus-$g$ curve $X/\mathbb F_q$, write
$$
P_X(T)=\sum_{k=0}^{2g}a_kq^{k/2}T^k,
\qquad
a_1=-A_X,
$$
where
$$
A_X=\frac{q+1-\#X(\mathbb F_q)}{\sqrt q}.
$$

Set $D=2g+1$. The transform becomes
$$
\mathcal W_2P_X(z/q)
=
\sum_{k=0}^{2g}
a_kq^{-k/2}\frac{z^k-z^{D-k}}{1-z}.
$$

As $q\to\infty$ with $g$ fixed, its leading model is
$$
\frac{1-z^D}{1-z}.
$$
Label the roots $z_j=e^{i\theta_j}$ near the nontrivial $D$-th roots of unity. First-order perturbation gives
$$
\boxed{
\theta_j
=
\frac{2\pi j}{2g+1}
-
\frac{2A_X}{(2g+1)\sqrt q}
\sin\!\left(\frac{2\pi j}{2g+1}\right)
+
O_g(q^{-1}),
\quad 1\le j\le2g.
}
$$

The error is uniform over curves of fixed genus, using the usual Weil coefficient bounds.

This has a useful interpretation:

> **At first order, the entire vector of angular fluctuations is controlled by the single ordinary Frobenius trace $A_X$.**

Thus a vertical family with known Frobenius equidistribution immediately supplies a limiting law for the scaled angular fluctuations. For example, fixed-genus hyperelliptic families provide established symplectic trace laws.

[Symbolic check of the signed first-order displacement](verify_angular_term.py).
