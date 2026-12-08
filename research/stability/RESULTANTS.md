# Exact boundary tests over the field of order two

The [boundary-cancellation note](boundary-cancellation.pdf) leaves five elliptic ranks and one of the fifteen higher-genus families to the original interval and Bézout tests. Here are two alternative exact calculations for these six families. Each covers the **whole open parameter domain**. Neither calculation uses the circle theorem for the full numerator.

Run `python check_resultants.py --direct` in this directory with `python-flint==0.9.0`. Omitting `--direct` skips the larger of the two eliminations. The [program](check_resultants.py) regenerates every polynomial from ordered compositions.

## Input charts

Write $Q=2^n$. For $u>0$ put

$$
p_u(T)=(1+u)(1+2T^2)-3(1-u)T.
$$

Up to positive scale its trace $3(1-u)/(1+u)$ ranges over $(-3,3)$. For real traces use $p_u$ in genus one and $p_u p_v$ in genus two, with $u,v>0$ independent. Repeated real traces are included. For a nonreal conjugate pair use

$$
P(T)=(1+v)p_u(T)^2+4uvT^2.
$$

After normalization the traces are $3c\pm iy$, where $c=(1-u)/(1+u)$ and $y^2=(1-c^2)v/(1+v)$. This covers exactly the nonreal pairs inside the trace ellipse $c^2+y^2<1$. Indeed $u=(1-c)/(1+c)$ and $v=y^2/(1-c^2-y^2)$. The ellipse follows from $\omega+2/\omega$ for $1<|\omega|<2$ as in [the annulus paper, Section 2](annulus-and-half-sum.pdf).

## Constructing the polynomial

Use the paper's original variable $T$ and write $H(T)=U(\sqrt Q\,T)/v_1$. Here $v_1=P(1)>0$ and $v_j=2^{(g-1)j} Z(2^{-j})v_{j-1}$ with $Z(t)=P(t)/((1-t)(1-2t))$. Scaling $P$ by $s>0$ scales each $v_j$ by $s^j$ and $H$ by $s^{n-1}$. Thus clearing the input denominators above leaves the roots unchanged.

For $m=n-1$ enumerate every ordered composition $L$ of $k$ and $R$ of $m-k$ for $0\le k\le m/2$. A composition has weight $\prod_i v_{a_i}/\prod_i(1-2^{a_i+a_{i+1}})$, with the denominator over adjacent parts. Use weight one for the empty composition. Multiply the two weights by $2^{-(g-1)k}P(2^kT)$ and halve the term if $2k=m$.

In the clearing product $\prod_{j=0}^n(1-2^jT)$ omit indices $k,k+1,k+1+b$, where $b$ is the final part of $R$. When $L$ ends in $a$, also omit $k-a$ and multiply by $-2^{k-a}T$. This last factor comes from rewriting $1/(1-2^{a-k}/T)$. The omitted indices are distinct. Sum the cleared terms and divide exactly by $v_1$, which divides the weight of every nonempty right composition. The resulting $H=\sum_{j=0}^d h_jT^j$ has degree at most $d=2g+n-2$.

## Two eliminations

**Direct test.** Form $H^*(T)=(QT)^d H(1/(QT))$. On $|T|=Q^{-1/2}$ the reflected argument is $\overline T$. Since $H$ is real, every boundary zero would force $\operatorname{Res}_T(H,H^*)=0$. The direct column below excludes this, including at the two real points.

**Smaller test.** At the real points take the product $H(Q^{-1/2})H(-Q^{-1/2})=E^2-O^2/Q$ with $E=\sum_i h_{2i}Q^{-i}$ and $O=\sum_i h_{2i+1}Q^{-i}$. Elsewhere put $x=QT$, $y=1/T$, $Y=x+y$ and $w=\lfloor d/2\rfloor$. Then $xy=Q$ and $y=\bar x$ on the circle. For $L(T)=T^{-w}H(T)$, the sum of $L$ and its conjugate and their difference divided by $x-y$ are respectively

$$
A=2h_w+\sum_{i=1}^{d-w}(Q^{-i}h_{w+i}+h_{w-i})S_i,\qquad
B=\sum_{i=1}^{d-w}(Q^{-i}h_{w+i}-h_{w-i})D_i,
$$

where missing coefficients are zero. Here $S_i=x^i+y^i$ and $D_i=(x^i-y^i)/(x-y)$ have initial pairs $(2,Y)$ and $(0,1)$. Both satisfy $C_{i+2}=YC_{i+1}-QC_i$. A nonreal boundary zero forces $A=B=0$ at its trace, hence $\operatorname{Res}_Y(A,B)=0$.

In either test the resultant is a polynomial determinant. Specializing the parameters at a common finite root forces the determinant to vanish even if a leading coefficient drops out. Each signed entry below records the common sign and number of **nonzero monomials** after collecting rational coefficients. Since every parameter is strictly positive, one sign suffices. The program rejects the zero polynomial, any mixed signs and any unexpected count.

| Genus | Rank | Traces | Endpoint product | Trace resultant | Direct resultant | Interior count |
|---|---|---|---:|---:|---:|---:|
| 1 | 5 | real | +9 | +19 | −37 | 2 |
| 1 | 6 | real | +10 | +24 | +56 | 2 |
| 1 | 7 | real | −13 | +40 | +79 | 3 |
| 1 | 8 | real | −14 | −47 | −106 | 3 |
| 1 | 9 | real | +17 | −69 | −137 | 4 |
| 2 | 6 | real pair | +100 | +1,156 | +5,776 | 2 |
| 2 | 6 | conjugate pair | +219 | +2,481 | +12,621 | 2 |

The argument principle makes the interior count constant on each connected chart. The [integer Schur recursion](check_composition_audit.py) supplies the count at $u=v=1$ (only $u$ matters in genus one). In detail, for degree $d$ compare $H$ with $H^*$ on the circle. The polynomial $h_d H-h_0 H^*$ vanishes at zero. After dividing by $T$, its count is one less than that of the dominant term by Rouché. The first term dominates if $h_d^2>Q^d h_0^2$, otherwise the reflected term dominates and its count is $d$ minus the original count. The program checks strictness at every descent.

These calculations share the same composition expansion and exact arithmetic library. They provide alternative computer-assisted certificates for the six families. Other finite contour comparisons in the all-parameter theorem remain in use.
