"""Exact cross-checks for the boundary cancellation paper."""

from fractions import Fraction
from math import prod

import sympy as sp

from check_determinants import blocks, require


def symbolic_checks():
    x, a, n, t = sp.symbols("x a N t", real=True)
    q, radial, outer, cosine = sp.symbols("q L L0 c", real=True)
    shift = q + 1
    d = 2 * shift - n

    def denominator(u):
        return u**2 - 2 * shift * cosine * u + shift**2 - 4 * q * (1 - cosine**2)

    difference = (d - 2 * cosine * radial) * denominator(outer)
    difference -= (d - 2 * cosine * outer) * denominator(radial)
    factor = d * (outer + radial) - 2 * cosine * (
        outer * radial + shift * (shift - n) + 4 * q * (1 - cosine**2)
    )
    require(sp.expand(difference - (outer - radial) * factor) == 0, "radial comparison")

    p, lam, radius = sp.symbols("p lambda r", positive=True)

    def distance(root):
        return root**2 + radius**2 - 2 * cosine * root * radius

    differentiated = sp.diff(distance(lam) / distance(p), radius) * distance(p) ** 2
    factored = 2 * (lam - p) * (cosine * (radius**2 + p * lam) - radius * (p + lam))
    require(sp.cancel(differentiated - factored) == 0, "paired spectral derivative")

    half = sp.Rational(1, 2)
    b = half * (1 - a / 2)
    e = 1 - a
    cap = b**2 + half * (e**2 - (3 * a / 8) ** 2) - 6 * b * e / 5
    require(sp.expand(640 * cap) == 96 - 224 * a + 123 * a**2, "Schwarz cap")
    require(cap.subs(a, sp.Rational(16, 25)) == sp.Rational(59, 12500), "cap minimum")
    bound = sp.Rational(17, 24)
    for end, schur in [
        (sp.Rational(64, 125), (a - sp.Rational(1, 3)) / (1 - a / 3)),
        (sp.Rational(16, 25), a - sp.Rational(1, 8)),
    ]:
        require((e + 3 * a * schur / 8 - bound * (1 - a / 2)).subs(a, end) > 0,
                "real endpoint")
    rank_four = (1 - 7 * a / 3) ** 2 * (9 + 8 * x) * (1 + 4 * x)
    rank_four -= sp.Rational(56, 25) ** 2 * ((1 - 3 * a) ** 2 + 4 * (1 - a) * (1 - 2 * a) * x)
    poly = sp.expand(3515625 * rank_four.subs(a, sp.Rational(8, 25)))
    require(poly == 7220000 * x**2 - 7345588 * x + 2002401, "rank-four quadratic")
    require(sp.discriminant(poly, x) < 0, "rank-four discriminant")

    h = 1 - 7 * a / 3
    for e, f, majorant in [
        (4, sp.Rational(14, 5), (1064, -4060, 5100)),
        (-sp.Rational(79, 5), sp.Rational(45, 4), (883, -2270, 925)),
    ]:
        endpoint = (e * (1 - t * a * (sp.Rational(15, 7) + 5 * h))
                    + 7 * t * f * (1 - 15 * a / 7) / 3 + sp.Rational(13, 5)) / 15
        first = sp.Rational(16, 25) * (1 - t * a * (17 + 27 * h) / 10)
        second = 7 * t * sp.Rational(4, 15) * (1 - 5 * a / 2) ** 2
        cubic = sp.Poly((sp.Rational(61, 10) * t * a * (endpoint + first + second))
                        .subs(t, sp.Rational(2, 3)).expand(), a)
        require(all(100 * cubic.nth(i) <= v for i, v in enumerate(majorant, start=1)),
                "rank-five cubic majorant")


def composition_checks():
    q = sp.Integer(2)
    y = sp.symbols("y")
    # The second real quartic has nonreal conjugate traces.
    for polynomial in (
        (1 + 2*y + 2*y**2) * (1 - y + 2*y**2),
        (1 + 2*y**2)**2 + y**2/4,
    ):
        g = sp.degree(polynomial, y) // 2

        def numerator(u):
            return polynomial.subs(y, u)

        def schur(u):
            return q**(-g) * numerator(u) / numerator(u/q)

        def zeta(u):
            return numerator(u) / ((1-u) * (1-q*u))

        masses = [sp.S.One, numerator(1)/(q-1)]
        for j in range(2, 9):
            masses.append(masses[-1] * q**((g-1)*j) * zeta(q**-j))
        block = blocks(q, masses)

        def bare(i):
            return prod(1-q**-j for j in range(1, i+1)) * prod(1-q**-j for j in range(1, i))

        for i in range(1, 4):
            for j in range(1, 5):
                product = prod(schur(q**(-a-b)) for a in range(1, i+1) for b in range(j))
                require(masses[i] * masses[j] / masses[i+j]
                        == bare(i+j) * q**(i*j) * product / (bare(i)*bare(j)), "Schur mass product")

        lam = masses[1]**2 / (3*masses[2])
        mu = masses[1]*masses[2] / (7*masses[3])
        eta = mu * (1-7*lam/3)
        X = masses[1]*masses[3] / masses[4]
        Y = masses[2]**2 / masses[4]
        for u in (sp.Rational(-2, 7), 1+sp.I):
            def normalized(k):
                return (q**(-(g-1)*k) * block(k, q**-k/u) * zeta(q**k*u)
                        * block(4-k, q**(k+1)*u) * (1-32*u) / (masses[4]*zeta(u)))

            def D(j):
                return (1-32*u) / (1-q**j*u)

            expected = 1-(X*(1-15*mu/7-5*eta)*D(2) + Y*(1-15*lam/7)*D(3) + X*D(4))/15
            require(sp.cancel(normalized(0)-expected) == 0, "rank-five endpoint composition")
            first = -X*2*u*schur(2*u)*(1-mu*D(4)-eta*D(3))/(1-4*u)
            require(sp.cancel(normalized(1)-first) == 0, "rank-five first interior composition")


def fixed_radius_checks():
    q = sp.Integer(2)
    t = 1 / sp.sqrt(128)
    masses = [sp.S.One, sp.Integer(36)]
    for j in range(2, 7):
        u = q**-j
        masses.append(masses[-1] * q**j * ((1 + u) * (1 + 2*u))**2 / ((1-u) * (1-2*u)))

    def split(i, j):
        return masses[i] * masses[j] / masses[i+j]

    endpoint = 0
    for a in range(1, 6):
        radius = q**(a+1) * t
        diameter = (1+128*t)/(1+radius) if a <= 2 else (128*t-1)/(radius-1)
        endpoint += split(a, 6-a) * diameter / 63
    require(endpoint < sp.Rational(34, 100), "rank-seven endpoint")
    for k, upper in enumerate((53, 137, 147), start=1):
        c = (1+q**k*t)*(1+q**(k+1)*t)/(q**k*(1+t)*(1+2*t))
        v = split(k, 6-k)*q**k*c**2*t*(1-2*t) / abs((1-q**k*t)*(1-q**(k+1)*t))
        require(1000*v / (2 if k == 3 else 1) < upper, "rank-seven interior")
    s = 1/q
    for k, expected in enumerate((1, sp.Rational(9, 8), sp.Rational(2183, 1568),
                                  sp.Rational(16031, 8000)), start=1):
        value = prod(1 + 6*s**(2*i+1)*(1-s**(k-i))/((1-s)*(1-s**k)*s**k*32)
                     for i in range(1, k))
        require(value == expected, "rank-ten Hadamard bounds")


def contour_checks():
    q = Fraction(2)
    rows = [
        (3, 6, Fraction(3, 4), (131, 21, 57)),
        (3, 6, Fraction(5, 4), (240, 93, 244)),
        (2, 8, Fraction(3, 4), (102, 16, 32, 108)),
        (2, 8, Fraction(5, 4), (182, 46, 162, 438)),
    ]
    for g, n, radius, thousandths in rows:
        m = n-1
        t = radius * q**(-(n//2))
        masses = [Fraction(1), Fraction(6**g)]
        for j in range(2, n):
            u = q**-j
            masses.append(masses[-1] * q**((g-1)*j) * ((1+u)*(1+2*u))**g / ((1-u)*(1-2*u)))

        def split(i, j):
            return masses[i]*masses[j]/masses[i+j]

        def bound(j, u):
            value = Fraction(1)
            for a in range(1, j):
                extrema = ((1+q**j*u)/(1+q**a*u), abs((1-q**j*u)/(1-q**a*u)))
                value += split(a, j-a) * max(extrema) / (q**j-1)
            return value

        entries = [Fraction(21, 20)*(bound(m, 2*t)-1)]
        for k in range(1, m//2+1):
            radial = (1+q**k*t)*(1+q**(k+1)*t)/(q**k*(1+t)*(1+q*t))
            v = split(k, m-k) * q**k*t*(1-q*t)*radial**g / abs((1-q**k*t)*(1-q**(k+1)*t))
            entries.append(v * bound(k, q**-k/t) * bound(m-k, q**(k+1)*t))
        require(all(1000*x < u for x, u in zip(entries, thousandths)), "two-radius estimates")
        require(sum(thousandths) < 1000, "two-radius sum")


if __name__ == "__main__":
    symbolic_checks()
    composition_checks()
    fixed_radius_checks()
    contour_checks()
    print("Schwarz, angular, determinant, composition, and rational contour checks passed.")
