"""Check the arithmetic examples and the two small-rank trace cubics."""

from itertools import product
import sympy as sp


def artin_schreier_counts():
    def mul(x, y, modulus):
        result, degree = 0, modulus.bit_length() - 1
        while y:
            if y & 1:
                result ^= x
            x, y = x << 1, y >> 1
            if x >> degree:
                x ^= modulus
        return result

    counts = []
    # Binary fields with these defining monic irreducibles.
    for modulus in (0b11, 0b111, 0b1011):
        field = range(1 << (modulus.bit_length() - 1))
        n = 1  # rational point over infinity
        for x in field:
            power = 1
            for _ in range(7):
                power = mul(power, x, modulus)
            n += sum((mul(y, y, modulus) ^ y) == (power ^ x ^ 1) for y in field)
        counts.append(n)
    assert counts == [1, 9, 7]


def rank_cubics():
    t, x = sp.symbols("t x")
    q, g = sp.Integer(2), 3
    poly = 1 - 2 * t + 4 * t**2 - 6 * t**3 + 8 * t**4 - 8 * t**5 + 8 * t**6

    def p(value):
        return poly.subs(t, value)

    def trace_cubic(poly_t, Q):
        a, b, c = [sp.expand(poly_t).coeff(t, j) for j in (1, 2, 3)]
        return x**3 + a * x**2 + (b - 3 * Q) * x + c - 2 * Q * a

    c2 = sp.cancel((p(t) - q ** (1 - g) * t * p(q * t)) / (1 - q * t))
    r2 = sp.expand(trace_cubic(c2, q**2).subs(x, 2 * x))
    assert r2 == 8 * x**3 - x**2 - 15 * x + 1

    # The rank-three half sum is Proposition 3.1 of the submitted preprint.
    lam = q ** (-g - 1) * p(1 / q) / p(1 / q**2)

    def half(v):
        return p(v) * ((1 - lam) - q * q * (1 - q * lam) * v) - (
            q * q - 1
        ) * lam * v * p(q * v) / (2 * q ** (g - 1))

    Q = q**3
    full = half(t) + Q ** (g + 1) * t ** (2 * g + 2) * half(1 / (Q * t))
    c3 = sp.cancel(full / ((1 - q * t) * (1 - q * q * t)))
    r3 = sp.Poly(trace_cubic(c3 / c3.subs(t, 0), Q), x)
    assert r3.all_coeffs() == [
        1,
        sp.Rational(731, 5264),
        -sp.Rational(24841, 1316),
        sp.Rational(295, 329),
    ]
    assert r3.eval(-4) == sp.Rational(4811, 329) and r3.eval(4) == -sp.Rational(
        2759, 329
    )


def other_curves():
    # Norm F9 -> F3 has affine fiber sizes 1,4,4.
    fibers = [1, 4, 4]
    n = (
        sum(
            fibers[a] * fibers[b]
            for a, b in product(range(3), repeat=2)
            if (a + b + 1) % 3 == 0
        )
        + 4
    )
    assert n == 28
    delta = sp.Rational(1, 81)
    assert 2 * (9 - 1) * delta * (n - 9 - 1) == sp.Rational(32, 9)
    assert all(
        (y * y - 2 * (x**8 - x**6 + 1)) % 3 for x, y in product(range(3), repeat=2)
    )
    assert all((y * y - 2) % 3 for y in range(3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    artin_schreier_counts()
    rank_cubics()
    other_curves()
    print(
        "Artin-Schreier point counts, both trace cubics, the Hermitian trace "
        "discrepancy, and the pointless hyperelliptic curve all verified."
    )
