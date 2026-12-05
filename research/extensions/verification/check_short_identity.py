"""Check the short-node numerator against the Cartan Weyl sum on several inputs."""

from check_trace_polynomials import residue_terms
import sympy as sp

t, z = sp.symbols("t z")


def check(q, traces):
    q = sp.Integer(q)
    g = len(traces)

    def p(y):
        return sp.prod(1 - a * y + q * y * y for a in traces)

    def completed(k, h):
        y = t**k / q**h
        return sp.factor(p(y) / (y ** (g - 1) * (1 - y) * (1 - q * y)))

    mass = p(1) / ((q - 1) * completed(0, 2))
    rows = residue_terms(((2, -1), (-2, 2)), 0)
    assert len(rows) == 6
    terms = []
    for zeta_pole, smooth, exponents in rows:
        term = mass if zeta_pole else sp.Integer(1)
        for k, h in smooth:
            term /= 1 - q ** (1 - h) * t**k
        for k, h in exponents.keys() | {(1, 4)}:
            term *= completed(k, h) ** (exponents[k, h] + int((k, h) == (1, 4)))
        terms.append(sp.factor(term))
    num, _ = sp.fraction(sp.cancel(sum(terms)))
    actual = sp.Poly(num.subs(t, z * q * q), z).monic()
    lam = q ** (-g - 1) * p(1 / q) / p(1 / q**2)

    def half(v):
        a = p(v / q**2) * (1 - q * v) * ((1 - v) - lam * (1 - q * q * v))
        b = (q * q - 1) * lam * q ** (-g - 1) * v * (1 - q * q * v) * p(v / q)
        return a - b

    anti = half(z) - z ** (2 * g + 3) * half(1 / z)
    candidate = sp.Poly(
        sp.cancel(anti / ((1 - z / q) * (1 - z) * (1 - q * z))), z
    ).monic()
    assert candidate == actual
    print(f"q={q}, genus={g}, degree={actual.degree()}: two numerators agree")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    for q, trace_pairs in [
        (2, [2]),
        (2, [-2, -1]),
        (3, [1, -2]),
        (2, [0, 1, -2]),
        (3, [-2, 2, -1]),
        (9, [-6, -6, -6]),
        (5, [-4, 2, 1, 3]),
    ]:
        check(q, trace_pairs)
