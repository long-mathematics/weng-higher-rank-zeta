"""Reduced reciprocal numerators of rank-two group periods on the F9 quartic.

Run with Python and SymPy. Computation uses coroot coordinates and a full
rational function in t. The companion Weyl-residue program instead uses
ambient Euclidean reflections and evaluates the period at rational endpoints.
"""

from collections import Counter
from functools import lru_cache

import sympy as sp

Q = sp.Integer(9)
T, Z, X = sp.symbols("t z x")


def reflect(vector, node, cartan):
    result = list(vector)
    pairing = sum(entry * coord for entry, coord in zip(cartan[node], vector))
    result[node] -= pairing
    return tuple(result)


def apply(element, vector):
    return tuple(sum(a * b for a, b in zip(vector, column)) for column in zip(*element))


def weyl_data(cartan):
    identity = ((1, 0), (0, 1))
    group, pending = {identity}, [identity]
    while pending:
        current = pending.pop()
        for node in range(2):
            new = tuple(reflect(v, node, cartan) for v in current)
            if new not in group:
                group.add(new)
                pending.append(new)
    roots = {v for element in group for v in element}
    positive = [v for v in roots if min(v) >= 0]
    assert 2 * len(positive) == len(roots)
    return identity, group, roots, positive


def residue_terms(cartan, marked):
    basis, group, roots, positive = weyl_data(cartan)
    transverse = basis[1 - marked]
    terms = []
    for element in group:
        preimage = {apply(element, v): v for v in roots}
        rational = [preimage[u] for u in basis]
        inversions = [v for v in positive if max(apply(element, v)) <= 0]
        order = rational.count(transverse) + inversions.count(transverse)
        assert order <= 1
        if order == 0:
            continue
        exponents = Counter()
        for v in inversions:
            if v != transverse:
                k, h = v[marked], sum(v)
                exponents[k, h] += 1
                exponents[k, h + 1] -= 1
        smooth = [(v[marked], sum(v)) for v in rational if v != transverse]
        terms.append((transverse in inversions, smooth, exponents))
    return terms


@lru_cache(None)
def completed_zeta(k, h):
    y = Q ** (-h) * T**k
    return sp.factor((1 + 3 * y) ** 6 / (y**2 * (1 - y) * (1 - Q * y)))


def trace_polynomial(cartan, marked):
    terms = residue_terms(cartan, marked)
    missing = Counter()
    for _, _, exponents in terms:
        for (k, h), value in exponents.items():
            if k and h >= 2:
                missing[k, h] = max(missing[k, h], -value)
    mass = sp.Integer(4096) / ((Q - 1) * completed_zeta(0, 2))
    total = 0
    for has_zeta_pole, smooth, exponents in terms:
        term = mass if has_zeta_pole else sp.Integer(1)
        for k, h in smooth:
            term /= 1 - Q ** (1 - h) * T**k
        for k, h in exponents.keys() | missing.keys():
            power = exponents[k, h] + missing[k, h]
            if power:
                term *= completed_zeta(k, h) ** power
        total += sp.factor(term)
    numerator, denominator = sp.fraction(sp.cancel(total))
    assert sp.Poly(numerator, T).gcd(sp.Poly(denominator, T)).degree() == 0
    center = 2 - cartan[1 - marked][marked]
    scaled = sp.Poly(numerator.subs(T, 3**center * Z), Z).primitive()[1]
    coeffs = scaled.all_coeffs()
    assert coeffs == coeffs[::-1] and scaled.degree() % 2 == 0
    d = scaled.degree() // 2
    # D_j(z+1/z) = z^j+z^-j.
    dickson = [sp.Integer(2), X]
    for j in range(2, d + 1):
        dickson.append(sp.expand(X * dickson[j - 1] - dickson[j - 2]))
    poly = sp.Poly(
        coeffs[d] + sum(coeffs[d + j] * dickson[j] for j in range(1, d + 1)), X
    )
    assert poly.eval(2) and poly.eval(-2)
    assert sp.gcd(poly, poly.diff()).degree() == 0
    return poly, len(terms)


def main():
    # (off-diagonal entry magnitude, marked node, trace degree,
    #  distinct trace roots inside [-2,2], distinct real trace roots).
    cases = [
        (1, 0, 3, 3, 3),
        (1, 1, 3, 3, 3),
        (2, 0, 3, 3, 3),
        (2, 1, 9, 7, 9),
        (3, 0, 9, 7, 9),
        (3, 1, 18, 13, 16),
    ]
    for magnitude, marked, degree, inside, real in cases:
        poly, terms = trace_polynomial(((2, -1), (-magnitude, 2)), marked)
        actual = (
            poly.degree(),
            poly.count_roots(-2, 2),
            poly.count_roots(-sp.oo, sp.oo),
        )
        assert actual == (degree, inside, real)
        print(
            f"{('A2', 'C2', 'G2')[magnitude - 1]} node {marked + 1}: "
            f"{terms} terms; trace degree, inside, real = {actual}"
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimization; assertions required.")
    main()
