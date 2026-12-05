"""Direct finite Weyl sums in Euclidean root coordinates over Q.

Residues use one coordinate for each transverse Levi simple root.
All evaluations and singularity checks on the real intervals are exact.
"""

from fractions import Fraction as F
import sympy as S
from functools import lru_cache

q = 9


def L(z):
    return (1 + 3 * z) ** 6 / (z * z * (1 - z) * (1 - 9 * z))


def cartan_data(simples, marked):
    # Reflect ambient Euclidean vectors; choose coroot basis separately.
    X = [S.Matrix(a) for a in simples]
    B = S.Matrix.hstack(*(2 * x / x.dot(x) for x in X))
    basiscoords = (B.T * B).inv() * B.T
    I = S.eye(B.rows).as_immutable()
    simple_reflections = [I - 2 * x * x.T / x.dot(x) for x in X]
    todo = [I]
    seen = {I}
    while todo:
        w = todo.pop()
        for s in simple_reflections:
            new = (w * s).as_immutable()
            if new not in seen:
                seen.add(new)
                todo.append(new)

    @lru_cache(None)
    def coords(v):
        coefficients = basiscoords * v
        assert all(c.is_Integer for c in coefficients)
        return tuple(map(int, coefficients))

    basis = [B[:, j].as_immutable() for j in range(B.cols)]
    roots = {(w * x).as_immutable() for w in seen for x in basis}
    positive = {v for v in roots if all(c >= 0 for c in coords(v))}
    assert 2 * len(positive) == len(roots)
    levi_roots = [2 * v / v.dot(v) for v in positive if coords(v)[marked] == 0]
    center = 2 - sum(root.dot(basis[marked]) for root in levi_roots)
    assert center.is_Integer
    trans = {x for j, x in enumerate(basis) if j != marked}
    rows = []
    possibles = set()
    normalizers = {}

    def watch(v, hshift=0):
        c = coords(v)
        k = c[marked]
        h = sum(c) + hshift
        if k:
            possibles.add(F(h, k))
            possibles.add(F(h - 1, k))

    for w in seen:
        rational = [(w.T * b).as_immutable() for b in basis]
        inverted = [v for v in positive if -(w * v).as_immutable() in positive]
        transverse = [v for v in rational + inverted if v in trans]
        assert len(set(transverse)) == len(transverse)
        if set(transverse) != trans:
            continue
        # Multiply by each (1-e_i). Its contribution is 1 for a rational pole
        # and Res_1 Z/Z(2) for a zeta ratio. This is an iterated residue.
        multiplicity = sum(v in trans for v in inverted)
        ratios = [v for v in inverted if v not in trans]
        rats = [v for v in rational if v not in trans]
        row = {}
        for v in rats:
            watch(v)
        for v in ratios:
            watch(v)
            watch(v, 1)
            c = coords(v)
            k, h = c[marked], sum(c)
            row[k, h] = row.get((k, h), 0) + 1
            row[k, h + 1] = row.get((k, h + 1), 0) - 1
        for kh, e in row.items():
            if kh[0] and kh[1] >= 2:
                normalizers[kh] = max(normalizers.get(kh, 0), -e)
        rows.append((rats, ratios, multiplicity))
    normalizers = {key: v for key, v in normalizers.items() if v}
    print("group/special/clearing", len(seen), len(rows), dict(sorted(normalizers.items())))

    def calc(t):
        def power(v):
            v = coords(v)
            return t ** v[marked] / F(q) ** sum(v)

        res = F(0)
        for rr, zz, m in rows:
            term = (F(4**6, q - 1) / L(F(1, q * q))) ** m
            for v in rr:
                term /= 1 - q * power(v)
            for v in zz:
                term *= L(power(v)) / L(power(v) / q)
            res += term
        for (k, h), m in normalizers.items():
            res *= L(t**k / q**h) ** m
        return res

    return calc, possibles, int(center)


def check(simples, marked, expected_center, bracket, left_sign=1):
    calc, possible_poles, center = cartan_data(simples, marked)
    lo, hi = map(F, bracket)
    assert center == expected_center and 0 < lo < hi < 3**center
    for exponent in possible_poles:
        assert (
            not lo**exponent.denominator
            <= F(q) ** exponent.numerator
            <= hi**exponent.denominator
        )
    first, second = calc(lo), calc(hi)
    assert left_sign * first > 0 and left_sign * second < 0
    print(
        f"c={center}, critical radius={3**center}, interval=({lo},{hi}), "
        f"signs {left_sign:+d},{-left_sign:+d}",
        flush=True,
    )
    if len(simples[0]) == 4:
        print("Exact A3 residues:", first, second)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without optimization; assertions required.")
    A3 = [(1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1)]
    C2 = [(1, -1), (0, 2)]
    G2 = [(1, -1, 0), (-2, 1, 1)]
    B3 = [(1, -1, 0), (0, 1, -1), (0, 0, 1)]
    C3 = [(1, -1, 0), (0, 1, -1), (0, 0, 2)]
    check(A3, 1, 4, ("9.05", "9.5"))
    check(C2, 1, 3, ("9.05", "9.06"))
    check(G2, 0, 5, ("81.01", "81.03"))
    check(G2, 1, 3, ("9.01", "9.10"))
    check(B3, 0, 5, ("81.001", "81.01"))
    check(B3, 1, 4, ("9.0001", "9.001"), left_sign=-1)
    check(B3, 1, 4, ("9.1", "10"))
    check(B3, 2, 6, ("81.001", "81.01"))
    check(C3, 1, 5, ("9.01", "9.1"))
    check(C3, 2, 4, ("9.00001", "9.0001"))
