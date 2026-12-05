"""Exact normal-crossing double residue of the SL4 Weyl period for Gr(2,4).

Uses all 24 permutations and the two-point intermediate value argument.
"""

from fractions import Fraction as F
from itertools import permutations


def unit_linear(c, power):
    # Leading order and coefficient of 1-c*e^power at e=1.
    if c != 1:
        return 0, 1 - c
    assert power != 0
    return 1, -power


def zeta_lead(y, m):
    # y is the limiting value of the argument y*e^m.
    a, v = unit_linear(y, m)
    b, w = unit_linear(9 * y, m)
    return -a - b, (1 + 3 * y) ** 6 / (y**2 * v * w)


def period(t):
    # q^{-<lambda,e_i-e_{i+1}>}=(e/9,t/9,e/9), e -> 1.
    def root(i, j):
        if i > j:
            y, m = root(j, i)
            return 1 / y, -m
        d = j - i
        k = int(i <= 1 < j)
        return F(1, 9**d) * t**k, d - k

    coefficient = 0
    contributing = 0
    for w in permutations(range(4)):
        order, x = 0, F(1)
        for d in range(3):
            y, m = root(w.index(d), w.index(d + 1))
            a, v = unit_linear(9 * y, m)
            order -= a
            x /= v
        for i in range(4):
            for j in range(i + 1, 4):
                if w[i] < w[j]:
                    continue
                y, m = root(i, j)
                a, v = zeta_lead(y, m)
                b, h = zeta_lead(y / 9, m)
                order += a - b
                x *= v / h
        assert order >= -2
        if order == -2:
            coefficient += x
            contributing += 1
    assert contributing == 14
    y = t / 9**3
    v = t / 9**4
    return coefficient * zeta_lead(y, 0)[1] * zeta_lead(v, 0)[1]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    x = period(F(181, 20))
    y = period(F(19, 2))
    print("Cleared Weyl residues at the two endpoints:")
    print(x)
    print(y)
    assert x * y < 0
