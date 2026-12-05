#!/usr/bin/env python3
"""Independent quadratic-field and ordered-composition replay of the phase table."""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from math import prod


def quadratic_field(q):
    @dataclass(frozen=True)
    class Element:
        a: F = F(0)
        b: F = F(0)

        @classmethod
        def convert(cls, x):
            return x if isinstance(x, cls) else cls(F(x))

        def __add__(self, x):
            x = self.convert(x)
            return Element(self.a + x.a, self.b + x.b)

        __radd__ = __add__

        def __neg__(self):
            return Element(-self.a, -self.b)

        def __sub__(self, x):
            return self + (-self.convert(x))

        def __rsub__(self, x):
            return (-self) + x

        def __mul__(self, x):
            x = self.convert(x)
            return Element(self.a * x.a + q * self.b * x.b, self.a * x.b + self.b * x.a)

        __rmul__ = __mul__

        def __truediv__(self, x):
            x = self.convert(x)
            norm = x.a * x.a - q * x.b * x.b
            return self * Element(x.a / norm, -x.b / norm)

        def __rtruediv__(self, x):
            return self.convert(x) / self

        def __pow__(self, n):
            return prod([self] * n, start=Element(F(1)))

        def sign(self):
            sign = lambda v: (v > 0) - (v < 0)
            sa, sb = sign(self.a), sign(self.b)
            if sa == 0:
                return sb
            if sb == 0 or sa == sb:
                return sa
            return sa * sign(self.a ** 2 - q * self.b ** 2)

        def __abs__(self):
            return self if self.sign() >= 0 else -self
    return Element


def replay(g, q, comparisons):
    E = quadratic_field(q)
    maximum = max(comparisons) - 1
    h = [F(1)]
    for j in range(1, maximum + 1):
        h.append(h[-1] * (1 - F(1, 2 ** j)))
    d = [F(1)] + [h[j] * h[j - 1] for j in range(1, maximum + 1)]

    @cache
    def mass(first, second):
        i, j = sorted((first, second))
        c = min(1 / d[i], d[i + j] / (d[i] * d[j]) / (1 - F(1, 2 ** (i + j - 1))))
        if i == j == 1:
            c = F(1)
        for s in range(1, i + 1):
            c *= ((1 + F(5, 7 * q ** (s - 1))) / (1 + F(5, 7 * q ** (j + s - 1)))) ** (2 * g)
        return c / q ** ((g - 1) * i * j)

    rows = [[F(0)] * (size + 1) for size in range(maximum + 1)]
    counts = [0] * (maximum + 1)

    @cache
    def extension(size, previous, final):
        return mass(size, final) / (q ** (previous + final) - 1)

    def visit(size, last, weight):
        counts[size] += 1
        rows[size][last] += weight
        for appended in range(1, maximum - size + 1):
            visit(size + appended, appended, weight * extension(size, last, appended))

    for first in range(1, maximum + 1):
        visit(first, first, F(1))
    for j in range(1, maximum + 1):
        if counts[j] != 2 ** (j - 1):
            raise ArithmeticError(f'composition count at {j}')
        if (g, q) == (3, 2) and j <= 9 and sum(rows[j]) >= F(3, 2):
            raise ArithmeticError(f'initial row at {j}')

    def hp(exponent):
        whole, odd = divmod(exponent, 2)
        c = F(q) ** whole
        return E(F(0), c) if odd else E(c)

    for n, bound in comparisons.items():
        m = n - 1
        A, r, a, b = hp(n), hp(-n), hp(1-n), hp(2-n)
        speed = g * (1+a) / (1-a) + b / (1+b)

        def delta(integral):
            return 1 / speed if integral == 0 else abs(1 - hp(integral))

        total = E()
        for k in range(1, m // 2 + 1):
            ell = m - k
            left = sum(rows[k][j] * (1-r) / (hp(n + 2 * (j-k)) - 1) for j in range(1, k+1))
            right = E()
            for j in range(1, ell+1):
                e = 2 * (j + k + 1) - n
                right += rows[ell][j] * (A + (1 if e == 0 else -1)) / delta(e)
            radial = ((1 + q ** k * a) / (1 + a)) ** (2 * g)
            scalar = mass(k, ell) / q ** ((g-1) * k)
            term = scalar * left * right * (1-b) / (1-q**k*r) * radial / delta(2*(k+1)-n)
            total += (1 if k == ell else 2) * term
        for j in range(1, m):
            total += 2 * rows[m][j] * (A - hp(2*(j+1)-n)) / delta(2*(j+1)-n)
        normalizer = 2 - sum(rows[m])
        if normalizer <= 0 or (total / normalizer - bound).sign() >= 0:
            raise ArithmeticError(f'failed comparison {(g,q,n)}')
    print(f'{(g,q)}: checked {len(comparisons)} phase bounds from {sum(counts)} compositions.')


if __name__ == '__main__':
    replay(3, 2, dict.fromkeys(range(7, 20), F(9, 100)))
    replay(3, 3, {5: F(91, 1000), 6: F(7, 2000)})
    replay(4, 2, {5: F(619, 500), 6: F(79, 1000)})
