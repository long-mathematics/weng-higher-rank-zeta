"""Canonical half-sum exclusion over compact parameter boxes."""

import numpy as np
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import prod, lcm
from check_families import (
    formula,
    ordinary,
    compositions,
    controls as trace_controls,
    interpolation,
    subdivision,
    multiply,
)


def half_formula(q, g, n):
    m = n - 1
    Q = q**n
    L = (2 * g + n - 1) // 2
    unit = [F(1)]
    for j in range(1, n):
        D = prod(1 - F(1, q**s) for s in range(1, j + 1)) * prod(
            1 - F(1, q**s) for s in range(1, j)
        )
        unit.append(F(q ** ((g - 1) * j * (j + 1) // 2), q ** (g * j * (j + 1))) / D)

    def w(K):
        return prod((unit[a] for a in K), start=F(1)) / prod(
            1 - q ** (a + b) for a, b in zip(K, K[1:])
        )

    # coefficient of T in T^e mod QT^2-YT+1
    @cache
    def imag(e):
        if e == 0:
            return [0]
        if e == 1:
            return [1]
        if e < 0:
            return [-v * Q ** (-e) for v in imag(-e)]
        out = [F(0)] + [F(v, Q) for v in imag(e - 1)]
        for j, c in enumerate(imag(e - 2)):
            out[j] -= F(c, Q)
        return out

    tables = {}
    for k in range(m // 2 + 1):
        for K in compositions(k):
            for J in compositions(m - k):
                key = tuple(sum(a >= s for a in K + J) - (s == 1) for s in range(1, n))
                matrix = tables.setdefault(
                    key, [[F(0)] * (2 * g + 1) for _ in range(L)]
                )
                skip = {k, k + 1, k + 1 + J[-1]}
                coeff = (
                    F(1, q ** ((g - 1) * k)) * w(K) * w(J) / (2 if k * 2 == m else 1)
                )
                factors = [1]
                if K:
                    e = k - K[-1]
                    skip.add(e)
                    coeff *= -(q**e)
                    factors = [0, 1]
                for b in range(n + 1):
                    if b not in skip:
                        factors = multiply(factors, [1, -(q**b)])
                for i in range(2 * g + 1):
                    for j, c in enumerate(factors):
                        for h, v in enumerate(imag(i + j - L)):
                            matrix[h][i] += coeff * c * q ** (k * i) * v
    den = lcm(*(v.denominator for mat in tables.values() for row in mat for v in row))
    tables = {
        key: [[int(v * den) for v in row] for row in mat] for key, mat in tables.items()
    }

    def evaluate(P):
        special = [
            sum(v * q ** (s * (2 * g - i)) for i, v in enumerate(P))
            for s in range(1, n)
        ]
        ans = [0] * L
        for key, mat in tables.items():
            mass = prod(a**e for a, e in zip(special, key) if e)
            for h, row in enumerate(mat):
                ans[h] += mass * sum(a * b for a, b in zip(row, P))
        return ans

    return evaluate


def bezout(F, B):
    """Pseudo-reduce the half projection and form the symmetric Bézout matrix."""
    g = len(F) - 1
    while len(B) > g + 1:
        d = len(B) - len(F)
        a = B[-1]
        B = [F[-1] * v for v in B]
        for i, v in enumerate(F):
            B[d + i] -= a * v
        B.pop()
    B = B + [0] * (g + 1 - len(B))
    ans = [[0] * g for _ in range(g)]
    for i in range(1, g + 1):
        for j in range(i):
            v = F[i] * B[j] - F[j] * B[i]
            for h in range(i - j):
                ans[i - 1 - h][j + h] += v
    return [ans[i][j] for i in range(g) for j in range(i + 1)]


def cross_check_projection(q, g, n, pairs, half):
    """Project direct rational half-sums at T and its reciprocal to the T coordinate."""
    P = ordinary(q, g, pairs, [F(i + 1, g + 2) for i in range(g)])

    def poly(t):
        return sum(v * t**j for j, v in enumerate(P))

    def zeta(t):
        return poly(t) / ((1 - t) * (1 - q * t))

    v = [F(1), poly(F(1)) / (q - 1)]
    for j in range(2, n):
        v.append(v[-1] * q ** ((g - 1) * j) * zeta(F(1, q**j)))

    def B(j, x):
        if not j:
            return 1
        return sum(
            prod(v[a] for a in K)
            / prod(1 - q ** (a + b) for a, b in zip(K, K[1:]))
            / (1 - q ** K[-1] * x)
            for K in compositions(j)
        )

    L = (2 * g + n - 1) // 2

    def projected(t):
        total = 0
        for k in range((n - 1) // 2 + 1):
            l = n - 1 - k
            total += (
                B(k, F(1, q**k) / t)
                * zeta(q**k * t)
                * B(l, q ** (k + 1) * t)
                / (q ** ((g - 1) * k) * (2 if k == l else 1))
            )
        return total * prod(1 - q**a * t for a in range(n + 1)) / t**L

    coeff = half(P)
    ratios = []
    for j in range(L):
        t = F(1, q**n + 2 + j)
        other = 1 / (q**n * t)
        Y = 1 / t + q**n * t
        truth = (projected(t) - projected(other)) / (t - other)
        value = sum(c * Y**i for i, c in enumerate(coeff))
        if truth:
            ratios.append(value / truth)
        elif value:
            raise ArithmeticError("Projection differs at a zero")
    if not ratios or min(ratios) <= 0 or len(set(ratios)) != 1:
        raise ArithmeticError("Half-polynomial differs from direct composition")


def make_controls(q, g, n, pairs):
    full, half = formula(q, g, n), half_formula(q, g, n)
    cross_check_projection(q, g, n, pairs, half)
    degree = (2 + max(0, (2 * g + n - 1) // 2 - 1 - g)) * (n - 1)
    degpar = [degree] * (g - 2 * pairs) + [
        v for _ in range(pairs) for v in (2 * degree, degree)
    ]
    shape = tuple(d + 1 for d in degpar)
    grids = np.empty(shape + (g * (g + 1) // 2,), dtype=object)
    for point in product(*(range(s) for s in shape)):
        P = ordinary(q, g, pairs, point)
        grids[point] = bezout(full(P), half(P))
    for axis, d in enumerate(degpar):
        grids = np.moveaxis(np.moveaxis(grids, axis, -1) @ interpolation(d), -1, axis)
    return grids


def definite(row, g):
    """Test positive pivots by fraction-free symmetric elimination in sizes 2–4."""
    a = row[0]
    if a <= 0:
        return False
    b, c = row[1:3]
    det = a * c - b * b
    if det <= 0:
        return False
    if g == 2:
        return True
    d, e, f = row[3:6]
    h, e1 = a * f - d * d, a * e - b * d
    minor = det * h - e1 * e1
    if minor <= 0:
        return False
    if g == 3:
        return True
    u, v, w, j = row[6:10]
    v1 = a * v - b * u
    right = det * (a * j - u * u) - v1 * v1
    off = det * (a * w - d * u) - e1 * v1
    return minor * right - off * off > 0


def check_endpoints(q, g, n, pairs):
    """Certify f(+2 sqrt(Q)) > 0 and (-1)^g f(-2 sqrt(Q)) > 0 exactly."""
    d = 4 * q**n

    def positive_endpoints(coeff):
        even = sum(c * d**i for i, c in enumerate(coeff[::2]))
        odd = sum(c * d**i for i, c in enumerate(coeff[1::2]))
        if g % 2:
            return odd > 0 and d * odd**2 > even**2
        return even > 0 and even**2 > d * odd**2

    def visit(grid, depth):
        if all(positive_endpoints(row) for row in grid.reshape(-1, g + 1)):
            return 1
        if depth >= 48:
            raise ArithmeticError(("trace endpoints", q, g, n, pairs, depth))
        axis = depth % g
        data = np.moveaxis(grid, axis, -1)
        return sum(
            visit(np.moveaxis(data @ mat, -1, axis), depth + 1)
            for mat in subdivision(data.shape[-1] - 1)
        )

    return visit(trace_controls(q, g, n, pairs), 0)


def cover(grid, q, g, n, pairs):
    if grid[(0,) * g + (0,)] < 0:
        grid = -grid
    leaves = depthmax = 0

    def visit(c, depth):
        nonlocal leaves, depthmax
        if all(definite(row, g) for row in c.reshape(-1, c.shape[-1])):
            leaves += 1
            depthmax = max(depth, depthmax)
            return
        if depth >= 48:
            raise ArithmeticError((q, g, n, pairs, depth))
        a = depth % g
        data = np.moveaxis(c, a, -1)
        for mat in subdivision(data.shape[-1] - 1):
            visit(np.moveaxis(data @ mat, -1, a), depth + 1)

    visit(grid, 0)
    endpoints = check_endpoints(q, g, n, pairs)
    print(
        f"q={q} g={g} n={n} quartets={pairs}: {leaves} matrix boxes, depth {depthmax}; {endpoints} endpoint boxes",
        flush=True,
    )


if __name__ == "__main__":
    cases = {2: {2: range(3, 9), 3: range(3, 7), 4: (3, 5)}, 3: {2: (3, 4), 3: (3,)}}
    for q, genera in cases.items():
        for g, ranks in genera.items():
            for n in ranks:
                for pairs in range(g // 2 + 1):
                    cover(make_controls(q, g, n, pairs), q, g, n, pairs)
