"""Certify circle roots over whole parameter boxes by exact Bernstein subdivision."""

from fractions import Fraction as F
from functools import cache
from collections import defaultdict
from itertools import product
from math import comb, lcm, prod, isqrt
import argparse
import numpy as np
import sympy as sp


def multiply(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


@cache
def compositions(m):
    if m == 0:
        return ((),)
    return tuple((k,) + tail for k in range(1, m + 1) for tail in compositions(m - k))


def formula(q, g, n):
    """Integral matrices encoding the trace polynomial, up to one positive scalar."""
    Q = q**n
    dickson = [[2], [0, 1]]
    for j in range(2, g + 1):
        d = [0] + dickson[-1]
        for a, z in enumerate(dickson[-2]):
            d[a] -= Q * z
        dickson.append(d)
    dickson[0] = [1]  # the unpaired middle coefficient
    unit = [F(1)]
    for j in range(1, n):
        D = prod(1 - F(1, q**s) for s in range(1, j + 1)) * prod(
            1 - F(1, q**s) for s in range(1, j)
        )
        unit.append(F(q ** ((g - 1) * j * (j + 1) // 2), q ** (g * j * (j + 1))) / D)

    def w(K):
        return (
            prod(unit[a] for a in K) / prod(1 - q ** (a + b) for a, b in zip(K, K[1:]))
            if K
            else 1
        )

    coeff = defaultdict(lambda: [[F(0)] * (g + 1) for _ in range(g + 1)])
    for k in range(n):
        for K in compositions(k):
            for L in compositions(n - 1 - k):
                parts = K + L
                mass = tuple(sum(j >= s for j in parts) - (s == 1) for s in range(1, n))
                mat = coeff[mass]
                b = [1, -(Q + 1), Q] + [0] * g
                factor = F(1, q ** ((g - 1) * k)) * w(K) * w(L)
                exps = [k, k + 1]
                if K:
                    e = k - K[-1]
                    exps.append(e)
                    b = [0] + b
                    factor *= -(q**e)
                if L:
                    exps.append(k + 1 + L[-1])
                for e in exps:
                    for j in range(1, g + 1):
                        b[j] += q**e * b[j - 1]
                for j in range(g + 1):
                    for i in range(j + 1):
                        v = b[j - i] * q ** (k * i) * factor
                        for d, z in enumerate(dickson[g - j]):
                            mat[d][i] += z * v
    scale = lcm(*(v.denominator for mat in coeff.values() for row in mat for v in row))
    matrices = {
        key: [[int(v * scale) for v in row] for row in mat]
        for key, mat in coeff.items()
    }

    def trace(P):
        special = [
            sum(v * q ** (s * (2 * g - i)) for i, v in enumerate(P))
            for s in range(1, n)
        ]
        ans = [0] * (g + 1)
        for key, mat in matrices.items():
            f = prod(a**e for a, e in zip(special, key) if e)
            for d, row in enumerate(mat):
                ans[d] += f * sum(a * b for a, b in zip(row, P))
        return ans

    return trace


def ordinary(q, g, pairs, params):
    P = [1]
    for u in params[: g - 2 * pairs]:
        a = (q + 1) * (2 * u - 1)
        P = multiply(P, [1, -a, q])
    for i in range(g - 2 * pairs, g, 2):
        c = 2 * params[i] - 1
        a = (q + 1) * c
        y2 = (q - 1) ** 2 * params[i + 1] * (1 - c * c)
        P = multiply(P, [1, -2 * a, a * a + y2 + 2 * q, -2 * a * q, q * q])
    return P


@cache
def interpolation(d):
    matrix = sp.Matrix(
        [
            [comb(d, j) * u**j * (1 - u) ** (d - j) for j in range(d + 1)]
            for u in range(d + 1)
        ]
    )
    inv = matrix.inv()
    den = lcm(*(int(v.q) for v in inv))
    return np.array(
        [[int(den * inv[i, j]) for i in range(d + 1)] for j in range(d + 1)],
        dtype=object,
    )


def controls(q, g, n, pairs):
    degrees = [n] * (g - 2 * pairs) + [e for _ in range(pairs) for e in (2 * n, n)]
    shape = tuple(d + 1 for d in degrees)
    grid = np.empty(shape + (g + 1,), dtype=object)
    trace = formula(q, g, n)
    for point in product(*(range(s) for s in shape)):
        grid[point] = trace(ordinary(q, g, pairs, point))
    for axis, d in enumerate(degrees):
        grid = np.moveaxis(np.moveaxis(grid, axis, -1) @ interpolation(d), -1, axis)
    return grid


@cache
def subdivision(d):
    left = [
        [comb(i, j) * 2 ** (d - i) if j <= i else 0 for i in range(d + 1)]
        for j in range(d + 1)
    ]
    L = np.array(left, dtype=object)
    return L, L[::-1, ::-1]


def sign_witness(c, Q):
    degree = c.shape[-1] - 1
    rows = c.reshape(-1, degree + 1)
    total = rows.sum(axis=0)
    scale = 2**20
    derivative = [i * int(total[i]) for i in range(degree, 0, -1)]
    if not derivative[0]:
        return False
    polynomial = sp.Poly.from_list(derivative, sp.Symbol("Y"), domain=sp.ZZ)
    critical = polynomial.intervals(eps=sp.Rational(1, 4 * scale))
    if len(critical) != degree - 1 or any(mult != 1 for _, mult in critical):
        return False
    limit = isqrt(4 * Q * scale**2 - 1)
    points = (
        [-limit]
        + [int(round((lo + hi) * scale / 2)) for (lo, hi), _ in critical]
        + [limit]
    )
    if any(a >= b for a, b in zip(points, points[1:])):
        return False
    for j, u in enumerate(points):
        powers = np.array(
            [u**k * scale ** (degree - k) for k in range(degree + 1)], dtype=object
        )
        values = rows @ powers
        if min(values * ((-1) ** (degree - j))) <= 0:
            return False
    return True


def cross_check(q, g, n, pairs, grid):
    """Compare the interpolated polynomial with direct rational evaluations of the zeta."""
    coords = [F(j + 1, g + 2) for j in range(g)]
    P = ordinary(q, g, pairs, coords)

    def p(t):
        return sum(v * t**j for j, v in enumerate(P))

    def z(t):
        return p(t) / ((1 - t) * (1 - q * t))

    v = [1, p(F(1)) / (q - 1)]
    for a in range(2, n):
        v.append(v[-1] * q ** ((g - 1) * a) * z(F(1, q**a)))

    @cache
    def row(b):
        if b == 0:
            return {0: F(1)}
        return {
            a: v[a]
            * sum(w / (1 - q ** (a + j)) if j else w for j, w in row(b - a).items())
            for a in range(1, b + 1)
        }

    def B(b, x):
        if not b:
            return F(1)
        return sum(w / (1 - q**a * x) for a, w in row(b).items())

    coeff = grid
    for u in coords:
        d = coeff.shape[0] - 1
        weights = [comb(d, j) * u**j * (1 - u) ** (d - j) for j in range(d + 1)]
        coeff = np.tensordot(np.array(weights, dtype=object), coeff, axes=1)
    ratios = []
    Q = q**n
    for j in range(g + 1):
        t = F(1, Q + 2 + j)
        full = (
            (1 - t)
            * (1 - Q * t)
            * sum(
                F(1, q ** ((g - 1) * k))
                * B(k, F(1, q**k) / t)
                * z(q**k * t)
                * B(n - 1 - k, q ** (k + 1) * t)
                for k in range(n)
            )
        )
        trace = sum(a * (1 / t + Q * t) ** i for i, a in enumerate(coeff))
        if full == 0:
            if trace != 0:
                raise ArithmeticError("direct evaluation disagrees at a zero")
        else:
            ratios.append(trace * t**g / full)
    if not ratios or min(ratios) <= 0 or len(set(ratios)) != 1:
        raise ArithmeticError("direct composition and interpolated trace disagree")


def certify(q, g, n, pairs):
    grid = controls(q, g, n, pairs)
    cross_check(q, g, n, pairs, grid)
    leaves = 0
    maxdepth = 0

    def visit(c, depth):
        nonlocal leaves, maxdepth
        if sign_witness(c, q**n):
            leaves += 1
            maxdepth = max(depth, maxdepth)
            return
        if depth >= 60:
            raise ArithmeticError(f"Unresolved box at depth {depth}")
        axis = depth % g
        data = np.moveaxis(c, axis, -1)
        for mat in subdivision(data.shape[-1] - 1):
            visit(np.moveaxis(data @ mat, -1, axis), depth + 1)

    visit(grid, 0)
    print(
        f"q={q} g={g} n={n} quartets={pairs}: {leaves} boxes, depth {maxdepth}",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("case", nargs="*", type=int)
    args = parser.parse_args()
    if args.case:
        certify(*args.case)
    else:
        cases = {
            2: {2: range(3, 9), 3: range(3, 7), 4: (3, 5)},
            3: {2: (3, 4), 3: (3,)},
        }
        for q, genera in cases.items():
            for g, ranks in genera.items():
                for n in ranks:
                    for pairs in range(g // 2 + 1):
                        certify(q, g, n, pairs)
