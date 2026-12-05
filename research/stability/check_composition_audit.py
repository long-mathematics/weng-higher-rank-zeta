"""Independent rational interpolation, residue, and Schur checks for the unified paper."""

from fractions import Fraction as R
from functools import cache
from math import gcd, lcm, prod


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def evaluate(p, x):
    result = 0
    for coefficient in reversed(p):
        result = result * x + coefficient
    return result


def product(p, q):
    result = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            result[i + j] += a * b
    return result


def interpolate(values):
    """Newton interpolation on -1,-2,..., with an integer Newton basis."""
    coeff = [R(0)] * len(values)
    basis = [1]
    divisor = 1
    for k in range(len(values)):
        if k:
            divisor *= -k
        for i, b in enumerate(basis):
            coeff[i] += b * values[0] / divisor
        values = [v - u for u, v in zip(values, values[1:])]
        basis = product(basis, [k + 1, 1])
    return coeff


def scaled_schur(coeff, Q):
    """Count disk roots in T at squared radius 1/Q, entirely over the integers."""
    den = lcm(*(c.denominator for c in coeff))
    p = [int(den * c) for c in coeff]
    while len(p) > 1 and p[-1] == 0:
        p.pop()

    def descend(row):
        d = len(row) - 1
        if not d:
            require(row[0] != 0, "zero terminal polynomial")
            return 0
        a, b = row[-1], row[0]
        delta = a * a - Q**d * b * b
        require(delta != 0, "singular Schur comparison on audit input")
        reduced = [a * row[i] - b * Q**i * row[d - i] for i in range(1, d + 1)]
        scale = gcd(*reduced)
        count = descend([v // scale for v in reduced])
        return 1 + count if delta > 0 else d - 1 - count

    return descend(p)


def check(qbase, p, n):
    q = R(qbase)
    Q = q**n
    g = (len(p) - 1) // 2
    m = n - 1
    D = 2 * g + n - 1

    def zeta(t):
        return evaluate(p, t) / ((1 - t) * (1 - q * t))

    v = [R(1), evaluate(p, R(1)) / (q - 1)]
    for a in range(2, n):
        v.append(v[-1] * q ** ((g - 1) * a) * zeta(q ** (-a)))

    @cache
    def row(j):
        if not j:
            return {0: R(1)}
        return {
            a: v[a]
            * sum(
                weight / (1 - q ** (a + b)) if b else weight
                for b, weight in row(j - a).items()
            )
            for a in range(1, j + 1)
        }

    def B(j, x):
        if not j:
            return R(1)
        return sum(weight / (1 - q**a * x) for a, weight in row(j).items())

    def S(k, t):
        return (
            q ** (-(g - 1) * k)
            * B(k, q ** (-k) / t)
            * zeta(q**k * t)
            * B(m - k, q ** (k + 1) * t)
        )

    def clear(t):
        return prod(1 - q**a * t for a in range(n + 1))

    def full(t):
        return (1 - t) * (1 - Q * t) * sum(S(k, t) for k in range(n))

    def half(t):
        return clear(t) * sum(
            S(k, t) / (2 if 2 * k == m else 1) for k in range(m // 2 + 1)
        )

    def small_rank_half(t):
        lam = v[1] ** 2 / (v[2] * (q**2 - 1))
        if n == 3:
            endpoint = (1 - lam) - q**2 * (1 - q * lam) * t
            middle = (q**2 - 1) * lam * t * evaluate(p, q * t) / (2 * q ** (g - 1))
            return v[2] * (evaluate(p, t) * endpoint - middle)
        z = q**2 * t
        y = v[1] * v[2] / v[3]
        mu = y / (q**3 - 1)
        eta = mu * (1 - (q**3 - 1) * lam / (q**2 - 1))
        a = (
            (1 - z) * (1 - q * z)
            - mu * (1 - z) * (1 - q**2 * z)
            - eta * (1 - q * z) * (1 - q**2 * z)
        )
        b = (1 - q * z) - lam * (1 - q**2 * z)
        return v[3] * (
            evaluate(p, t) * a - y * q ** (-g - 1) * z * evaluate(p, q * t) * b
        )

    h = interpolate([half(R(-a)) for a in range(1, D + 1)])
    f = interpolate([full(R(-a)) for a in range(1, 2 * g + 2)])
    require(
        f[0] > 0 and all(f[-1 - i] == Q ** (g - i) * f[i] for i in range(g + 1)),
        "reciprocity or normalization",
    )
    for a in range(D + 1, 2 * D + 4):
        t = R(-a)
        require(
            evaluate(f, t) == full(t) and evaluate(h, t) == half(t), "interpolation"
        )
        if n in (3, 4):
            require(evaluate(h, t) == small_rank_half(t), "small-rank closed form")
        reflected = (-1) ** (n + 1) * Q ** (D // 2) * t**D
        # In the T variable odd D has an extra sqrt(Q), rational at even n.
        if D % 2:
            reflected *= q ** (n // 2)
        require(
            half(t) + reflected * half(1 / (Q * t))
            == full(t) * prod(1 - q**j * t for j in range(1, n)),
            "reflection",
        )
    require(scaled_schur(h, int(Q)) == m // 2, "disk count")
    # Interpolate each partial sum after clearing, then evaluate at its pole.
    for j in range(1, n):
        t0 = q ** (-j)
        samples = [
            clear(R(-a)) * sum(S(k, R(-a)) for k in range(j)) for a in range(1, D + 2)
        ]
        residue = evaluate(interpolate(samples), t0) / prod(
            1 - q**a * t0 for a in range(n + 1) if a != j
        )
        expected = q ** (-(g - 1) * j) * sum(
            x * y / (1 - q ** (a + b - 1))
            for a, x in row(j).items()
            for b, y in row(n - j).items()
        )
        require(residue == expected, "partial residue")
        if 2 * j == n:
            require(residue < 0, "central sign")


def main():
    for q in (2, 3):
        s = R(2 * q + 1, 3)  # strictly between sqrt(q) and q for these q
        pair = product([1, -s], [1, -R(q) / s])
        quartet = product([1, 0, s * s], [1, 0, (R(q) / s) ** 2])
        for p in ([1], pair, quartet, product(pair, quartet)):
            for n in range(2, 10):
                check(q, p, n)
        print(
            f"q={q}: genera 0 to 3, ranks 2 to 9, all interpolation, residue and disk checks passed."
        )


if __name__ == "__main__":
    main()
