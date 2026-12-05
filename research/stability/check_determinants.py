"""Independent checks of the Cauchy series, elliptic pencil, and boundary identities."""

from functools import cache
from itertools import combinations, pairwise
from math import prod

import sympy as sp


def require(equal, label):
    if not equal:
        raise ArithmeticError(label)


@cache
def compositions(size):
    if size == 0:
        return ((),)
    return tuple(
        (a,) + rest for a in range(1, size + 1) for rest in compositions(size - a)
    )


def weight(parts, q, masses):
    return prod(masses[i] for i in parts) / prod(
        (1 - q ** (a + b) for a, b in pairwise(parts)), start=sp.S.One
    )


def blocks(q, masses):
    @cache
    def block(size, y):
        if size == 0:
            return sp.S.One
        return sum(
            weight(parts, q, masses) / (1 - q ** parts[-1] * y)
            for parts in compositions(size)
        )

    return block


def multiply(a, b, d):
    return sum(a[j] * b[d - j] for j in range(d + 1))


def check_series(q, masses):
    n = len(masses) - 1
    block = blocks(q, masses)
    tau = [sp.S.One] + [sp.S.Zero] * n
    points = [sp.Rational(-2), sp.Rational(2, 5), q**2]
    points = [y for y in points if all(q**j * y != 1 for j in range(1, n + 1))]
    numerator = {y: tau.copy() for y in points}
    for count in range(1, n + 1):
        if count * (count + 1) // 2 > n:
            break
        for indices in combinations(range(1, n + 1), count):
            degree = sum(indices)
            if degree > n:
                continue
            C = sp.Matrix([[1 / (q ** (i + j) - 1) for j in indices] for i in indices])
            coeff = C.det() * prod(masses[j] for j in indices)
            require(coeff > 0, "principal minor")
            tau[degree] += coeff
            for y in points:
                numerator[y][degree] += coeff * prod(
                    q**j * (q**j - y) / (1 - q**j * y) for j in indices
                )
    sigma = [block(i, 0) for i in range(n + 1)]
    potential = [sp.S.One]
    for d in range(1, n + 1):
        require(multiply(sigma, tau, d) == q ** (2 * d) * tau[d], "mass series")
        potential.append(
            q**d * sigma[d] - sum(potential[i] * sigma[d - i] for i in range(d))
        )
    s = 1 / q
    for y in points:
        B = [block(i, y) for i in range(n + 1)]
        for d in range(1, n + 1):
            require(multiply(tau, B, d) == numerator[y][d], "Cauchy determinant")
            error = (1 - s**d) * (y - s**d) * B[d] + s ** (2 * d) * sum(
                potential[j] * B[d - j] for j in range(1, d + 1)
            )
            require(error == 0, "difference equation")


def elliptic_masses(q, N, upper):
    v = [sp.S.One, N / (q - 1)]
    for j in range(2, upper + 1):
        u = q ** (-j)
        v.append(sp.factor(v[-1] * (1 + N * u / ((1 - u) * (1 - q * u)))))
    return v


def check_pencil(q, N, upper=9):
    s = 1 / q
    masses = elliptic_masses(q, N, upper)
    block = blocks(q, masses)
    for m in range(1, upper + 1):
        # H times the secular matrix, with the square roots eliminated by similarity.
        for y in (sp.Rational(-3, 2), sp.Rational(7, 6), q, q**3):
            H = sp.zeros(m - 1)
            for j in range(1, m):
                H[j - 1, j - 1] = (
                    s + s**2 - N * s ** (2 * j + 2) / ((1 - s**j) * (y - s**j))
                )
                if j >= 2:
                    H[j - 1, j - 2], H[j - 2, j - 1] = s, s**2
            expected = -N * s**2 * H.det() / ((1 - s**m) * (y - s**m))
            require(expected == block(m, y), "elliptic tridiagonal pencil")
            if y >= q and N < 2 * (q + 1) and q >= 2:
                require(abs(expected) <= masses[1] * s**m / (y - s**m), "signed bound")


def check_obstructions():
    q, N, t = sp.symbols("q N t")
    x = q - 1
    p = 1 + (N - q - 1) * t + q * t**2
    masses = elliptic_masses(q, N, 4)
    delta = N
    for n in (3, 4):
        Q = q**n
        delta = sp.factor(N + (q ** (n - 1) - q) * delta / (q ** (n - 1) - 1 + delta))
        trace = 2 - delta
        coeff = [sp.S.Zero] * 5
        for k in range((n - 1) // 2 + 1):
            for left in compositions(k):
                for right in compositions(n - 1 - k):
                    omit = {k, k + 1, k + 1 + right[-1]}
                    factor = weight(left, q, masses) * weight(right, q, masses)
                    shape = p.subs(t, q**k * t)
                    if left:
                        e = k - left[-1]
                        omit.add(e)
                        shape *= -(q**e) * t
                    if 2 * k == n - 1:
                        factor /= 2
                    shape *= prod(1 - q**j * t for j in range(n + 1) if j not in omit)
                    poly = sp.Poly(shape, t)
                    for j in range(poly.degree() + 1):
                        coeff[j] += factor * poly.nth(j)
        b = -Q * trace * coeff[0] - Q * coeff[1] + coeff[3] + trace * coeff[4] / Q
        if n == 3:
            target = N * q**3 * (N + q**2 + q - 2) / (q - 1)
        else:
            d = [
                x**5 * (x + 2) ** 2 * (x**2 + 3 * x + 3) * (x**2 + 3 * x + 4),
                x**4 * (x + 2) * (3 * x**4 + 22 * x**3 + 65 * x**2 + 91 * x + 52),
                x**2 * (x + 2) * (3 * x**4 + 21 * x**3 + 48 * x**2 + 41 * x + 2),
                x * (x**4 + 10 * x**3 + 29 * x**2 + 30 * x + 5),
                x**2 + 3 * x + 1,
            ]
            den = x**2 * (
                N**2 + x * (x + 2) * (x + 3) * N + x**2 * (x + 2) * (x**2 + 3 * x + 3)
            )
            target = N * q**2 * sum(a * N**j for j, a in enumerate(d)) / den
        require(sp.cancel(b - target) == 0, "symbolic boundary obstruction")


if __name__ == "__main__":
    for q in map(sp.Rational, (2, 3, "5/2")):
        v = [sp.Rational(i * i + 2, i + 1) for i in range(10)]
        check_series(q, v)
        for N in (sp.Rational(1, 7), q + 1, 2 * (q + 1) - sp.Rational(1, 11)):
            check_pencil(q, N)
    print(
        "Cauchy determinants, difference equation, elliptic matrices, and signed bounds pass."
    )
    check_obstructions()
    print("Symbolic elliptic boundary identities pass in ranks 3 and 4.")
