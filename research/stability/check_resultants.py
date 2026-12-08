"""Boundary exclusion at q=2 by signed coefficients. See RESULTANTS.md."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import pairwise
from math import prod

from check_composition_audit import scaled_schur
from flint import fmpq as R
from flint import fmpq_mpoly_ctx

ring = fmpq_mpoly_ctx.get(("u", "v", "T"))
u, v, T = ring.gens()


def compositions(m):
    if m == 0:
        yield ()
    for first in range(1, m + 1):
        for tail in compositions(m - first):
            yield (first,) + tail


def half(g, n, p):
    """Clear each literal cut separately in the original T variable."""
    m = n - 1
    masses = [1, p(1)]
    for j in range(2, n):
        x = R(1, 2**j)
        masses.append(masses[-1] * 2 ** ((g - 1) * j) * p(x) / ((1 - x) * (1 - 2 * x)))

    def weight(parts):
        denominator = prod(1 - 2 ** (a + b) for a, b in pairwise(parts))
        return prod(masses[a] for a in parts) * R(1, denominator)

    h = 0
    for k in range(m // 2 + 1):
        scale = R(1, (2 if 2 * k == m else 1) * 2 ** ((g - 1) * k))
        for left in compositions(k):
            for right in compositions(m - k):
                poles = {k, k + 1, k + 1 + right[-1]}
                term = scale * weight(left) * weight(right) * p(2**k * T)
                if left:
                    j = k - left[-1]
                    poles.add(j)
                    term *= -(2**j) * T
                h += term * prod(1 - 2**j * T for j in range(n + 1) if j not in poles)
    return h / masses[1]  # exact polynomial division, positive divisor on the chart


def certificates(c, Q):
    """Endpoint product and resultant of the two Laurent projections."""
    even = sum(a / Q ** (i // 2) for i, a in enumerate(c) if i % 2 == 0)
    odd = sum(a / Q ** (i // 2) for i, a in enumerate(c) if i % 2 == 1)
    d = len(c) - 1
    w = d // 2
    Y = T  # c contains only u,v. Reuse variable index 2 for the trace.
    A, B = 2 * c[w], 0
    s0, s1, b0, b1 = 2, Y, 0, 1
    for i in range(1, d - w + 1):
        lo = c[w - i] if i <= w else 0
        hi = c[w + i] / Q**i
        A += (hi + lo) * s1
        B += (hi - lo) * b1
        s0, s1 = s1, Y * s1 - Q * s0
        b0, b1 = b1, Y * b1 - Q * b0
    return even**2 - odd**2 / Q, A.resultant(B, 2)


def pair(x, t):
    return (1 + x) * (1 + 2 * t * t) - 3 * (1 - x) * t


def signed_size(poly):
    coeffs = poly.coeffs()
    if not coeffs or poly.degrees()[2] != 0:
        raise ArithmeticError("empty certificate or trace variable remaining")
    sign = 1 if coeffs[0] > 0 else -1
    if any(sign * a <= 0 for a in coeffs):
        raise ArithmeticError("mixed coefficient signs")
    return sign * len(coeffs)


def check(g, n, name, p, expected, direct):
    h = half(g, n, p)
    d = 2 * g + n - 2
    if h.degrees()[2] != d:
        raise ArithmeticError("unexpected half degree")
    terms = h.to_dict()
    c = [
        ring.from_dict({(i, j, 0): a for (i, j, k), a in terms.items() if k == s})
        for s in range(d + 1)
    ]
    Q = 2**n
    sizes = tuple(map(signed_size, certificates(c, Q)))
    if direct:
        # (Q*T)^d h(1/(Q*T)) shares every possible boundary zero with h.
        reverse = ring.from_dict(
            {(i, j, d - k): a * Q ** (d - k) for (i, j, k), a in terms.items()}
        )
        sizes += (signed_size(h.resultant(reverse, 2)),)
    if sizes != expected[: len(sizes)]:
        raise ArithmeticError((name, n, sizes, expected))
    # At u=v=1 sum the coefficients of each parameter polynomial.
    seed = [Fraction(str(sum(a.coeffs()))) for a in c]
    count = scaled_schur(seed, Q)
    if count != (n - 1) // 2:
        raise ArithmeticError((name, n, count))
    extra = f", direct {sizes[2]:+}" if direct else ""
    print(f"g={g} n={n} {name}: endpoint {sizes[0]:+}, resultant {sizes[1]:+}, disk {count}{extra}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--direct", action="store_true", help="also eliminate T without projection")
    direct = parser.parse_args().direct
    elliptic = [(9, 19, -37), (10, 24, 56), (-13, 40, 79), (-14, -47, -106), (17, -69, -137)]
    for n, sizes in enumerate(elliptic, 5):
        check(1, n, "real", lambda t: pair(u, t), sizes, direct)
    check(2, 6, "real", lambda t: pair(u, t) * pair(v, t), (100, 1156, 5776), direct)
    check(
        2,
        6,
        "conjugate",
        lambda t: (1 + v) * pair(u, t) ** 2 + 4 * u * v * t * t,
        (219, 2481, 12621),
        direct,
    )
