"""Sign certificate for the (SL4,P2,2) family, using SymPy's exact QQ(b).

Run with Python and SymPy. Installing python-flint optionally speeds up
arithmetic. Each test is a sign test on all coefficients after b -> b+3.
"""

from itertools import permutations
from sympy import QQ
from sympy.polys.fields import field


def sign_check():
    coefficient_field, b = field("b", QQ)
    q = b**2

    def zeta(y):
        return (1 + b * y) ** 6 / (y**2 * (1 - y) * (1 - q * y))

    # Relative residue of a zeta pole and of a rational pole in an
    # unmarked coordinate. The common factor 1/log(q) is omitted.
    mass = (1 + b) ** 6 / ((q - 1) * zeta(q**-2))

    def residue(t):
        def root(i, j):
            marked_coefficient = int(i <= 1) - int(j <= 1)
            return q ** (i - j) * t**marked_coefficient

        total = coefficient_field.zero
        contributing = 0
        for w in permutations(range(4)):
            if any(w[i + 1] > w[i] + 1 for i in (0, 2)):
                continue
            contributing += 1
            term = mass ** sum(w[i] > w[i + 1] for i in (0, 2))
            for j in range(3):
                i, k = w.index(j), w.index(j + 1)
                if i in (0, 2) and k == i + 1:
                    continue
                term /= 1 - q * root(i, k)
            for i in range(4):
                for j in range(i + 1, 4):
                    if w[i] < w[j] or (i in (0, 2) and j == i + 1):
                        continue
                    y = root(i, j)
                    term *= zeta(y) / zeta(y / q)
            total += term
        assert contributing == 14
        return total * zeta(t / q**3) * zeta(t / q**4)

    for exponent, expected_num_degree, expected_den_degree, sign in (
        (2, 126, 108, 1),
        (1, 106, 88, -1),
    ):
        value = residue(q + q ** (-exponent))
        a, c = value.numer, value.denom
        assert (a.degree(), c.degree()) == (expected_num_degree, expected_den_degree)
        (x,) = coefficient_field.ring.gens
        a, c = a.compose(x, x + 3), c.compose(x, x + 3)
        for poly, direction in ((a, sign), (c, 1)):
            assert all(direction * poly[(i,)] > 0 for i in range(poly.degree() + 1))
        print(
            "t=q+q^(-%d), translated polynomial degrees %d/%d, sign %+d"
            % (exponent, a.degree(), c.degree(), sign)
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required.")
    sign_check()
