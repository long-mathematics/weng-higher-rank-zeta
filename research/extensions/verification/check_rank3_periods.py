"""Independent B3 and C3 certificate by enumeration of signed permutations."""

from fractions import Fraction as F
from itertools import permutations, product
from collections import Counter

q = 9


def Z(z):
    return (1 + 3 * z) ** 6 / z**2 / (1 - z) / (1 - 9 * z)


def neg(v):
    return tuple(-x for x in v)


def run(last, p, lo, hi, expect_c, expect_sign):
    # last is the length factor of the last simple root; coroot is 2/last.
    l, h = F(lo), F(hi)
    c3 = 2 // last
    cor = [(1, -1, 0), (0, 1, -1), (0, 0, c3)]

    def coord(v):
        return (v[0], v[0] + v[1], F(sum(v), c3))

    def ij(i, j, s=1):
        return tuple(int(k == i) + s * int(k == j) for k in range(3))

    positive = [
        ij(i, j, s) for i in range(3) for j in range(i + 1, 3) for s in [1, -1]
    ] + [tuple(c3 * int(k == i) for k in range(3)) for i in range(3)]
    roots = [
        ij(i, j, s) for i in range(3) for j in range(i + 1, 3) for s in [1, -1]
    ] + [tuple(last * int(k == i) for k in range(3)) for i in range(3)]

    # Compute c_P=2−<sum of positive Levi roots,alpha_p^vee> directly.
    def rootcoord(v):
        return (v[0], v[0] + v[1], F(sum(v), last))

    levi = [v for v in roots if not rootcoord(v)[p]]
    cp = 2 - sum(sum(x * y for x, y in zip(v, cor[p])) for v in levi)
    assert cp == expect_c and h * h < q**cp
    trans = {cor[i] for i in range(3) if i != p}
    special = []
    nreg = 0

    def arg(v):
        coords = coord(v)
        assert all(x == int(x) for x in coords)
        return int(coords[p]), int(sum(coords))

    def test(v, shift):
        k, j = arg(v)
        j += shift
        if k == 0:
            return
        for x in [j - 1, j]:
            z1, z2 = sorted([l**k, h**k])
            assert not z1 <= F(q) ** x <= z2, (cp, p, x, k)

    for perm in permutations(range(3)):
        for s in product([-1, 1], repeat=3):

            def action(v):
                return tuple(s[i] * v[perm[i]] for i in range(3))

            def inv(v):
                return tuple(s[perm.index(i)] * v[perm.index(i)] for i in range(3))

            r = [inv(v) for v in cor]
            inversions = [v for v in positive if neg(action(v)) in positive]
            for v in r:
                test(v, 0)
            for v in inversions:
                test(v, 0)
                test(v, 1)
            pol = []
            for v in r:
                k, j = arg(v)
                if k == 0 and j == 1:
                    assert v in trans
                    pol.append(v)
            for v in inversions:
                k, j = arg(v)
                if k == 0:
                    assert j >= 1
                    if j == 1:
                        assert v in trans
                        pol.append(v)
                    else:
                        nreg += 1
            assert len(pol) == len(set(pol))
            if set(pol) != trans:
                continue
            special.append((r, inversions))

    def evalat(t):
        total = 0
        mass = F(4096, 8) / Z(F(1, 81))
        normal = {}
        for r, ins in special:
            f = F(1)
            es = Counter()

            def vval(v):
                k, j = arg(v)
                return t**k / F(9) ** j

            for v in r:
                if v not in trans:
                    f /= 1 - 9 * vval(v)
            for v in ins:
                if v in trans:
                    f *= mass
                else:
                    y = vval(v)
                    f *= Z(y) / Z(y / 9)
                    k, j = arg(v)
                    es[k, j] += 1
                    es[k, j + 1] -= 1
            for key, d in es.items():
                if key[0] and key[1] >= 2:
                    normal[key] = max(normal.get(key, 0), -d)
            total += f
        normal = {key: v for key, v in normal.items() if v}
        for (k, j), e in normal.items():
            total *= Z(t**k / F(9) ** j) ** e
        return total, normal

    a, norm = evalat(l)
    b, _ = evalat(h)
    assert a * b < 0 and (a > 0) == (expect_sign == "+")
    print(
        "BC"[last - 1],
        p + 1,
        "c",
        cp,
        "special",
        len(special),
        "regular nonsimple Levi occurrences",
        nreg,
        "normal",
        norm,
        "sign",
        expect_sign,
        flush=True,
    )


if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

for row in [
    (1, 0, "81.001", "81.01", 5, "+"),
    (1, 1, "9.0001", "9.001", 4, "-"),
    (1, 1, "9.1", "10", 4, "+"),
    (1, 2, "81.001", "81.01", 6, "+"),
    (2, 1, "9.01", "9.1", 5, "+"),
    (2, 2, "9.00001", "9.0001", 4, "+"),
]:
    run(*row)
