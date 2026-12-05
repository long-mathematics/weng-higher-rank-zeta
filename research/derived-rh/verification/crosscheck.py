"""Recompute all finite coefficients from the Taylor series of Weng's sum."""

from collections import Counter
from fractions import Fraction as F

from verify import transforms


def direct_transforms(b, u, v, top):
    # The special values are written with positive powers of b throughout.
    weights = [F(1), F(1 + u + v + b*u + b*b, b-1)]
    for j in range(2, top):
        x = b**j
        reversed_value = x**4 + u*x**3 + v*x*x + b*u*x + b*b
        weights.append(weights[-1]*reversed_value / (x*(x-1)*(x-b)))

    # List individual compositions, retaining their first part and weight.
    # Reversal identifies the distributions of first and last parts.
    compositions = [[]]
    buckets = [[F(1)]]
    for total in range(1, top):
        items = [(total, weights[total])]
        for h in range(1, total):
            factors = {k: weights[h] / (1-b**(k+h))
                       for k in range(1, total-h+1)}
            items.extend((h, factors[k]*w) for k, w in compositions[total-h])
        compositions.append(items)
        row = [F(0)]*(total+1)
        for h, weight in items:
            row[h] += weight
        buckets.append(row)

    # Only moments of degrees zero through two enter the Taylor expansion.
    left = [(1, 0, 0)]
    right = [(1, 0, 0)]
    for k, row in enumerate(buckets[1:], 1):
        left.append((0, -sum(w*b**(k-h) for h, w in enumerate(row)),
                     -sum(w*b**(2*(k-h)) for h, w in enumerate(row))))
        right.append(tuple(sum(w*b**(i*h) for h, w in enumerate(row))
                           for i in range(3)))

    N = 1 + b + u
    z2 = v + (b+1)*u + b*b + b + 1
    outputs = {}
    for n in range(2, top+1):
        Q = b**n
        coeff = [F(0)]*3
        for k in range(n):
            middle = (F(1, b**k), N, b**k*z2)
            tail = right[n-1-k]
            for i in range(3):
                for j in range(3-i):
                    for h in range(3-i-j):
                        coeff[i+j+h] += left[k][i]*middle[j]*tail[h]*b**((k+1)*h)
        c0, c1, c2 = coeff
        if c0 <= 0:
            raise ArithmeticError((b, u, v, n, "constant term"))
        a = (c1-(Q+1)*c0)/c0
        c = (c2-(Q+1)*c1+Q*c0)/c0
        outputs[n] = a, c
    return outputs


def compare():
    table = {2: ((2,), (3,), (4,), (5,), (2, 2)), 3: ((2,), (3,)),
             4: ((2,),), 5: ((2,),), 7: ((2,),)}
    counts = Counter()
    for q, prefixes in table.items():
        for v in range(-2*q, 6*q+1):
            for u in range(-q-1, q+2):
                # Roots of z^2 + u*z + v-2q in [-2 sqrt(q),2 sqrt(q)].
                if (u*u < 4*(v-2*q) or u*u > 16*q or
                        v+2*q < 0 or 4*q*u*u > (v+2*q)**2):
                    continue
                max_initial = max(p[0] for p in prefixes)
                start = direct_transforms(q, F(u), F(v), max_initial)
                if start != transforms(q, F(u), F(v), max_initial):
                    raise ArithmeticError((q, u, v, "initial coefficients"))
                stages = {(r,): (q**r, a, c) for r, (a, c) in start.items()}
                for prefix in prefixes:
                    b, a, c = stages[prefix]
                    actual = direct_transforms(b, a, c, 12)
                    if actual != transforms(b, a, c, 12):
                        raise ArithmeticError((q, u, v, prefix, "derived coefficients"))
                    counts[q, prefix] += len(actual)
                    if (*prefix, 2) in prefixes:
                        stages[(*prefix, 2)] = (b*b, *actual[2])
    for (q, prefix), number in sorted(counts.items()):
        print(f"q={q}  prefix={prefix}  agreements={number}")
    print(f"Total coefficient pairs in agreement: {sum(counts.values())}")


if __name__ == "__main__":
    compare()
