"""Exact genus-two prefix calculation. Run with Python 3.9 or later."""

from collections import Counter
from fractions import Fraction as F
from itertools import count
from math import isqrt


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def margins(b, u, v):
    return (u*u - 4*v + 8*b, 16*b - u*u, v + 2*b,
            (v + 2*b)**2 - 4*b*u*u)


def numerator(b, u, v, t):
    return 1 + t*(u + t*(v + t*(b*u + t*b*b)))


def ordinary_inputs(q):
    for u in range(-q-1, q+2):
        for v in range(-2*q, 6*q+1):
            if min(margins(q, u, v)) >= 0:
                yield F(u), F(v)


def prime_power(q):
    for p in range(2, isqrt(q)+1):
        if q % p == 0:
            while q % p == 0:
                q //= p
            return q == 1
    return q >= 2


def transforms(b, u, v, top):
    """Return the two normalized coefficients at each rank from 2 to top."""
    powers = [b**i for i in range(2*top+2)]
    mass = numerator(b, u, v, 1) / F(b-1)
    masses = [F(1)]
    ending = [[F(0)]]
    sigma, first, last = [F(1)], [F(0)], [F(0)]
    outputs = {}
    for j in range(1, top+1):
        if j >= 2:
            t = F(1, powers[j])
            mass *= powers[j]*numerator(b, u, v, t) / ((1-t)*(1-b*t))
        masses.append(mass)
        # Delete the last part h and sum over the preceding last part k.
        row = [F(0)]*(j+1)
        row[j] = mass
        for h in range(1, j):
            row[h] = masses[h]*sum(ending[j-h][k] / (1-powers[k+h])
                                   for k in range(1, j-h+1))
        ending.append(row)
        sigma.append(sum(row))
        first.append(sum(row[h]*powers[h+1] for h in range(1, j+1)))
        last.append(sum(row[h]/powers[h] for h in range(1, j+1)))
        if j == 1:
            continue
        m, Q = j-1, powers[j]
        require(sigma[m] > 0, (b, u, v, j, "constant term"))
        mixed = sum(last[k]*sigma[m-k] for k in range(1, m))
        A = 1+b+u + (first[m]-last[m]-mixed)/sigma[m]
        B = sigma[j]/sigma[m]
        a = A-Q-1
        c = (Q-1)*B+2*Q-(Q+1)*A
        require(min(margins(Q, a, c)) > 0, (b, u, v, j, "quartic"))
        outputs[j] = a, c
    return outputs


def check():
    prefixes, ordinary = Counter(), Counter()
    largest_trace = F(0)
    smallest_margins = None

    def visit(q, ranks, b, u, v):
        nonlocal largest_trace, smallest_margins
        require(4 <= b < 64 and abs(u) <= b+1, (q, ranks, u, "trace bound"))
        largest_trace = max(largest_trace, abs(u)/(b+1))
        prefixes[q, ranks] += 1
        for n, (a, c) in transforms(b, u, v, 12).items():
            row = margins(b**n, a, c)
            if smallest_margins is None:
                smallest_margins = row
            else:
                smallest_margins = tuple(map(min, smallest_margins, row))
            if b**n < 64:
                visit(q, ranks+(n,), b**n, a, c)

    for q in range(2, isqrt(63)+1):
        if not prime_power(q):
            continue
        top = next(n for n in count(2) if q**n >= 64) - 1
        for u, v in ordinary_inputs(q):
            ordinary[q] += 1
            for n, (a, c) in transforms(q, u, v, top).items():
                visit(q, (n,), q**n, a, c)
    for (q, ranks), number in sorted(prefixes.items()):
        print(f"q={q}  prefix={ranks}  inputs={number}  outputs={11*number}")
    print(f"Ordinary inputs: {sum(ordinary.values())}")
    print(f"Derived prefix inputs: {sum(prefixes.values())}")
    print(f"Certified outgoing quartics: {11*sum(prefixes.values())}")
    print(f"Maximum normalized input trace: {largest_trace}")
    print("Minimum outgoing margins:", ", ".join(map(str, smallest_margins)))


if __name__ == "__main__":
    check()
