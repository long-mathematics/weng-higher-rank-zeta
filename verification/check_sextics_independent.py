"""Compare all 860 interpolation results to a Taylor expansion at the origin."""
from fractions import Fraction as F
from itertools import product

from verify_sextics import coefficients, margins


def multiply(left, right):
    """Product in Q[T]/(T^4)."""
    return [sum(left[j] * right[i-j] for j in range(i+1)) for i in range(4)]


def taylor(u, v, w):
    q = 2
    polynomial = [1, u, v, w, 2*v, 4*u, 8]
    masses = [1, F(sum(polynomial))]
    for j in range(2, 6):
        t = F(1, q**j)
        zeta = sum(c*t**k for k, c in enumerate(polynomial)) / ((1-t)*(1-q*t))
        masses.append(q**(2*j)*masses[-1]*zeta)

    # Group signed composition weights by their last part.
    rows = [{}]
    for m in range(1, 6):
        row = {m: masses[m]}
        for part in range(1, m):
            row[part] = masses[part] * sum(
                weight/(1-q**(previous+part))
                for previous, weight in rows[m-part].items())
        rows.append(row)

    for n in range(3, 7):
        Q = q**n
        total = [F(0)]*4
        for k in range(n):
            other = n-1-k
            left = [1, 0, 0, 0] if k == 0 else [0] + [
                -sum(weight*q**((k-part)*i) for part, weight in rows[k].items())
                for i in range(1, 4)]
            right = [1, 0, 0, 0] if other == 0 else [
                sum(weight*q**((k+1+part)*i) for part, weight in rows[other].items())
                for i in range(4)]
            numerator = [polynomial[i]*q**(k*i) for i in range(4)]
            factors = (left, right, numerator,
                       [q**(k*i) for i in range(4)],
                       [q**((k+1)*i) for i in range(4)])
            term = [F(1, q**(2*k)), 0, 0, 0]
            for factor in factors:
                term = multiply(term, factor)
            total = [x+y for x, y in zip(total, term)]
        numerator = multiply(total, [1, -1-Q, Q, 0])
        if numerator[0] <= 0:
            raise ArithmeticError("nonpositive normalization")
        yield (n, *(c/numerator[0] for c in numerator[1:]))


def main():
    cases = 0
    for w, v, u in product(range(-56, 57), range(-2, 31), range(-8, 9)):
        if min(margins(2, u, v, w)) < 0:
            continue
        literal = list(coefficients(2, u, v, w, 6))
        if list(taylor(u, v, w)) != literal:
            raise ArithmeticError(f'coefficient discrepancy at {(u,v,w)}')
        cases += len(literal)
    if cases != 860:
        raise ArithmeticError(f'unexpected number of comparisons: {cases}')
    print("All 860 Taylor and interpolation coefficient triples agree.")


if __name__ == '__main__':
    main()
