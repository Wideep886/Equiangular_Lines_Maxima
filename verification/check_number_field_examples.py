#!/usr/bin/env python3
"""Check the polynomial and interpolation identities in §9.4 and Appendix A."""

from fractions import Fraction
from math import prod


def polynomial(coefficients, value):
    result = 0
    for coefficient in coefficients:
        result = result * value + coefficient
    return result


def numerator(poles, residues, value):
    return sum(
        residue * prod(value - other for other in poles if other != pole)
        for pole, residue in zip(poles, residues)
    )


def verify_examples():
    # The quotient for K2 plus seven isolates has trace 5 and determinant -20.
    a, b, c, d = -1, 7, 2, 6
    assert a + d == 5 and a * d - b * c == -20
    assert 10**2 < 105 < 11**2 and 105 % 8 == 1
    for x in range(3):
        assert (x - 1) ** 2 - 7 * (3 - x) == polynomial((1, 5, -20), x)
        assert polynomial((1, 5, -20), 2 * x + 1) == 2 * polynomial((2, 7, -7), x)
        assert polynomial((1, -15, 30), 2 * x + 1) == 2 * polynomial((2, -13, 8), x)

    poles = (1, 5, 9)
    f = (1, -15, 30)
    residues = tuple(
        Fraction(4 * polynomial(f, t), prod(t - u for u in poles if u != t)) for t in poles
    )
    assert residues == (2, 5, -3) and sum(residues) == 4
    n0 = sum((t - 1) // 4 * v for t, v in zip(poles, residues))
    assert n0 == -1 and (n0 - 1) % 4 == 2
    assert polynomial(f, 1) > 0 > polynomial(f, 5) and polynomial(f, 9) < 0
    print("Q(sqrt(105)): both minimal polynomials, the nine-line quotient, and the residues checked")

    # The quotient of I + 3A - J for K2 plus an isolate has trace 2 and determinant -2.
    a, b, c, d = 2, -1, -2, 0
    assert a + d == 2 and a * d - b * c == -2
    for x in range(3):
        assert polynomial((1, -2, -2), 1 + 3 * x) == 3 * polynomial((3, 0, -1), x)
    print("Appendix A: the three-point quotient and the polynomial 3T^2 - 1 checked")

    poles = (0, 2, 4, 8)
    v, u, x = (1, 5, -3, 0), (9, 20, 18, 25), (0, 10, -12, 0)
    assert tuple(t * a for t, a in zip(poles, v)) == x
    assert (sum(v), sum(u), sum(x)) == (3, 72, -2)
    f = (3, -20, 8)
    # Identities of degree at most three, checked at four distinct arguments.
    for t in (1, 3, 5, 7):
        assert polynomial((1, -22, 45), 1 + 3 * t) == 3 * polynomial(f, t)
        assert numerator(poles, v, t) == (t - 8) * polynomial(f, t)
        assert numerator(poles, u, t) == (24 * t - 72) * polynomial(f, t)
    assert polynomial(f, 0) > 0 > polynomial(f, 2)
    assert polynomial(f, 4) < 0 < polynomial(f, 8)
    assert polynomial(f, Fraction(16, 3)) < 0 and Fraction(16, 3) ** 2 > 28
    assert (sum(x) - 1) % 3 == 0
    print("Appendix A: the quadratic interpolation, spectral inequality, and residue class checked")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python with assertions enabled.")
    verify_examples()
