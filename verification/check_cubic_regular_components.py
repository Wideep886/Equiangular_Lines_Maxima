#!/usr/bin/env python3
"""Check the polynomial and order identities for the cubic cosine proof."""

from itertools import product

F = (40, -44, 3, 2)
DEGREES = (100, 102, 104, 94, 101)
ROWS = (
    ((20, 15, 12, 1, 0), 0, 48, (6, 1), (24,)),
    ((-30, 30, 10, 0, 2), 0, 12, (-1, 1), (6,)),
    ((545, -1375, -315, 0, 0), 271, -332, (-2, 0, 1), (-218, -166)),
)


def add(*polys):
    size = max(map(len, polys))
    coeffs = [sum(p[i] for p in polys if i < len(p)) for i in range(size)]
    while len(coeffs) > 1 and coeffs[-1] == 0:
        coeffs.pop()
    return tuple(coeffs)


def mul(left, right):
    result = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i + j] += a * b
    return tuple(result)


def evaluate(poly, at):
    result = 0
    for coefficient in reversed(poly):
        result = result * at + coefficient
    return result


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    assert [evaluate(F, x) > 0 for x in (-100, 0, 2, 4)] == [False, True, False, True]
    assert all(evaluate(F, x) % 3 == 1 for x in range(3))
    linear_poles = tuple((100 - degree, 1) for degree in DEGREES[:3])
    partial = (mul(linear_poles[1], linear_poles[2]),
               mul(linear_poles[0], linear_poles[2]),
               mul(linear_poles[0], linear_poles[1]))
    poles = mul(partial[0], linear_poles[0])
    assert add(mul((2,), poles), mul((5,), add(*partial))) == F

    shift = (0,)
    for coefficient in reversed(F):
        shift = add(mul(shift, (-100, 1)), (coefficient,))
    assert shift[-3:] == (59356, -597, 2)
    assert (-597 + 2 * 59356) % 4 == 3
    print("Cubic root intervals, irreducibility modulo 3, and order congruence verified")

    for index, (orders, w, count, denominator, factor) in enumerate(ROWS, 1):
        polynomial = mul(
            denominator,
            add(*(mul((a,), p) for a, p in zip(orders[:3], partial, strict=True))),
        )
        if index <= 2:
            assert denominator == (100 - DEGREES[2 + index], 1)
            extra = (orders[2 + index],)
        else:
            extra = (4 * w, 3 * w)
        polynomial = add(polynomial, mul(extra, poles))
        assert polynomial == mul(factor, F)
        assert sum(orders) + 3 * w == count
        print(f"Row {index}: zero resolvent change, vertex change {count}")

    assert {(15 - 332*j + 12*k) % 48 for j, k in product(range(3), range(51, 55))} == (
        set(range(3, 48, 4))
    )
    assert {(15 + 12*k) % 48 for k in range(51, 55)} == set(range(3, 48, 12))
    assert min(2 * k for k in range(51, 55)) >= 102
    assert min(271 * j for j in (1, 2)) >= 101
    print("Full attainment residue d = 2 modulo 4; regular-component residue d = 2 modulo 12")


if __name__ == "__main__":
    main()
