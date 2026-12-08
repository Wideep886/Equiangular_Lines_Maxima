#!/usr/bin/env python3
"""Check the finite constructions at 1/6 and the local witnesses at 1/4."""

from fractions import Fraction as Q
from itertools import combinations, product


def coronal_and_negative_count(n, edges):
    """Eliminate 5I - 2A by symmetric Schur complements."""
    matrix = [[Q(5 if i == j else 0) for j in range(n)] for i in range(n)]
    for i, j in edges:
        assert i != j and matrix[i][j] == 0
        matrix[i][j] = matrix[j][i] = Q(-2)

    rhs = [Q(1)] * n
    negative = 0
    coronal = Q(0)
    for k in range(n):
        pivot = matrix[k][k]
        # All leading principal determinants are odd, since 5I - 2A is I mod 2.
        assert pivot
        negative += pivot < 0
        coronal += rhs[k] ** 2 / pivot
        for i in range(k + 1, n):
            factor = matrix[i][k] / pivot
            rhs[i] -= factor * rhs[k]
            for j in range(k + 1, n):
                matrix[i][j] -= factor * matrix[k][j]
    return coronal, negative


def check_one_sixth():
    triangle_with_leaves = [(0, 1), (0, 2), (1, 2), (0, 3), (0, 4), (0, 5)]
    subdivided = []
    for a, b in ((2, 3), (4, 5), (6, 7)):
        subdivided.extend(((0, a), (a, b), (b, 1)))
    for root, u, v, z1, z2 in ((0, 8, 9, 10, 11), (1, 12, 13, 14, 15)):
        subdivided.extend(((root, u), (u, v), (v, z1), (v, z2)))

    rows = [
        ("K4", 4, list(combinations(range(4), 2)), Q(3), 7, 7),
        ("K3,3", 6, list(product(range(3), range(3, 6))), Q(5), 11, 31),
        ("K4-e", 4, list(combinations(range(4), 2))[1:], Q(31), 35, 159),
        ("L + K1,6", 13, triangle_with_leaves + [(6, i) for i in range(7, 13)],
         Q(126), 139, 643),
        ("L", 6, triangle_with_leaves, Q(185), 191, 931),
        ("X2", 16, subdivided, Q(2137, 3), 743, 2183),
    ]
    covered = set()
    for name, h, edges, target, start, stop in rows:
        coronal, negative = coronal_and_negative_count(h, edges)
        assert negative == 1 and coronal == -1 - target, (name, coronal, negative)
        for order in range(start, stop + 1, 4):
            excess = (15 * target - 3 * (order - h)) / 4
            assert excess.denominator == 1 and excess >= 0
            cycle = int(excess // 3) if excess >= 9 else 0
            edges_to_add = int(excess) - 3 * cycle
            isolates = order - h - 2 * edges_to_add - cycle
            assert isolates >= 0 and edges_to_add >= 0 and (cycle == 0 or cycle >= 3)
            # For an r-regular component of order m the coronal is m/(5-2r).
            # All added components have degree at most two, so their blocks are positive definite.
            padding = Q(isolates, 5) + Q(2 * edges_to_add, 3) + cycle
            assert coronal + padding == -1
            covered.add(order)
        print(f"1/6 {name}: coronal {coronal}, one negative direction, orders {start}--{stop}")

    assert covered == set(range(7, 2184, 4))
    print(f"1/6: all {len(covered)} orders 7 through 2183 checked")


def check_one_fourth():
    cases = [
        ("claw", (9, 5, 5, 5), [(0, 1), (0, 2), (0, 3)], 22, Q(-36)),
        ("path", (3, 5, 5, 3), [(0, 1), (1, 2), (2, 3)], 46, Q(-8)),
        ("triangle", (1, 1, 1), list(combinations(range(3), 2)), 7, Q(-3, 2)),
    ]
    for name, weights, edges, s, expected in cases:
        local = Q(3, 2) * sum(x * x for x in weights)
        local -= 2 * sum(weights[i] * weights[j] for i, j in edges)
        assert local == expected
        bound = local + Q(3 * sum(weights) ** 2, 2 * (s + 3))
        assert bound < 0
        if name == "claw":
            assert local + Q(3 * sum(weights) ** 2, 2 * (21 + 3)) == 0
        print(f"1/4 {name}: bound {bound} with {s} nonneighbors")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python with assertions enabled.")
    check_one_sixth()
    check_one_fourth()
