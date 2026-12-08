#!/usr/bin/env python3
"""Check the local span calculations in A.23, B.32, B.33, and B.37."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import prod


def rank(rows):
    pivots = {}
    for entries in rows:
        row = list(map(Fraction, entries))
        for column in range(len(row)):
            value = row[column]
            if value == 0:
                continue
            if column not in pivots:
                pivots[column] = [entry / value for entry in row]
                break
            pivot = pivots[column]
            row = [entry - value * coefficient
                   for entry, coefficient in zip(row, pivot)]
    return len(pivots)


def simplex_vertex(index, size):
    # Choose the first size-1 centered vertices as a basis.
    return tuple(int(index == j) if index < size - 1 else -1
                 for j in range(size - 1))


def check_full_rectangular_cells():
    # A nine-word selection bijects onto the two triangle symbols and gives
    # a proper coloring of their 3-by-3 grid by four tetrahedron symbols.
    color_rows = tuple(permutations(range(4), 3))
    triangle_coordinates = [
        tuple(int(j == i) for j in range(8)) for i in range(4, 8)
    ]
    ranks = Counter()
    for colors in product(color_rows, repeat=3):
        if any(len(set(column)) != 3 for column in zip(*colors)):
            continue
        rows = [
            (1,) + simplex_vertex(colors[i][j], 4)
            + simplex_vertex(i, 3) + simplex_vertex(j, 3)
            for i, j in product(range(3), repeat=2)
        ]
        span_rank = rank(rows)
        assert rank(rows + triangle_coordinates) == span_rank
        ranks[span_rank] += 1
    assert ranks == {7: 48, 8: 1_008}
    print("B.32: 1056 full rectangular selections, ranks 7 (48) and 8 (1008)")
    print("B.32: both triangle spaces lie in each of those spans")


def check_matching_ranks():
    for size, negative_size, expected in (
        (3, 3, {6: 2}),
        (4, 3, {7: 11}),
        (4, 4, {7: 3, 8: 6}),
    ):
        vertices = [simplex_vertex(i, size) for i in range(size)]
        # Normalize the full positive slice to the identity matching. For a
        # partial negative slice permute the missing domain index to the end.
        positive = [(1, 1) + vertex + vertex for vertex in vertices]
        ranks = Counter()
        for matching in permutations(range(size), negative_size):
            if any(i == j for i, j in enumerate(matching)):
                continue
            rows = positive + [
                (1, -1) + vertices[i] + vertices[j]
                for i, j in enumerate(matching)
            ]
            span_rank = rank(rows)
            if size == negative_size == 4 and span_rank == 7:
                assert all(matching[matching[i]] == i for i in range(4))
                values = tuple(1 if i in (0, matching[0]) else -1 for i in range(4))
                normal = (0, 0) + values[:3] + tuple(-v for v in values[:3])
                assert all(sum(a * b for a, b in zip(row, normal)) == 0 for row in rows)
            ranks[span_rank] += 1
        assert ranks == expected
        counts = ", ".join(f"{value} ({count})" for value, count in sorted(ranks.items()))
        print(f"A.23/B.37: n={size}, {size + negative_size} words, rank counts {counts}")
    print("B.37: each rank-seven full edge selection has the two-plus-two normal")


def check_tetrahedron_cross_polytope():
    # Scale the tetrahedron and the cross-polytope in their separate factors
    # to use integer coordinates. Each full selection uses all six signed
    # cross vertices. Different rays must use disjoint tetrahedron symbols.
    tetrahedron = [v for v in product((-1, 1), repeat=3) if prod(v) == 1]
    cross_vertices = [
        tuple(sign if i == axis else 0 for i in range(3))
        for axis, sign in product(range(3), (-1, 1))
    ]
    count = 0
    for symbols in product(range(4), repeat=6):
        if sum(len(set(symbols[i:i + 2])) for i in (0, 2, 4)) != len(set(symbols)):
            continue
        rows = [(1,) + tetrahedron[symbol] + cross
                for symbol, cross in zip(symbols, cross_vertices)]
        assert rank(rows) == 6
        assert rank([row[:1] + row[4:] for row in rows]) == 4
        count += 1
    assert count == 96
    print("B.33: 96 full tetrahedron–cross-polytope selections, all rank 6")
    print("B.33: an annihilator zero on the tetrahedron is zero on the mean and cross factors")


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    check_full_rectangular_cells()
    check_matching_ranks()
    check_tetrahedron_cross_polytope()


if __name__ == "__main__":
    main()
