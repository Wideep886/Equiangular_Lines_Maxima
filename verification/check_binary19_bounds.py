#!/usr/bin/env python3
"""Check the finite Golay data and arithmetic in the v2 dimension-19 proof.

The rank and support reductions in the manuscript supply the hypotheses for
these checks. Run with Python 3.9 or later and enable assertions.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb


def weight(word):
    return bin(word).count("1")


def points(word):
    return [1 << i for i in range(24) if word & (1 << i)]


def golay_words():
    # Cyclic binary Golay generator, with the parity extension at position 23.
    generator = sum(1 << i for i in (0, 1, 5, 6, 7, 9, 11))
    words = [0]
    for i in range(12):
        words += [word ^ (generator << i) for word in words]
    return [word | ((weight(word) % 2) << 23) for word in words]


def check_quintets(octads):
    through = defaultdict(list)
    for octad in octads:
        for triple in combinations(points(octad), 3):
            mask = sum(triple)
            through[mask].append(octad ^ mask)

    assert len(through) == comb(24, 3)
    for triple, blocks in through.items():
        assert len(blocks) == len(set(blocks)) == 21
        pair_counts = Counter(pair for block in blocks for pair in combinations(points(block), 2))
        assert len(pair_counts) == comb(21, 2) and set(pair_counts.values()) == {1}
        for mark in points(((1 << 24) - 1) ^ triple):
            remaining = [block for block in blocks if not block & mark]
            degree = Counter(point for block in remaining for point in points(block))
            assert len(remaining) == 16 and len(degree) == 20 and set(degree.values()) == {4}
    print("Quintets: 2,024 residual designs and 42,504 one-coordinate markings checked")


def check_triples(octads):
    full = (1 << 24) - 1
    for octad in octads:
        partitions = defaultdict(set)
        for other in octads:
            inside = other & octad
            if weight(inside) == 4:
                partitions[other ^ inside].add(inside)
        for interiors in partitions.values():
            assert len(interiors) == 2 and {octad ^ t for t in interiors} == interiors

        for marked_two in points(full ^ octad):
            blocks = [points(outside ^ marked_two) for outside in partitions if outside & marked_two]
            pair_counts = Counter(pair for block in blocks for pair in combinations(block, 2))
            degree = Counter(point for block in blocks for point in block)
            assert len(blocks) == 35 and len(degree) == 15 and set(degree.values()) == {7}
            assert len(pair_counts) == comb(15, 2) and set(pair_counts.values()) == {1}

    # In S(2,3,15), the deleted pair lies in one triple. Its third point
    # loses one block and every other remaining point loses two blocks.
    assert 35 - (2 * 7 - 1) == 22
    assert 6 + 12 * 5 == 3 * 22
    assert 35 - (3 * 7 - comb(3, 2)) == 17
    print("Triples: complementary partitions and all 12,144 S(2,3,15) designs checked")


def check_dodecads(octads, dodecads):
    for dodecad in dodecads:
        partitions = defaultdict(set)
        for octad in octads:
            inside = octad & dodecad
            if weight(inside) == 6:
                partitions[octad ^ inside].add(inside)
        assert len(partitions) == comb(12, 2)
        for interiors in partitions.values():
            assert len(interiors) == 2 and {dodecad ^ t for t in interiors} == interiors
    print("Dodecads: all 2,576 families of complementary partitions checked")


def compatible(selections, count, internal_square):
    for rows in combinations(selections, count):
        if all(abs(internal_square + sum(x * y for x, y in zip(a, b))) == 1
               for a, b in combinations(rows, 2)):
            yield rows


def check_sign_cells():
    quintet = [row for row in product((-1, 1), repeat=5) if row.count(-1) % 2 == 0]
    assert any(compatible(quintet, 5, 0)) and not any(compatible(quintet, 6, 0))

    triple = list(product((-1, 1), repeat=3))
    full_cells = list(compatible(triple, 4, 2))
    assert full_cells and not any(compatible(triple, 5, 2))
    for first, *others in full_cells:
        a, b, c = [tuple(y - x for x, y in zip(first, row)) for row in others]
        determinant = (a[0] * (b[1] * c[2] - b[2] * c[1])
                       - a[1] * (b[0] * c[2] - b[2] * c[0])
                       + a[2] * (b[0] * c[1] - b[1] * c[0]))
        assert determinant
    for i in range(3):
        assert all(len({row[i] for row in rows}) == 2 for rows in compatible(triple, 3, 2))

    dodecad = list(product((-1, 1), repeat=2))
    assert any(compatible(dodecad, 2, 3)) and not any(compatible(dodecad, 3, 3))
    print("Sign cells: capacities 5, 4, 2; triple span and fixed-sign bounds checked")


def check_bound_arithmetic():
    target = 73
    support = target - 57
    assert support == 16
    assert 5 * (16 - min(k * (5 - k) for k in range(1, 5))) == 60
    assert 5 * 16 - (5 * 4 - comb(5, 2)) == 70

    assert 8 < support and 3 * target // support == 13 and 4 * 17 == 68
    minimum_triples = (target + 3) // 4
    rank_lower_bound = 4 / (1 - Fraction(9, 13) + Fraction(6, minimum_triples))
    assert minimum_triples == 19 and rank_lower_bound == Fraction(494, 77) > 6
    assert 3 * 5 < support and 2 * 6 < support

    assert 2 * target // support == 9 and 2 * comb(9, 2) == 72
    print("Dimension 19: projection-support and integer bounds checked for target 73")


def main():
    if not __debug__:
        raise SystemExit("Enable Python assertions to run this checker.")
    words = golay_words()
    assert len(words) == len(set(words)) == 4096
    assert Counter(map(weight, words)) == {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}
    octads = [word for word in words if weight(word) == 8]
    dodecads = [word for word in words if weight(word) == 12]
    five_subsets = Counter(subset for octad in octads for subset in combinations(points(octad), 5))
    assert len(five_subsets) == comb(24, 5) and set(five_subsets.values()) == {1}
    assert all(weight(a & b) in (0, 2, 4) for a, b in combinations(octads, 2))
    print("Golay: all 4,096 words and 42,504 five-subsets checked")
    check_quintets(octads)
    check_triples(octads)
    check_dodecads(octads, dodecads)
    check_sign_cells()
    check_bound_arithmetic()


if __name__ == "__main__":
    main()
