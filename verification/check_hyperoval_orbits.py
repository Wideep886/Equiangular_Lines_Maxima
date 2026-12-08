#!/usr/bin/env python3
"""Check the affine S6 Burnside calculation for ninety-line hyperoval systems."""

from collections import Counter
from itertools import combinations, permutations
from math import factorial


VERTICES = tuple(range(6))
EDGES = tuple(combinations(VERTICES, 2))
EXPECTED = {
    (1, 1, 1, 1, 1, 1): (1, 2**24),
    (2, 1, 1, 1, 1): (15, 0),
    (2, 2, 1, 1): (45, 2**13),
    (2, 2, 2): (15, 2**15),
    (3, 1, 1, 1): (40, 2**10),
    (3, 2, 1): (120, 0),
    (3, 3): (40, 2**8),
    (4, 1, 1): (90, 0),
    (4, 2): (90, 0),
    (5, 1): (144, 2**4),
    (6,): (120, 2**5),
}


def bitset(indices):
    return sum(1 << index for index in indices)


def reduce_row(row, basis):
    while row:
        pivot = row.bit_length() - 1
        if pivot not in basis:
            break
        row ^= basis[pivot]
    return row


def row_basis(rows):
    basis = {}
    for row in rows:
        row = reduce_row(row, basis)
        if row:
            basis[row.bit_length() - 1] = row
    return basis


def incidence():
    matchings = [
        triple
        for triple in combinations(range(len(EDGES)), 3)
        if len({vertex for index in triple for vertex in EDGES[index]}) == 6
    ]
    factorizations = [
        indices
        for indices in combinations(range(len(matchings)), 5)
        if len({edge for m in indices for edge in matchings[m]}) == 15
    ]
    flags = [(f, m) for f, factors in enumerate(factorizations) for m in factors]
    assert (len(EDGES), len(matchings), len(factorizations), len(flags)) == (15, 15, 6, 30)
    return matchings, factorizations, flags


def cycle_type(permutation):
    remaining = set(VERTICES)
    lengths = []
    while remaining:
        vertex = min(remaining)
        length = 0
        while vertex in remaining:
            remaining.remove(vertex)
            vertex = permutation[vertex]
            length += 1
        lengths.append(length)
    return tuple(sorted(lengths, reverse=True))


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    matchings, factorizations, flags = incidence()
    edge_index = {edge: i for i, edge in enumerate(EDGES)}
    matching_index = {matching: i for i, matching in enumerate(matchings)}
    factorization_index = {factors: i for i, factors in enumerate(factorizations)}
    flag_index = {flag: len(EDGES) + i for i, flag in enumerate(flags)}
    dimension = len(EDGES) + len(flags)

    # The rows are r_f (irrelevant exterior signs) and s_m (outside-axis signs).
    row_f = [
        bitset(flag_index[f, m] for m in factors)
        for f, factors in enumerate(factorizations)
    ]
    row_m = [
        bitset(matching) | bitset(flag_index[f, m] for f, k in flags if k == m)
        for m, matching in enumerate(matchings)
    ]
    generators = row_f + row_m
    gauge_basis = row_basis(generators)
    assert len(gauge_basis) == 21

    classes = Counter()
    for permutation in permutations(VERTICES):
        edge_image = [
            edge_index[tuple(sorted((permutation[a], permutation[b])))]
            for a, b in EDGES
        ]
        matching_image = [
            matching_index[tuple(sorted(edge_image[e] for e in matching))]
            for matching in matchings
        ]
        factorization_image = [
            factorization_index[tuple(sorted(matching_image[m] for m in factors))]
            for factors in factorizations
        ]
        image = edge_image + [
            flag_index[factorization_image[f], matching_image[m]] for f, m in flags
        ]
        assert sorted(image) == list(range(dimension))
        for row in generators:
            permuted_row = bitset(
                destination for i, destination in enumerate(image) if (row >> i) & 1
            )
            assert reduce_row(permuted_row, gauge_basis) == 0

        translation = bitset(
            edge_image[i] for i, (a, b) in enumerate(EDGES) if permutation[a] > permutation[b]
        )
        augmented_basis = row_basis(generators + [
            (1 << i) ^ (1 << destination) for i, destination in enumerate(image)
        ])
        fixed = (
            0 if reduce_row(translation, augmented_basis)
            else 1 << (dimension - len(augmented_basis))
        )
        kind = cycle_type(permutation)
        assert fixed == EXPECTED[kind][1], (kind, fixed)
        classes[kind] += 1

    total = 0
    print("15 edges, 15 perfect matchings, 6 factorizations, 30 incidence flags")
    print("Dimension 45, sign subspace rank 21, quotient dimension 24")
    for kind, (size, fixed) in sorted(EXPECTED.items()):
        assert classes[kind] == size
        total += size * fixed
        print(f"Cycle lengths {kind}: {size} permutations, {fixed} fixed cosets each")
    group_size = factorial(len(VERTICES))
    assert total == 17_694_720 and total == 24_576 * group_size
    print(f"Burnside sum: {total} / {group_size} = {total // group_size} orbits")


if __name__ == "__main__":
    main()
