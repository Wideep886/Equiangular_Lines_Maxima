#!/usr/bin/env python3
"""Verify the 28 lattice minima in McKay's graph6 catalogue order."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import isqrt, prod
from pathlib import Path
import sys


N = 40
RANK = 16
CATALOGUE = "https://users.cecs.anu.edu.au/~bdm/data/sr401224.g6"
CERTIFICATE = Path(__file__).with_name("data") / "srg40_lattice_certificates.json"


def decode_graph6(record):
    codes = [ord(char) - 63 for char in record]
    if len(codes) != 131 or codes[0] != N or any(not 0 <= code < 64 for code in codes):
        raise ValueError("Malformed graph6 record")
    adjacency = [[0] * N for _ in range(N)]
    bits = (code >> bit & 1 for code in codes[1:] for bit in range(5, -1, -1))
    for j in range(N):
        for i in range(j):
            adjacency[i][j] = adjacency[j][i] = next(bits)
    return adjacency


def srg_gram(adjacency):
    neighborhoods = [
        sum(value << i for i, value in enumerate(row)) for row in adjacency
    ]
    for i in range(N):
        for j in range(N):
            common = (neighborhoods[i] & neighborhoods[j]).bit_count()
            assert common == (12 if i == j else 4 - 2 * adjacency[i][j])
    return [[4 * (i == j) + 1 - 2 * adjacency[i][j] for j in range(N)] for i in range(N)]


def signed_sum_norm(gram, witness):
    assert len(witness) == len({index for index, _ in witness}) == 6
    assert all(0 <= index < N and sign in {-1, 1} for index, sign in witness)
    return sum(si * sj * gram[i][j] for i, si in witness for j, sj in witness)


def decompose(gram):
    """Return the positive diagonal D and upper unitriangular U for U^T D U."""
    size = len(gram)
    residual = [[Fraction(value) for value in row] for row in gram]
    upper = [[Fraction(i == j) for j in range(size)] for i in range(size)]
    diagonal = []
    for i in range(size):
        pivot = residual[i][i]
        assert pivot > 0
        diagonal.append(pivot)
        for j in range(i + 1, size):
            upper[i][j] = residual[i][j] / pivot
        for j in range(i + 1, size):
            for k in range(j, size):
                residual[j][k] -= pivot * upper[i][j] * upper[i][k]
    return diagonal, upper


def solve(diagonal, upper, column):
    size = len(diagonal)
    forward = [Fraction(0)] * size
    vector = [Fraction(0)] * size
    for i in range(size):
        forward[i] = column[i] - sum(upper[j][i] * forward[j] for j in range(i))
    for i in range(size - 1, -1, -1):
        vector[i] = forward[i] / diagonal[i] - sum(
            upper[i][j] * vector[j] for j in range(i + 1, size)
        )
    assert all(value.denominator == 1 for value in vector)
    return tuple(int(value) for value in vector)


def enumerate_shell(diagonal, upper):
    """Find all lattice coordinates z with z^T U^T D U z at most five."""
    size = len(diagonal)
    coordinates = [0] * size

    def visit(i, budget):
        if i < 0:
            yield tuple(coordinates)
            return
        center = sum((upper[i][j] * coordinates[j] for j in range(i + 1, size)),
                     Fraction(0))
        a, b = center.numerator, center.denominator
        squared_radius = budget * b**2 / diagonal[i]
        radius = isqrt(squared_radius.numerator // squared_radius.denominator)
        # The remaining summand is at most budget iff |b*z_i + a| <= radius.
        for entry in range(-((radius + a) // b), (radius - a) // b + 1):
            coordinates[i] = entry
            yield from visit(i - 1, budget - diagonal[i] * (entry + center)**2)

    return set(visit(size - 1, Fraction(5)))


def basis_and_shell(gram, indices, expected_det):
    assert len(indices) == len(set(indices)) == RANK
    assert all(0 <= i < N for i in indices)
    basis_gram = [[gram[i][j] for j in indices] for i in indices]
    diagonal, upper = decompose(basis_gram)
    assert prod(diagonal) == expected_det
    cross_columns = [tuple(gram[i][j] for i in indices) for j in range(N)]
    columns = [solve(diagonal, upper, col) for col in cross_columns]
    for i, vector in enumerate(columns):
        for j, column in enumerate(cross_columns):
            assert sum(a * b for a, b in zip(vector, column)) == gram[i][j]
    for i, index in enumerate(indices):
        assert columns[index] == tuple(int(k == i) for k in range(RANK))
    expected = {(0,) * RANK, *columns, *(tuple(-x for x in col) for col in columns)}
    assert len(expected) == 81
    assert enumerate_shell(diagonal, upper) == expected


def symplectic_graphs():
    points = [
        point for point in product(range(3), repeat=4)
        if any(point) and next(x for x in point if x) == 1
    ]

    def orthogonal(left, right):
        a, b, c, d = left
        x, y, z, w = right
        return (a * y - b * x + c * w - d * z) % 3 == 0

    point_graph = [
        [int(i != j and orthogonal(left, right)) for j, right in enumerate(points)]
        for i, left in enumerate(points)
    ]
    lines = [
        frozenset(indices) for indices in combinations(range(N), 4)
        if all(point_graph[i][j] for i, j in combinations(indices, 2))
    ]
    assert len(points) == len(lines) == N
    line_graph = [
        [int(i != j and bool(left & right)) for j, right in enumerate(lines)]
        for i, left in enumerate(lines)
    ]
    return line_graph, point_graph


def main():
    if sys.version_info < (3, 10):
        raise SystemExit("Use Python 3.10 or newer.")
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    args = ArgumentParser(description=__doc__, epilog=f"Catalogue source: {CATALOGUE}")
    args.add_argument("catalogue", type=Path, help="McKay's downloaded sr401224.g6")
    path = args.parse_args().catalogue
    data = path.read_bytes()
    certificate = json.loads(CERTIFICATE.read_text(encoding="utf-8"))
    digest = sha256(data).hexdigest()
    assert digest == certificate["input_sha256"], "Unexpected catalogue SHA-256"
    graphs = [decode_graph6(record) for record in data.decode("ascii").splitlines()]
    grams = [srg_gram(graph) for graph in graphs]
    witnesses = certificate["norm_four_signed_sums"]
    cases = certificate["norm_five_lattices"]
    assert len(grams) == 28 and len(witnesses) == 26 and len(cases) == 2
    for gram, witness in zip(grams[:26], witnesses):
        assert signed_sum_norm(gram, witness) == 4
    print(f"McKay graph6 SHA-256: {digest}")
    print("28 strongly regular graph identities and 26 norm-four witnesses verified")

    symplectic = symplectic_graphs()
    for offset, (name, determinant) in enumerate(
        (("line", 2**22 * 3), ("point", 2**16 * 3**5))
    ):
        case = cases[offset]
        record = 27 + offset
        assert case["record"] == record
        relabel = case["symplectic_map"]
        assert sorted(relabel) == list(range(N))
        original, target = graphs[record - 1], symplectic[offset]
        assert all(original[i][j] == target[relabel[i]][relabel[j]]
                   for i in range(N) for j in range(N))
        basis_and_shell(grams[record - 1], case["basis"], determinant)
        print(f"Record {record}: W(3,3) {name} graph, determinant {determinant}, "
              "80 norm-five vectors and no shorter nonzero vectors")


if __name__ == "__main__":
    main()
