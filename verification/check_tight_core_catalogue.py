#!/usr/bin/env python3
"""Reproduce square-four witnesses for the order-36 tight core catalogue."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import re
import sys


SOURCE = "https://www.maths.gla.ac.uk/~es/twograph/reg2graph.36"
DIGEST = "f650184958f02b626eb7505b882ec6153450d42a17ddfc6df82b4a96d0ce327f"
HEADER = re.compile(r"\s*(\d+)\.\s+([01]{35})\s*")
N = 36
FULL = (1 << N) - 1
PRIME = 97


def read_cores(path):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == DIGEST, "Unexpected Spence catalogue checksum"
    lines = data.decode("ascii").splitlines()
    cores = []
    for offset, line in enumerate(lines):
        if not (header := HEADER.fullmatch(line)):
            continue
        assert int(header[1]) == len(cores) + 1
        descendant = [header[2], *(r.strip() for r in lines[offset+1:offset+35])]
        assert len(descendant) == 35 and all(re.fullmatch(r"[01]{35}", r) for r in descendant)
        masks = [
            sum(1 << j for j, value in enumerate(row) if value == "0" and i != j)
            for i, row in enumerate(descendant)
        ] + [0]
        # Append the anchor with positive signs and verify S^2 = 2S + 35I.
        for i, j in combinations(range(N), 2):
            assert (masks[i] >> j & 1) == (masks[j] >> i & 1)
            outside = FULL ^ (1 << i) ^ (1 << j)
            assert 34 - 2*((masks[i] ^ masks[j]) & outside).bit_count() == 2*pairing(
                masks, i, j
            )
        cores.append(masks)
    assert len(cores) == 227
    return cores


def pairing(masks, i, j):
    return 5 if i == j else 1 - 2 * (masks[i] >> j & 1)


def six_column_witness(masks):
    def extend(chosen, start, positive_pairs):
        if len(chosen) == 6:
            return chosen if positive_pairs == 1 else None
        for j in range(start, N - 5 + len(chosen)):
            for sign in (1, -1):
                positive = sum(s * sign * pairing(masks, i, j) == 1 for i, s in chosen)
                if positive_pairs + positive <= 1:
                    result = extend(chosen + [(j, sign)], j + 1, positive_pairs + positive)
                    if result is not None:
                        return result
        return None

    for i in range(N - 5):
        result = extend([(i, 1)], i + 1, 0)
        if result is not None:
            assert sum(a*b*pairing(masks, j, k) for j, a in result for k, b in result) == 4
            return result
    return None


def eigenvector_signs(masks):
    """Fix 15 signs in a pivot basis, filter mod 97, and verify over Z."""
    matrix = [[pairing(masks, i, j) % PRIME for j in range(N)] for i in range(N)]
    pivots = []
    for j in range(N):
        index = len(pivots)
        row = next((k for k in range(index, N) if matrix[k][j]), None)
        if row is None:
            continue
        matrix[index], matrix[row] = matrix[row], matrix[index]
        inverse = pow(matrix[index][j], -1, PRIME)
        pivot_row = [x * inverse % PRIME for x in matrix[index]]
        for k, values in enumerate(matrix):
            if k != index and values[j]:
                matrix[k] = [(a - values[j]*b) % PRIME for a, b in zip(values, pivot_row)]
        matrix[index] = pivot_row
        pivots.append(j)
    assert len(pivots) == 15
    tests = sorted(
        (j for j in range(N) if j not in pivots),
        key=lambda j: sum(row[j] != 0 for row in matrix[:15]), reverse=True,
    )[:3]

    def partial(rows, initial):
        vectors = [tuple(initial)]
        for row in rows:
            vectors = [tuple((a+s*b) % PRIME for a, b in zip(v, row))
                       for v in vectors for s in (-1, 1)]
        return vectors

    buckets = defaultdict(list)
    for right in partial(matrix[7:15], [0]*N):
        buckets[tuple(right[j] for j in tests)].append(right)
    output = set()
    # Sign at the first pivot may be fixed positive, up to global negation.
    for left in partial(matrix[1:7], matrix[0]):
        for signs in product((-1, 1), repeat=len(tests)):
            key = tuple((s-left[j]) % PRIME for j, s in zip(tests, signs))
            for right in buckets[key]:
                values = [(a+b) % PRIME for a, b in zip(left, right)]
                if not all(value in (1, PRIME-1) for value in values):
                    continue
                word = sum(1 << i for i, value in enumerate(values) if value == PRIME-1)
                # Verify (S + I)b = 8b before accepting the integral sign word.
                if all(N-2*(row ^ word).bit_count() == 8*(1-2*(word >> i & 1))
                       for i, row in enumerate(masks)):
                    output.update((word, word ^ FULL))
    return sorted(output)


def cycle_order(vertices, switched_pairing):
    remaining = set(vertices)
    result = []
    while remaining:
        cycle = [min(remaining)]
        while True:
            options = [j for j in vertices if switched_pairing(cycle[-1], j) == -1]
            assert len(options) == 2
            nxt = next(j for j in options if len(cycle) == 1 or j != cycle[-2])
            if nxt == cycle[0]:
                break
            assert nxt not in cycle
            cycle.append(nxt)
        assert len(cycle) == 4
        remaining.difference_update(cycle)
        result.append(cycle)
    assert len(result) == 3
    return result


def check_triple(masks, words):
    groups = [[], [], []]
    orientation = []
    for i in range(N):
        bits = [word >> i & 1 for word in words]
        assert sum(bits) in (1, 2)
        sign = 1 if sum(bits) == 1 else -1
        orientation.append(sign)
        groups[bits.index(1 if sign == 1 else 0)].append(i)
    assert all(len(group) == 12 for group in groups)

    def switched_pairing(i, j):
        return orientation[i]*orientation[j]*pairing(masks, i, j)

    cycles = [cycle_order(vertices, switched_pairing) for vertices in groups]

    def pair_dot(left, right):
        return sum(switched_pairing(i, j) for i in left[::2] for j in right[::2])

    # Find the all-R triangle in the geometric argument. Work with unscaled
    # opposite-vertex pairs, whose cross pairings in that triangle are +/-4.
    for a, b, c in product(*cycles):
        ab, ac, bc = pair_dot(a, b), pair_dot(a, c), pair_dot(b, c)
        if sorted(map(abs, (ab, ac, bc))) == [4, 4, 4] and ab*ac*bc < 0:
            break
    else:
        raise AssertionError("No opposite-pair triangle")
    chosen = a[::2] + b[int(ab > 0)::2] + c[int(ac > 0)::2]
    terms = [(i, orientation[i]) for i in chosen]
    terms.extend((i, -orientation[i]) for i in a)
    terms.extend(((N, -2), (N+1, 1), (N+2, 1)))

    def extended_pairing(i, j):
        if i < N and j < N:
            return pairing(masks, i, j)
        if i >= N and j >= N:
            return 5 if i == j else 1
        vertex, extension = sorted((i, j))
        return 1 - 2 * (words[extension-N] >> vertex & 1)

    assert sum(a*b*extended_pairing(i, j) for i, a in terms for j, b in terms) == 4


def main():
    if sys.version_info < (3, 10) or not __debug__:
        raise SystemExit("Use Python 3.10 or newer with assertions enabled.")
    parser = ArgumentParser(description=__doc__, epilog=f"Spence catalogue: {SOURCE}")
    parser.add_argument("catalogue", type=Path, help="Spence's downloaded reg2graph.36")
    cores = read_cores(parser.parse_args().catalogue)
    remaining = [i for i, masks in enumerate(cores, 1) if six_column_witness(masks) is None]
    assert remaining == [1]
    print(f"Spence catalogue SHA-256: {DIGEST}")
    print("227 tight cores verified; 226 have a signed six-column square-four vector")

    masks = cores[0]
    words = eigenvector_signs(masks)
    assert len(words) == 240
    pairs = triples = 0
    for i, left in enumerate(words):
        adjacent = [right for right in words[i+1:] if (left ^ right).bit_count() == 24]
        pairs += len(adjacent)
        for middle, right in combinations(adjacent, 2):
            if (middle ^ right).bit_count() == 24:
                check_triple(masks, (left, middle, right))
                triples += 1
    assert pairs == 7560 and triples == 15120
    print("Record 1: 240 signed projections and 7560 compatible unordered pairs")
    print("All 15120 compatible triples in record 1 give an exact square-four vector")


if __name__ == "__main__":
    main()
