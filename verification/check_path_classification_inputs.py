#!/usr/bin/env python3
"""Check the published order counts and order-28 Gram matrix in GJTW v1."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import re
import tarfile


SOURCE = "https://arxiv.org/src/2603.02469v1"
SOURCE_DIGEST = "a211944b184b5b977fb86af99d5218575cae46608d1ffba9fa47419d87e61d16"
COUNTS = (1, 6, 25, 82, 294, 1047, 3533, 8929, 14921, 15799, 10555, 5030,
          2034, 831, 325, 140, 63, 31, 13, 6, 3, 2, 2, 1)
MINIMUM_RANKS = (5, 6, 6, 6, 7, 7, 8, 8, 8, 8, 9, 10,
                 11, 12, 13, 13, 14, 14, 15, 15, 25, 26, 27, 28)
RECORD = re.compile(r"\{(\{\d+,\d+\}(?:,\{\d+,\d+\})*)?\} (\d+)")
EDGE = re.compile(r"\{(\d+),(\d+)\}")


def parse_record(line, order):
    match = RECORD.fullmatch(line)
    assert match is not None, line
    edges = [
        tuple(sorted((int(a), int(b))))
        for a, b in EDGE.findall(match[1] or "")
    ]
    assert all(0 <= a < b < order for a, b in edges)
    assert len(edges) == len(set(edges))
    rank = int(match[2])
    assert 1 <= rank <= order
    return frozenset(edges), rank


def order_28_rank(edges):
    """Compute the rank of S + 3I and certify positive semidefiniteness."""
    order = 28
    residual = [
        [Fraction(3 if i == j else 1 - 2 * (tuple(sorted((i, j))) in edges))
         for j in range(order)]
        for i in range(order)
    ]
    rank = 0
    for i in range(order):
        pivot = residual[i][i]
        assert pivot >= 0
        if not pivot:
            assert not any(residual[i][i:])
            continue
        rank += 1
        for j in range(i + 1, order):
            for k in range(j, order):
                residual[j][k] -= residual[i][j] * residual[i][k] / pivot
    return rank


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    parser = ArgumentParser(description=__doc__, epilog=f"Source bundle: {SOURCE}")
    parser.add_argument("archive", type=Path, help="arXiv:2603.02469v1 source tarball")
    path = parser.parse_args().archive
    digest = sha256(path.read_bytes()).hexdigest()
    assert digest == SOURCE_DIGEST, "Unexpected arXiv source archive checksum"
    print(f"GJTW v1 source SHA-256: {digest}")
    with tarfile.open(path, mode="r:*") as archive:
        members = {Path(member.name).name: member for member in archive if member.isfile()}
        assert "min_forb.cpp" in members and "enum.cpp" in members
        assert {name for name in members if name.startswith("cherry-")} == {
            f"cherry-{order}.txt" for order in range(5, 29)
        }
        for order, (count, minimum) in enumerate(zip(COUNTS, MINIMUM_RANKS), start=5):
            with archive.extractfile(members[f"cherry-{order}.txt"]) as file:
                rows = file.read().decode("ascii").splitlines()
            data = [parse_record(row, order) for row in rows]
            assert len(data) == len({edges for edges, _ in data}) == count
            assert min(rank for _, rank in data) == minimum
            print(f"Order {order}: {count} records, minimum published endpoint rank {minimum}")
            if order == 28:
                edges, _ = data[0]
                assert order_28_rank(edges) == 7
    assert sum(COUNTS) == 63_673
    print("Published catalogue: 63673 records, orders 5 through 28")
    print("Unique order-28 record: S + 3I is positive semidefinite of rank 7")


if __name__ == "__main__":
    main()
