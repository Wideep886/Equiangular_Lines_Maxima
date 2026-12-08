"""Check the rank-18 construction and the minimum of its generated lattice."""

from itertools import combinations
from pathlib import Path
from runpy import run_path


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")

    archived_checker = (
        Path(__file__).resolve().parents[2]
        / "arxiv_v1/dimension-18/reproduction/audit/centered_57.py"
    )
    witness = run_path(str(archived_checker))
    centered = witness["centered"]
    dot = witness["dot"]

    rows = [centered(block) + (0,) * 10 for block in witness["tetrahedral_quintets"]()]
    for i in range(9):
        matching = [{i, 9}] + [{(i - j) % 9, (i + j) % 9} for j in range(1, 5)]
        rows.extend(centered({i}) + centered(edge) for edge in matching)

    # The integer coordinates are scaled by sqrt(50) from the paper's vectors.
    gram = [[dot(x, y) // 50 for y in rows] for x in rows]
    assert len(rows) == 57 and all(dot(row, row) == 250 for row in rows)
    assert all(abs(dot(x, y)) == 50 for x, y in combinations(rows, 2))
    assert witness["schur_inertia"](gram) == (18, 39)
    print("57 lines, cosine 1/5, rank 18 verified.")

    positive, negative = (12, 17, 40), (13, 18, 37)
    short_vector = tuple(
        sum(rows[i][j] for i in positive) - sum(rows[i][j] for i in negative)
        for j in range(20)
    )
    assert dot(short_vector, short_vector) == 50 * 4

    # In each block, the integer span preserves the zero coordinate sum
    # and a common residue modulo ten. For residue r in 1,...,9, the
    # least squared norm occurs at 10-r entries r and r entries r-10.
    # In residue zero, any nonzero zero-sum block has two nonzero entries.
    for row in rows:
        for block in (row[:10], row[10:]):
            assert sum(block) == 0 and len({value % 10 for value in block}) == 1
    smallest_nonzero_residue = min(10 * r * (10 - r) for r in range(1, 10))
    smallest_nonzero_block = min(2 * 10**2, smallest_nonzero_residue)
    assert smallest_nonzero_block > 50

    # Diagonal 5 and off-diagonal +/-1 give squared norm congruent to the
    # square of the sum of the integer coefficients modulo four. The block
    # bound excludes squared norm one, the only positive possibility below four.
    print("Squared lattice minimum 4 verified for this construction.")


if __name__ == "__main__":
    main()
