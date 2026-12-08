#!/usr/bin/env python3
"""Check the small rooted-host bounds at the ninety-line equality threshold."""

from collections import Counter
from itertools import product
from pathlib import Path
import sys


AUDIT = (
    Path(__file__).resolve().parents[1] / "arxiv_v1" / "dimension-20"
    / "reproduction" / "audit"
)

TERNARY_TRIPLE = (18, 18, 18)
TERNARY_MIXED = (6, 6, 6, 6, 6, 6, 18)
TARGET = 90
RANK_ONE = 18
RANK_TWO = 33


def capacity(cells):
    return sum(cell.b for cell in cells)


def remove_low_capacity_supports(cells, factor_count, raycap, *, factors):
    """Delete supports forbidden by the rank thresholds in Section 6.2."""
    while cells and capacity(cells) >= TARGET:
        for index in range(factor_count):
            support = [cell for cell in cells if cell.linear[index]]
            if support and capacity(support) < RANK_ONE:
                cells = [cell for cell in cells if not cell.linear[index]]
                break
        else:
            if not factors:
                break
            for index in range(factor_count):
                support = [cell for cell in cells if cell.proj[index]]
                if support and (capacity(support) < RANK_ONE or
                                (capacity(support) < RANK_TWO and
                                 raycap(support, index) < RANK_ONE)):
                    cells = [cell for cell in cells if not cell.proj[index]]
                    break
            else:
                break
    return cells


def check_terminal(cells, norms, shape, raycap):
    unmarked = [i for i, norm in enumerate(norms) if norm == 0]
    stats = [
        (capacity(c for c in cells if not c.proj[i]),
         capacity(c for c in cells if c.proj[i]), raycap(cells, i))
        for i in unmarked
    ]
    if shape == TERNARY_TRIPLE:
        assert stats == [(72, 36, 12)] * 9, stats
        assert all(zero < TARGET and ray < RANK_ONE for zero, _, ray in stats)
        active = max(sum(cell.proj[i] for i in unmarked) for cell in cells)
        assert active == 3
        assert len(unmarked) * RANK_TWO > TARGET * active
        return "incidence"
    assert shape == TERNARY_MIXED
    assert stats == [(66, 24, 10)] * 5, stats
    assert all(zero < TARGET and nonzero < RANK_TWO and ray < RANK_ONE
               for zero, nonzero, ray in stats)
    return "factor rank"


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    sys.path.insert(0, str(AUDIT))
    from verify_small import cells, raycap, scalar_patterns

    for field, expected in (
        (3, (3840, 22, 24, {"capacity": 14, "incidence": 3, "factor rank": 7})),
        (4, (1256, 10, 13, {"capacity": 13})),
    ):
        code, local_orbits, profiles, orbits = scalar_patterns(field)
        tally = Counter()
        for (word, norms), _ in orbits:
            local_options = [local_orbits[a, b] for a, b in zip(word, norms)]
            assert sum(len(options) > 1 for options in local_options) <= 1
            for marking in product(*local_options):
                cell_list = cells(field, code, marking)
                shape = tuple(sorted(norm for norm in norms if norm))
                terminal = field == 3 and shape in (TERNARY_TRIPLE, TERNARY_MIXED)
                cell_list = remove_low_capacity_supports(
                    cell_list, len(marking), raycap, factors=not terminal
                )
                if capacity(cell_list) < TARGET:
                    tally["capacity"] += 1
                else:
                    assert terminal, (field, shape, capacity(cell_list))
                    tally[check_terminal(cell_list, norms, shape, raycap)] += 1
        summary = profiles, len(orbits), sum(tally.values()), dict(tally)
        assert summary == expected, summary
        print(f"A{field - 1}^{24 // (field - 1)}: {summary[0]} profiles, "
              f"{summary[1]} orbits, {summary[2]} local alternatives")
        for reason, count in sorted(tally.items()):
            print(f"  Excluded by {reason}: {count}")
    print("Terminal unmarked-factor capacities (zero, nonzero, ray):")
    print("  (18,18,18): 3 cases with 9 copies of (72,36,12), active in at most 3")
    print("  (18,6,6,6,6,6,6): 7 cases with 5 copies of (66,24,10)")


if __name__ == "__main__":
    main()
