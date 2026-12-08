#!/usr/bin/env python3
"""Check squared norm four in the six archived A2^12 nonad root sections.

The six sections are the ones defined by the extra root equations in
joint23/a2/all57.py. This checks their equality configurations; the
coverage of arbitrary rank-eighteen selections is a separate question.
"""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from check_marked_shell_ledger import verified_dimension18_archive


def row_lattice_basis(rows):
    """Get an echelon basis by integer swaps and whole-row additions."""
    work = [list(row) for row in rows]
    pivots = []
    rank = 0
    for column in range(len(work[0])):
        index = next((i for i in range(rank, len(work)) if work[i][column]), None)
        if index is None:
            continue
        work[rank], work[index] = work[index], work[rank]
        for i in range(rank + 1, len(work)):
            while work[i][column]:
                quotient, remainder = divmod(work[i][column], work[rank][column])
                work[i] = [a - quotient*b for a, b in zip(work[i], work[rank])]
                if remainder:
                    work[i], work[rank] = work[rank], work[i]
        if work[rank][column] < 0:
            work[rank] = [-value for value in work[rank]]
        pivots.append(column)
        rank += 1
    return work[:rank], pivots


def contains(basis, target):
    rows, pivots = basis
    remaining = target
    for row, column in zip(rows, pivots):
        quotient, remainder = divmod(remaining[column], row[column])
        if remainder:
            return False
        if quotient:
            remaining = [a - quotient*b for a, b in zip(remaining, row)]
    return not any(remaining)


def check_sections(golay, components):
    code = golay.shortened()
    center = dict(golay.polar(code))["nonad"]
    axes = [
        tuple(2*a-b for a, b in zip(x, center))
        for x in golay.vectors(code)
        if golay.dot(x, center) == 27 and x < tuple(a-b for a, b in zip(center, x))
    ]
    # These numerator coordinates give Gram entries after division by 18.
    assert len(axes) == len(set(axes)) == 204
    assert all(golay.dot(v, v) == 90 for v in axes)
    zero_blocks = tuple(i for i in range(11) if not any(center[3*i:3*i+3]))
    assert len(zero_blocks) == 2
    short_vectors = [
        tuple(6*(int(k == 3*i+a)-int(k == 3*i+b)) for k in range(33))
        for i in range(11) for a, b in combinations(range(3), 2)
    ]
    short_vectors = [v for v in short_vectors if golay.dot(v, center) == 0]
    assert all(golay.dot(v, v) == 4*18 for v in short_vectors)

    for deleted, retained in (zero_blocks, zero_blocks[::-1]):
        for a, b in combinations(range(3), 2):
            section = [
                v for v in axes
                if not any(v[3*deleted:3*deleted+3]) and v[3*retained+a] == v[3*retained+b]
            ]
            short_in_section = [
                v for v in short_vectors
                if not any(v[3*deleted:3*deleted+3]) and v[3*retained+a] == v[3*retained+b]
            ]
            assert len(section) == 114 and len(short_in_section) == 9
            bad = [{j for j, u in enumerate(section) if u != v and abs(golay.dot(u, v)) != 18}
                   for v in section]
            parts = sorted(components(bad), key=lambda c: (-len(c), c))
            assert Counter(map(len, parts)) == {8: 12, 2: 9}
            choices = []
            for part in parts:
                size = len(part) // 2
                largest = [
                    tuple(section[j] for j in chosen)
                    for chosen in combinations(part, size)
                    if all(j not in bad[i] for i, j in combinations(chosen, 2))
                ]
                assert len(largest) == 2
                assert not any(
                    all(j not in bad[i] for i, j in combinations(chosen, 2))
                    for chosen in combinations(part, size + 1)
                )
                choices.append(largest)
            assert sum(len(options[0]) for options in choices) == 57

            # Any maximum selection must maximize in every component.
            # Its restrictions to these nine components already suffice.
            checked = 0
            for selection in product(*choices[:9]):
                rows = [v for local in selection for v in local]
                basis = row_lattice_basis(rows)
                assert any(contains(basis, short) for short in short_in_section)
                checked += 1
            assert checked == 512
            print(f"Nonad section {deleted}/{retained}, equal positions {a},{b}: "
                  f"{checked} prefixes certify {2**len(choices):,} maximum selections")


def main():
    if not __debug__:
        raise SystemExit("Enable Python assertions to run this checker.")
    repo = Path(__file__).resolve().parents[1]
    archive = verified_dimension18_archive(repo)
    path = Path("EL18_58_search/joint23/a2")
    with TemporaryDirectory(prefix="el-nonad57-") as scratch, ZipFile(archive) as checkpoint:
        for filename in ("golay.py", "sections.py"):
            checkpoint.extract((path / filename).as_posix(), scratch)
        sys.path.insert(0, str(Path(scratch) / path))
        import golay
        from sections import connected_components

        check_sections(golay, connected_components)


if __name__ == "__main__":
    main()
