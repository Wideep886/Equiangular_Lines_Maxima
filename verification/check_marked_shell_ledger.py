#!/usr/bin/env python3
"""Map the archived A2-marked shell inventories to companion D.3 and E.5."""

from hashlib import sha256
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from replay_companion_cases import PERMUTATION, SIGNS, companion_glue


AFFINE_POSITIONS = (7, 4, 2, 5, 6, 3, 1, 0)

# Entries are the sorted nonzero component squares, multiplied by the
# square of the integer coordinate scale used by the corresponding archive.
A2_TYPES = {
    (54,): "R",
    (18, 18, 18): "R3",
    (6, 6, 6, 6, 6, 6, 18): "Hr",
    (6, 6, 6, 6, 6, 24): "Hu",
    (6,) * 9: "N",
}

A3_TYPES = {
    ((96,), 0): 0,
    ((32, 64), 0): 1,
    ((12, 12, 12, 16, 44), 0): 4,
    ((12, 12, 12, 16, 44), 12): 5,
    ((12, 12, 12, 12, 48), 0): 6,
    ((12, 12, 12, 12, 48), 12): 7,
    ((12, 12, 12, 12, 48), 48): 8,
    ((16, 16, 16, 48), 0): 9,
    ((16, 16, 16, 48), 48): 10,
    ((16, 16, 16, 16, 32), 0): 11,
    ((12, 12, 12, 12, 16, 32), 0): 12,
    ((12, 12, 12, 12, 16, 32), 12): 13,
    ((12, 12, 12, 12, 16, 16, 16), 0): 14,
    ((12, 12, 12, 12, 16, 16, 16), 12): 15,
    ((12,) * 8, 12): 16,
}


def classify_a3(squares, marked_square):
    shape = tuple(sorted(square for square in squares if square))
    if shape == (32, 32, 32):
        assert marked_square == 0
        a, b, c = (AFFINE_POSITIONS[i] for i, square in enumerate(squares) if square)
        return 3 if AFFINE_POSITIONS[0] == a ^ b ^ c else 2
    return A3_TYPES[shape, marked_square]


def verified_dimension18_archive(repo):
    reproduction = repo / "arxiv_v1" / "dimension-18" / "reproduction"
    archive = reproduction / "EL18_58_Search_Checkpoint.zip"
    manifest = {
        name.lstrip("*"): digest
        for digest, name in (line.split(maxsplit=1)
                             for line in (reproduction / "MANIFEST.sha256").read_text().splitlines())
    }
    assert sha256(archive.read_bytes()).hexdigest() == manifest[archive.name]
    return archive


def check(repo):
    archive = verified_dimension18_archive(repo)
    reproduction = archive.parent
    sys.path.insert(0, str(reproduction / "audit" / "revision2"))
    from exceptional_shells import cases, codes, theta

    with TemporaryDirectory(prefix="el-marked-shells-") as scratch, ZipFile(archive) as checkpoint:
        record = "EL18_58_search/joint23/eleven/a3/octacode.out"
        checkpoint.extract(record, scratch)
        joint = Path(scratch) / "EL18_58_search" / "joint23"
        shortened = codes(3)
        assert len(set(shortened)) == 243
        a2 = {}
        for mark, index, w, count in cases(joint, 3):
            assert mark is None  # The zero A2 coordinate block has been removed.
            squares = tuple(sorted(q for row in w if (q := sum(x*x for x in row))))
            assert sum(squares) == 54 and count % 2 == 0
            assert theta(3, shortened, mark, w)[4] == count
            label = A2_TYPES[squares]
            assert label not in a2
            a2[label] = (index, count)
        assert a2.keys() == set(A2_TYPES.values())

        octacode = codes(4)
        mapped = {
            tuple(sign * word[index] % 4 for sign, index in zip(SIGNS, PERMUTATION))
            for word in octacode
        }
        assert mapped == companion_glue()
        a3 = {}
        for mark, index, w, count in cases(joint, 4):
            squares = tuple(sum(x*x for x in w[i]) for i in PERMUTATION)
            assert sum(squares) == 96 and count % 2 == 0
            assert mark == PERMUTATION[0] and len(set(w[mark][:3])) == 1
            assert theta(4, octacode, mark, w)[4] == count
            label = classify_a3(squares, squares[0])
            assert label not in a3
            a3[label] = (index, count)
        assert a3.keys() == set(range(17))

    print("Host,type,old_record,signed_endpoints")
    for label, (index, count) in a2.items():
        print(f"A2^12,{label},{index},{count}")
    for label, (index, count) in sorted(a3.items()):
        print(f"A3^8,{label},{index},{count}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions to run this checker.")
    check(Path(__file__).resolve().parents[1])
