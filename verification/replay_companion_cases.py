#!/usr/bin/env python3
"""Replay v1 common-height checks in the marked A3^8 cases of B.36 and B.39."""

from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from io import StringIO
from itertools import product
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile


REPRODUCTION = (
    Path(__file__).resolve().parents[1] / "arxiv_v1" / "dimension-18" / "reproduction"
)
SCALE = 4
PERMUTATION = (0, 1, 2, 3, 6, 4, 7, 5)
SIGNS = (1, 1, -1, -1, 1, -1, 1, -1)
TYPES = {
    0: (8, "B.36", (3, Fraction(3, 4), Fraction(3, 4), Fraction(3, 4),
                    0, Fraction(3, 4), 0, 0)),
    1: (10, "B.39", (3, 1, 1, 0, 0, 0, 1, 0)),
}


def companion_glue():
    """The octacode in the coordinates of companion equation (66)."""
    return {
        (a, b, c, d, (a + b + 2*c + d) % 4, (2*a + b + 3*c + 3*d) % 4,
         (a + 3*b + 3*c + 2*d) % 4, (3*a + 2*b + 3*c + d) % 4)
        for a, b, c, d in product(range(4), repeat=4)
    }


def archived_expected(revision, name, prefixes):
    lines = (revision / name).read_text(encoding="utf-8").splitlines()
    chosen = [line for line in lines if line.startswith(prefixes)]
    assert len(chosen) == len(prefixes)
    return chosen


def replay(build):
    audit = REPRODUCTION / "audit"
    revision = audit / "revision7"
    archive = REPRODUCTION / "EL18_58_Search_Checkpoint.zip"
    expected_hashes = {
        name.lstrip("*"): digest for digest, name in (
            line.split(maxsplit=1)
            for line in (REPRODUCTION / "MANIFEST.sha256").read_text().splitlines()
        )
    }
    with archive.open("rb") as stream:
        assert sha256(stream.read()).hexdigest() == expected_hashes[archive.name]
    with ZipFile(archive) as checkpoint:
        checkpoint.extractall(build)
    joint = build / "EL18_58_search" / "joint23"
    binary_audit = joint / "normal_sieve"
    sys.path[:0] = list(map(str, (
        revision, audit, audit / "revision2", audit / "revision6", binary_audit
    )))
    from exceptional_shells import cases, codes
    from independent_hosts import check_record
    from pack import emit
    from section_isometries import chart
    from terminal import build as build_input
    from verify_chains import full_shell

    archive_glue = codes(SCALE)
    mapped = {
        tuple(sign * word[index] % SCALE for sign, index in zip(SIGNS, PERMUTATION))
        for word in archive_glue
    }
    assert mapped == companion_glue() and len(mapped) == 256
    print("All 256 archived octacode words map to companion equation (66)")

    records = {
        int(index): (mark, polarization, count)
        for mark, index, polarization, count in cases(joint, SCALE)
    }
    assert len(records) == 17
    shell = full_shell(SCALE, 0, archive_glue)
    inputs = []
    coordinate_receipts = (revision / "coordinates.out").read_text().splitlines()
    independent_receipts = archived_expected(
        revision, "independent_hosts.out", ("scale 4 index 0:", "scale 4 index 1:")
    )
    for (index, (host_type, theorem, shape)), independent_receipt in zip(
        TYPES.items(), independent_receipts, strict=True
    ):
        mark, polarization, count = records[index]
        assert mark == 0 and PERMUTATION[0] == 0 and SIGNS[0] == 1
        assert len(set(polarization[mark][:3])) == 1
        norms = tuple(Fraction(sum(x*x for x in polarization[i]), SCALE**2)
                      for i in PERMUTATION)
        assert norms == shape and sum(norms) == 6
        assert tuple(block[0] % SCALE for block in polarization) in archive_glue
        print(f"Companion {theorem}: Type {host_type}, archive scale 4 record {index:02}")
        path = build / f"scale4-record{index:02}.in"
        with redirect_stdout(StringIO()) as output:
            build_input(SCALE, mark, polarization, shell, count, path, emit)
        position = coordinate_receipts.index(path.name)
        assert output.getvalue().splitlines() == coordinate_receipts[position + 1:position + 3]
        with redirect_stdout(StringIO()) as output:
            check_record(joint, index, SCALE, mark, polarization, chart, build)
        assert output.getvalue().splitlines() == [independent_receipt]
        print(independent_receipt)
        inputs.append(path)

    executable = build / "independent"
    subprocess.run([
        os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
        str(binary_audit / "audit" / "independent.cpp"), "-o", str(executable)
    ], check=True)
    result = subprocess.run([executable, *inputs], check=True, capture_output=True, text=True)
    direct_receipts = archived_expected(revision, "normal.out", tuple(p.name for p in inputs))
    assert result.stdout.splitlines() == direct_receipts
    assert all(line.endswith("twoPass=0 triples=0") for line in direct_receipts)
    print(result.stdout, end="")


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    with TemporaryDirectory() as temporary:
        replay(Path(temporary))


if __name__ == "__main__":
    main()
