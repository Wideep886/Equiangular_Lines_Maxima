#!/usr/bin/env python3
"""Enumerate the Leech evaluation code and check the design at one minimum word."""

from collections import Counter
from itertools import combinations
from math import comb
import sys


LENGTH = 23
HEPTAD_SIZE = 7
MINIMUM_WEIGHT = 100
ALL_POINTS = (1 << LENGTH) - 1
# The degree-eleven binary generator of the cyclic punctured Golay code.
GOLAY_GENERATOR = 0xAE3


def golay_words():
    words = [0]
    for shift in range(12):
        words.extend([word ^ (GOLAY_GENERATOR << shift) for word in words])
    assert len(set(words)) == 2**12
    assert min(word.bit_count() for word in words if word) == 7
    assert ALL_POINTS in words
    return words


def heptad_supports(words):
    heptads = [word for word in words if word.bit_count() == HEPTAD_SIZE]
    fours = Counter(
        four
        for heptad in heptads
        for four in combinations(
            [i for i in range(LENGTH) if (heptad >> i) & 1], 4
        )
    )
    assert len(heptads) == 253
    assert len(fours) == comb(LENGTH, 4) and set(fours.values()) == {1}
    return heptads


def evaluation_code(words, heptads):
    heptad_columns = [
        sum(1 << j for j, heptad in enumerate(heptads) if not (heptad >> i) & 1)
        for i in range(LENGTH)
    ]
    # A bit of this mask is |H ∩ b| + |b| modulo two.
    syndromes = [(0, 0)]
    for size in range(1, 4):
        for positions in combinations(range(LENGTH), size):
            mask = 0
            for i in positions:
                mask ^= heptad_columns[i]
            syndromes.append((mask, sum(1 << i for i in positions)))
    assert len(syndromes) == 2**11
    assert len({mask for mask, _ in syndromes}) == len(syndromes)

    weight_counts = Counter()
    minimum_lifts = {}
    lift_types = set()
    for g in words:
        k = g.bit_count()
        base = 0
        for j, heptad in enumerate(heptads):
            numerator = 3 * (heptad & g).bit_count() - k
            assert numerator % 2 == 0
            base |= ((numerator // 2) & 1) << j
        for mask, b in syndromes:
            evaluations = base ^ mask
            weight = k + evaluations.bit_count()
            weight_counts[weight] += 1
            if weight == MINIMUM_WEIGHT:
                minimum_lifts[g | (evaluations << LENGTH)] = (g, b)
                assert (g & b) == b
                size = b.bit_count()
                sum_t = k - 2 * size
                # For t = 1_g - 2 1_b, compare the squared lift norm
                # with 5/3 after multiplication by 108.
                assert sum_t % 3 == 0 and 27 * k - sum_t**2 == 180
                lift_types.add((k, size))
    assert sum(weight_counts.values()) == 2**23
    assert set(weight_counts) == {0, 100, 112, 128, 132, 144, 148, 164, 176, 276}
    assert len(minimum_lifts) == weight_counts[MINIMUM_WEIGHT] == 11_178
    assert lift_types == {(7, 2), (8, 1), (12, 0), (15, 0), (23, 1)}
    return weight_counts, minimum_lifts


def scaled_pairing(left_lift, right_lift):
    """Return 108 times the pairing in the point-evaluation coordinates."""
    g, b = left_lift
    h, c = right_lift
    dot = ((g & h).bit_count() - 2 * (g & c).bit_count()
           - 2 * (b & h).bit_count() + 4 * (b & c).bit_count())
    return 27 * dot - (g.bit_count() - 2 * b.bit_count()) * (h.bit_count() - 2 * c.bit_count())


def check_minimum_word_design(minimum_lifts):
    anchor = min(minimum_lifts)
    planes = [
        word
        for word in minimum_lifts
        if word < (word ^ anchor) and (word ^ anchor) in minimum_lifts
    ]
    blocks = {word & ~anchor for word in planes}
    assert len(planes) == len(blocks) == 176
    assert all(block.bit_count() == 50 for block in blocks)
    point_count = Counter(
        i for block in blocks for i in range(276) if (block >> i) & 1
    )
    assert len(point_count) == 176 and set(point_count.values()) == {50}
    pairs = 0
    for left, right in combinations(planes, 2):
        assert (left & right & ~anchor).bit_count() == 14
        subcode = (anchor, left, right, anchor ^ left, anchor ^ right,
                   left ^ right, anchor ^ left ^ right)
        assert sorted(word.bit_count() for word in subcode) == [
            100, 100, 100, 100, 100, 112, 132
        ]
        assert (anchor | left | right).bit_count() == 186
        # Choose the other representative of the plane when needed: the two
        # mixed nonminimum words have weights 112 and 132.
        if (left ^ right).bit_count() == 132:
            right ^= anchor
        assert (left ^ right).bit_count() == 112
        assert (anchor ^ left ^ right).bit_count() == 132
        y, z, t = (minimum_lifts[word] for word in (anchor, left, right))
        yz, yt, zt = scaled_pairing(y, z), scaled_pairing(y, t), scaled_pairing(z, t)
        assert abs(yz) == abs(yt) == 90
        assert yz * yt * zt == 90**2 * 72
        pairs += 1
    assert pairs == 15_400
    print(f"One minimum word: {len(blocks)} blocks, {pairs} block pairs verified")
    # The last check above gives the off-diagonals of G_T after orienting
    # the last two lifts; the integral matrix here is 6 G_T.
    assert 10 * (100 - 16) + 5 * (-50 + 20) - 5 * (-20 + 50) == 540
    sections = len(minimum_lifts) * pairs
    assert sections == 172_141_200 and sections * 2_880 == 495_766_656_000
    print("All anchor block pairs: ternary Gram matrix with determinant 5/2")
    print(f"Section count using anchor transitivity: {sections}; stabilizer order: 2880")


def main():
    if sys.version_info < (3, 10):
        raise SystemExit("Use Python 3.10 or newer.")
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    words = golay_words()
    heptads = heptad_supports(words)
    print(f"Punctured Golay code: {len(words)} words, {len(heptads)} heptads")
    weights, minimum_lifts = evaluation_code(words, heptads)
    print("Leech evaluation code: 8388608 words")
    for weight, count in sorted(weights.items()):
        print(f"Weight {weight}: {count}")
    print("All 11178 minimum words have lifts of squared norm 5/3")
    check_minimum_word_design(minimum_lifts)


if __name__ == "__main__":
    main()
