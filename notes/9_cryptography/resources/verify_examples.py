"""Recompute every number quoted in the cryptography notes.

Run: python notes/9_cryptography/resources/verify_examples.py
"""

import sys
from itertools import combinations, product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[2] / "src" / "9_cryptography"), str(HERE)]
from checksum.implementation.checksum import adler32, crc32, fletcher16, luhn_checksum, luhn_validate
from elliptic_curves.implementation.elliptic_curves import (
    ecdh_shared_secret,
    is_on_curve,
    point_add,
    point_double,
    scalar_multiply,
)
from lagrange_evaluation.implementation.lagrange_evaluation import generate_shares, lagrange_basis, reconstruct_secret


def equal(actual, quoted):
    assert actual == quoted, f"{actual!r} != {quoted!r}"


def refused(call, reason):
    """Assert that ``call`` raises a ValueError that mentions ``reason``."""
    try:
        call()
    except ValueError as error:
        assert reason in str(error), error
    else:
        raise AssertionError(f"no ValueError about {reason!r}")


def remainder(bits, generator):
    """Polynomial division over GF(2); returns the remainder as a bit string."""
    r = len(generator) - 1
    value, g = int(bits, 2), int(generator, 2)
    for shift in range(len(bits) - 1 - r, -1, -1):
        if value >> (shift + r) & 1:
            value ^= g << shift
    return f"{value:0{r}b}"


def check_checksum():
    def double(d):
        return 2 * d if d <= 4 else 2 * d - 9

    digits = [int(c) for c in reversed("79927398713")]
    parts = [double(d) if i % 2 else d for i, d in enumerate(digits)]
    equal(parts, [3, 2, 7, 7, 9, 6, 7, 4, 9, 9, 7])
    equal((sum(parts), sum(parts[1:])), (70, 67))
    equal((luhn_checksum("7992739871"), luhn_validate("79927398713")), (3, True))
    equal([double(d) for d in range(10)], [0, 2, 4, 6, 8, 1, 3, 5, 7, 9])
    equal([(double(d) - d) % 10 for d in range(10)], [0, 1, 2, 3, 4, 6, 7, 8, 9, 0])
    missed = [
        (a, b)
        for a, b in product(range(10), repeat=2)
        if a != b and (double(a) + b - a - double(b)) % 10 == 0
    ]
    equal(missed, [(0, 9), (9, 0)])

    equal((fletcher16(bytes([1, 2, 3])), fletcher16(bytes([1, 3, 2])) >> 8), (0x0A06, 11))
    equal(sum(b"PAY 1300"), sum(b"PAY 3100"))
    equal([fletcher16(b"PAY 1300"), fletcher16(b"PAY 2110")], [0xF2CF] * 2)
    equal(fletcher16(bytes(8)), fletcher16(b"\xff" * 8))

    a, b, rows = 1, 0, []
    for byte in b"Wikipedia":
        a, b = a + byte, b + a + byte
        rows.append((byte, a, b))
    bytes_, sums_a, sums_b = zip(*rows)
    equal(bytes_, (87, 105, 107, 105, 112, 101, 100, 105, 97))
    equal(sums_a, (88, 193, 300, 405, 517, 618, 718, 823, 920))
    equal(sums_b, (88, 281, 581, 986, 1503, 2121, 2839, 3662, 4582))
    equal((adler32(b"Wikipedia"), 4582 * 65536 + 920), (0x11E60398, 0x11E60398))
    equal(1 + 20 * ord("z"), 2441)

    equal(remainder("1101000", "1011"), "001")
    equal(remainder("1101001", "1011"), "000")
    equal(remainder("1111001", "1011"), "110")
    equal(0b1101001 ^ 0b0001011, 0b1100010)
    equal(remainder("1100010", "1011"), "000")
    equal(round(2**32 / 1e9, 1), 4.3)
    powers = (32, 26, 23, 22, 16, 12, 11, 10, 8, 7, 5, 4, 2, 1, 0)
    equal(sum(1 << k for k in powers), 0x104C11DB7)
    equal(int(f"{0x04C11DB7:032b}"[::-1], 2), 0xEDB88320)
    equal((crc32(b"123456789"), crc32(b"")), (0xCBF43926, 0))

    from plot_checksum import missed_table

    table = missed_table()
    equal((table > 50).astype(int).tolist(), [
        [0, 0, 0, 0],
        [1, 0, 0, 0],
        [1, 0, 0, 0],
        [1, 1, 1, 0],
        [0, 1, 0, 0],
        [0, 0, 0, 1],
    ])
    equal((table[:5, 3].max(), table[table > 50].min()), (0, 100))


def check_elliptic_curves():
    a, b, p, G = -7, 10, 31, (1, 2)

    def times(k, point=G, a=a, p=p):
        return scalar_multiply(k, point, a, p)

    def slope(top, bottom):
        return top * pow(bottom, -1, p) % p

    # Over the reals every quoted point satisfies the equation exactly.
    for x, y in ((1, 2), (3, 4), (-3, -2), (-1, 4)):
        equal(y * y, x**3 - 7 * x + 10)
    equal(4 * a**3 + 27 * b**2, 1328)
    equal(1328 % 31, 26)

    points = [q for q in product(range(p), repeat=2) if is_on_curve(q, a, b, p)]
    equal(len(points), 36)
    assert abs(37 - (p + 1)) <= 2 * p**0.5
    equal(sorted(times(k) for k in range(1, 37)), points)
    equal(times(37), None)
    equal(point_add((1, 2), (3, 4), a, p, b=b), (28, 2))
    equal([times(k) for k in (1, 2, 4, 8, 13)], [(1, 2), (30, 27), (10, 14), (19, 28), (13, 16)])
    assert all(times(k)[0] == times(37 - k)[0] for k in range(1, 37))
    equal(round(np.log10(2.0**256)), 77)
    equal(round(np.log10(2.0**128 / 1e12 / 3.156e7)), 19)

    equal((times(3), times(4)), ((9, 5), (10, 14)))
    equal((236 % 31, pow(10, -1, 31), 532 % 31, slope(236, 10)), (19, 28, 5, 5))
    equal(point_double((9, 5), a, p), (7, 5))
    equal((slope(140, 10), 182 % 31, -285 % 31), (14, 27, 25))
    equal((3 * 100 - 7, slope(293, 28), pow(28, -1, 31)), (293, 16, 10))
    equal((point_double((10, 14), a, p), slope(14, 9), pow(9, -1, 31)), ((19, 28), 5, 7))
    equal((-4 % 31, -99 % 31), (27, 25))
    equal(ecdh_shared_secret(3, (10, 14), a, p, b=b), (27, 25))
    equal(ecdh_shared_secret(4, (9, 5), a, p, b=b), (27, 25))
    equal(times(12), (27, 25))

    other = [q for q in product(range(97), repeat=2) if is_on_curve(q, 2, 3, 97)]
    equal(len(other) + 1, 100)
    equal([times(k, (3, 6), 2, 97) for k in range(1, 6)], [(3, 6), (80, 10), (80, 87), (3, 91), None])

    for point, wrong_b, order, answer in (((24, 9), 3, 7, (7, 7)), ((5, 6), 8, 5, (5, 25))):
        assert is_on_curve(point, a, wrong_b, p) and not is_on_curve(point, a, b, p)
        equal([times(k, point) is None for k in range(1, order + 1)], [False] * (order - 1) + [True])
        equal(ecdh_shared_secret(4, point, a, p), answer)
        equal([k for k in range(order) if times(k, point) == answer], [4])
        try:
            ecdh_shared_secret(4, point, a, p, b=b)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid point accepted")
    refused(lambda: ecdh_shared_secret(4, None, a, p, b=b), "infinity")
    refused(lambda: ecdh_shared_secret(7, (24, 9), a, p), "infinity")
    refused(lambda: scalar_multiply(3, G, a, 33, b=b), "prime")
    equal([d for d in range(1, 37) if d % 7 == 4 and d % 5 == 4], [4])


def check_lagrange_evaluation():
    p = 97
    raw = [42 + 15 * x + 23 * x * x for x in range(1, 6)]
    equal(raw, [80, 164, 294, 470, 692])
    shares = [(x, y % p) for x, y in enumerate(raw, 1)]
    equal([y for _, y in shares], [80, 67, 3, 82, 13])

    everything = [(s, u, v) for s, u, v in product(range(p), repeat=3) if s + u + v == 80]
    equal(max(s for s, _, _ in everything), 80)
    both = [(s, v) for s, u, v in everything if s + 3 * u + 9 * v == 294]
    equal((len({s for s, _ in both}), [v for _, v in sorted(both)]), (18, list(range(9, 27))))
    assert all(s == 3 * v - 27 for s, v in both)
    from plot_lagrange_evaluation import leak_counts

    modular, integer = leak_counts()
    equal((set(map(int, modular)), int(integer[0]), int(integer[80]), int(integer[81])), ({97}, 81, 1, 0))

    equal([lagrange_basis(i, [1, 3, 5], 0, p) for i in range(3)], [14, 23, 61])
    equal((8 * 85, 7 * 97 + 1, -4 * 24 % p, pow(8, -1, p)), (680, 680, 1, 85))
    equal((80 * 14 + 3 * 23 + 13 * 61, 20 * 97 + 42), (1982, 1982))
    equal(reconstruct_secret([shares[i] for i in (0, 2, 4)], p), 42)
    explained = [
        sum((s + u + v - 80) % p == 0 and (s + 3 * u + 9 * v - 3) % p == 0 for u, v in product(range(p), repeat=2))
        for s in (0, 42, 96)
    ]
    equal(explained, [1, 1, 1])

    equal(reconstruct_secret(shares[:2], p), 93)
    damaged = [(x, 4 if x == 3 else y) for x, y in shares]
    results = {c: reconstruct_secret(c, p) for c in combinations(damaged, 3)}
    equal(reconstruct_secret([damaged[i] for i in (0, 2, 4)], p), 65)
    equal([v for c, v in results.items() if (3, 4) not in c], [42] * 4)
    equal([v for c, v in results.items() if (3, 4) in c], [43, 40, 65, 34, 37, 52])

    refused(lambda: lagrange_basis(0, [1, 8, 15], 0, 91), "no inverse")
    refused(lambda: generate_shares(42, 5, 3, 91), "prime")
    refused(lambda: reconstruct_secret([shares[0], shares[0]], p), "unique")
    refused(lambda: reconstruct_secret([(0, 1), shares[0]], p), "x = 0")


if __name__ == "__main__":
    for name, check in list(globals().items()):
        if name.startswith("check_"):
            check()
            print(f"{name[6:]}: ok")
