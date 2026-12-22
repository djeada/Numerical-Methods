"""Which accident does each checksum notice?

A short message is damaged in three ways. Fletcher-16, Adler-32 and CRC-32 are
computed before and after. The Luhn check digit then guards a card number.

Run: python example.py
"""

import sys
import zlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from implementation.checksum import adler32, crc32, fletcher16, luhn_checksum, luhn_validate


def main() -> None:
    message = b"PAY 1300"
    accidents = {
        "two digits swapped": b"PAY 3100",
        "one digit changed": b"PAY 1800",
        "+1, -2, +1 on neighbours": b"PAY 2110",
    }
    rules = {"Fletcher-16": fletcher16, "Adler-32": adler32, "CRC-32": crc32}
    print(f"original: {message.decode()}")
    for name, rule in rules.items():
        print(f"  {name:<12} {rule(message):#010x}")
    same = crc32(message) == zlib.crc32(message) and adler32(message) == zlib.adler32(message)
    print(f"  Adler-32 and CRC-32 agree with zlib: {same}")

    print(f"\n{'accident':<26} {'received':<10}" + "".join(f"{name:>13}" for name in rules))
    for accident, received in accidents.items():
        verdicts = ["MISSED" if rule(received) == rule(message) else "noticed" for rule in rules.values()]
        print(f"{accident:<26} {received.decode():<10}" + "".join(f"{v:>13}" for v in verdicts))

    payload = "7992739871"
    number = payload + str(luhn_checksum(payload))
    print(f"\nLuhn check digit of {payload}: {number[-1]}")
    for text in (number, "79927398731", "79972398713"):
        print(f"  {text}: {'valid' if luhn_validate(text) else 'rejected'}")


if __name__ == "__main__":
    main()
