"""A key exchange on a toy curve, followed by two bad public keys.

Alice and Bob agree on a secret point over y^2 = x^3 - 7x + 10 modulo 31. Then
Alice receives a point that is not on the curve, and the point at infinity.
The curve is far too small to protect anything.

Run: python example.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from implementation.elliptic_curves import ecdh_shared_secret, point_double, scalar_multiply


def main() -> None:
    a, b, p = -7, 10, 31
    G = (1, 2)  # generates all 37 elements of the group
    alice, bob = 13, 29

    print(f"base point G = {G}, 2G = {point_double(G, a, p, b=b)}")
    print("double-and-add for 13 = 8 + 4 + 1:")
    for k in (1, 4, 8, 13):
        print(f"  {k:2d} G = {scalar_multiply(k, G, a, p, b=b)}")

    alice_public = scalar_multiply(alice, G, a, p, b=b)
    bob_public = scalar_multiply(bob, G, a, p, b=b)
    print(f"\npublic : Alice sends {alice_public}, Bob sends {bob_public}")
    print(f"secret : Alice computes {ecdh_shared_secret(alice, bob_public, a, p, b=b)}")
    print(f"         Bob computes   {ecdh_shared_secret(bob, alice_public, a, p, b=b)}")

    print("\nbad public keys, with the coefficient b given for validation:")
    for received in ((24, 9), None):
        try:
            ecdh_shared_secret(alice, received, a, p, b=b)
        except ValueError as error:
            print(f"  {received}: {error}")


if __name__ == "__main__":
    main()
