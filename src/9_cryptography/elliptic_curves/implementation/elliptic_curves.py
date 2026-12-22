"""
Elliptic Curve Arithmetic over Prime Finite Fields

Provides core operations on elliptic curves of the form
    y² ≡ x³ + ax + b  (mod p)
where *p* is a prime greater than 3 (the short Weierstrass form is only
valid in characteristic other than 2 and 3), together with a simple ECDH
key-exchange helper.

The group-law functions take the curve coefficient *a* but not *b* (it is
not needed by the formulas).  Pass the optional keyword ``b`` to have the
modulus, the curve and the input points validated before computing.

Points are represented as ``(x, y)`` tuples.  The *point at
infinity* (identity element) is represented by ``None``.  Coordinates of
results are always reduced to the range 0 to p - 1.
"""

from operator import index
from typing import Optional, Tuple

# A point is either an (x, y) tuple or None (point at infinity).
Point = Optional[Tuple[int, int]]


# ------------------------------------------------------------------
# Internal helpers
# ------------------------------------------------------------------


def _is_prime(n: int) -> bool:
    """Miller-Rabin test: exact below 3.3e24, and beyond that wrong only for
    numbers constructed to fool it."""
    small_primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
    if n < 2 or any(n % q == 0 for q in small_primes):
        return n in small_primes
    # Write n - 1 = 2^s * d with d odd. For prime n, the sequence a^d, a^(2d),
    # a^(4d), ... modulo n starts at 1 or contains n - 1.
    s = ((n - 1) & (1 - n)).bit_length() - 1
    d = (n - 1) >> s
    for a in small_primes:
        x = pow(a, d, n)
        if x != 1 and all(pow(x, 2**r, n) != n - 1 for r in range(s)):
            return False
    return True


def _validate_field(p: int) -> None:
    """Raise unless *p* is a valid characteristic (p > 3) for short
    Weierstrass form.  Primality is tested in :func:`_validate_curve` only,
    because the group law calls this function for every single addition.

    Raises:
        ValueError: If *p* is not greater than 3.
    """
    if p <= 3:
        raise ValueError(f"Prime p must be > 3, got {p}.")


def _validate_inputs(
    points: Tuple[Point, ...], a: int, b: Optional[int], p: int
) -> None:
    """Validate the field and, when *b* is supplied, the curve and points."""
    _validate_field(p)
    if b is not None:
        _validate_curve(a, b, p)
        for point in points:
            _validate_point_on_curve(point, a, b, p)


def _validate_curve(a: int, b: int, p: int) -> None:
    """Validate that curve parameters define a non-singular curve.

    Args:
        a: Coefficient *a* of the curve.
        b: Coefficient *b* of the curve.
        p: Prime modulus of the finite field.

    Raises:
        ValueError: If *p* is not a prime greater than 3 or the curve is
            singular.
    """
    _validate_field(p)
    if not _is_prime(p):
        raise ValueError(f"The modulus p must be prime, got {p}.")

    discriminant = (4 * pow(a, 3) + 27 * pow(b, 2)) % p
    if discriminant == 0:
        raise ValueError(
            f"Singular curve: 4a³ + 27b² ≡ 0 (mod {p}). " "Choose different a, b, or p."
        )


def _validate_point_on_curve(point: Point, a: int, b: int, p: int) -> None:
    """Raise if *point* does not lie on the curve.

    Args:
        point: The point to validate (``None`` is always accepted).
        a: Coefficient *a* of the curve.
        b: Coefficient *b* of the curve.
        p: Prime modulus of the finite field.

    Raises:
        ValueError: If the point is not on the curve.
    """
    if point is not None and not is_on_curve(point, a, b, p):
        raise ValueError(f"Point {point} is not on the curve.")


def _reduce(point: Point, p: int) -> Point:
    """Return *point* with exact Python integers in the range 0 to p - 1."""
    if point is None:
        return None
    x, y = point
    return (index(x) % p, index(y) % p)


def _inverse(value: int, p: int) -> int:
    """Inverse of a nonzero *value* modulo *p*; it always exists for prime p."""
    try:
        return pow(value, -1, p)
    except ValueError as exc:
        raise ValueError(
            f"{value % p} has no inverse modulo {p}: the modulus must be prime."
        ) from exc


# ------------------------------------------------------------------
# Public API
# ------------------------------------------------------------------


def is_on_curve(point: Point, a: int, b: int, p: int) -> bool:
    """Check whether *point* lies on the curve y² ≡ x³ + ax + b (mod p).

    The point at infinity (``None``) is always considered to be on
    every curve.

    Args:
        point: An ``(x, y)`` tuple or ``None`` for the point at infinity.
        a: Coefficient *a* of the curve equation.
        b: Coefficient *b* of the curve equation.
        p: Prime modulus defining the finite field.

    Returns:
        ``True`` if the point satisfies the curve equation, ``False``
        otherwise.
    """
    if point is None:
        return True

    x, y = _reduce(point, p)
    lhs = pow(y, 2, p)
    rhs = (pow(x, 3, p) + a * x + b) % p
    return lhs == rhs


def point_add(P: Point, Q: Point, a: int, p: int, b: Optional[int] = None) -> Point:
    """Add two points on the elliptic curve.

    Handles the following special cases:

    * Either operand is ``None`` (point at infinity / identity).
    * ``P == Q`` — delegates to :func:`point_double`.
    * ``P`` and ``Q`` share the same *x* but different *y* (inverse
      points) — returns ``None``.

    Args:
        P: First point (or ``None``).
        Q: Second point (or ``None``).
        a: Coefficient *a* of the curve equation.
        p: Prime modulus defining the finite field.
        b: Optional coefficient *b*; if given, the curve and both points
            are validated.

    Returns:
        The sum ``P + Q`` on the curve, or ``None`` for the point at
        infinity.

    Raises:
        ValueError: If ``p <= 3``, *p* turns out to be composite, or no curve
            with this *a* contains both points.  When *b* is given, also if
            *p* is not prime, the curve is singular or a point is not on it.
    """
    _validate_inputs((P, Q), a, b, p)
    P, Q = _reduce(P, p), _reduce(Q, p)
    if P is None:
        return Q
    if Q is None:
        return P

    x_p, y_p = P
    x_q, y_q = Q

    if x_p == x_q:
        if y_p == y_q:
            return point_double(P, a, p)
        # On a curve over a prime field, one x belongs to y and -y only.
        if (y_p + y_q) % p != 0:
            raise ValueError(
                f"Points {P} and {Q} do not lie on a common curve modulo a prime."
            )
        return None  # P and Q are inverses of each other

    # Slope of the secant line
    lam = ((y_q - y_p) * _inverse(x_q - x_p, p)) % p

    x_r = (lam * lam - x_p - x_q) % p
    y_r = (lam * (x_p - x_r) - y_p) % p
    return (x_r, y_r)


def point_double(P: Point, a: int, p: int, b: Optional[int] = None) -> Point:
    """Double a point on the elliptic curve.

    If *P* is the point at infinity or has *y = 0* the result is
    ``None``.

    Args:
        P: The point to double (or ``None``).
        a: Coefficient *a* of the curve equation.
        p: Prime modulus defining the finite field.
        b: Optional coefficient *b*; if given, the curve and the point
            are validated.

    Returns:
        The point ``2P`` on the curve, or ``None`` for the point at
        infinity.

    Raises:
        ValueError: If ``p <= 3`` or *p* turns out to be composite.  When *b*
            is given, also if *p* is not prime, the curve is singular or the
            point is not on it.
    """
    _validate_inputs((P,), a, b, p)
    P = _reduce(P, p)
    if P is None:
        return None

    x_p, y_p = P

    if y_p == 0:
        return None

    lam = ((3 * x_p * x_p + a) * _inverse(2 * y_p, p)) % p

    x_r = (lam * lam - 2 * x_p) % p
    y_r = (lam * (x_p - x_r) - y_p) % p
    return (x_r, y_r)


def scalar_multiply(k: int, P: Point, a: int, p: int, b: Optional[int] = None) -> Point:
    """Compute ``k * P`` using the double-and-add algorithm.

    Args:
        k: Non-negative integer scalar.
        P: A point on the curve (or ``None``).
        a: Coefficient *a* of the curve equation.
        p: Prime modulus defining the finite field.
        b: Optional coefficient *b*; if given, the curve and the point
            are validated.

    Returns:
        The point ``k * P``, or ``None`` for the point at infinity.

    Raises:
        ValueError: If *k* is negative.
        ValueError: If ``p <= 3`` or *p* turns out to be composite.  When *b*
            is given, also if *p* is not prime, the curve is singular or the
            point is not on it.
    """
    if k < 0:
        raise ValueError(f"Scalar k must be non-negative, got {k}.")
    _validate_inputs((P,), a, b, p)

    if k == 0 or P is None:
        return None

    result: Point = None
    addend: Point = P

    while k > 0:
        if k & 1:
            result = point_add(result, addend, a, p)
        addend = point_double(addend, a, p)
        k >>= 1

    return result


def ecdh_shared_secret(
    private_key: int,
    public_key: Point,
    a: int,
    p: int,
    b: Optional[int] = None,
) -> Point:
    """Compute the ECDH shared secret.

    The shared secret is the point ``private_key * public_key``.

    Args:
        private_key: The party's private scalar (positive integer).
        public_key: The other party's public-key point on the curve.
        a: Coefficient *a* of the curve equation.
        p: Prime modulus defining the finite field.
        b: Optional coefficient *b*; if given, the curve and the public
            key are validated (this rejects invalid-curve attacks).

    Returns:
        The shared-secret point on the curve, never the point at infinity.

    Raises:
        ValueError: If *private_key* is not a positive integer.
        ValueError: If the public key or the shared secret is the point at
            infinity, which anybody could guess.
        ValueError: If ``p <= 3`` or *p* turns out to be composite.  When *b*
            is given, also if *p* is not prime, the curve is singular or the
            public key is not on it.
    """
    if private_key <= 0:
        raise ValueError(f"Private key must be a positive integer, got {private_key}.")
    shared = scalar_multiply(private_key, public_key, a, p, b)
    if shared is None:
        raise ValueError(
            "The shared secret is the point at infinity. The public key is "
            "invalid or has an order that divides the private key; reject it."
        )
    return shared
