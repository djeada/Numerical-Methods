import secrets
from operator import index
from typing import List, Optional, Tuple, Union

import numpy as np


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


def _field_elements(values, modulus: int) -> List[int]:
    """Reduce whole numbers to exact Python integers in the range 0 to modulus - 1.

    NumPy arrays are avoided: they would turn a mix of values below and above
    2**63 into floats and lose their last digits.
    """
    if any(int(v) != v for v in values):
        raise ValueError("Finite field arithmetic needs whole numbers.")
    return [int(v) % modulus for v in values]


def _distinct_nodes(values, modulus: Optional[int], name: str) -> list:
    """Return the x coordinates as floats or field elements; reject repeats."""
    if modulus is None:
        # Floats, because differences of unsigned integers would wrap around.
        nodes = np.asarray(values, dtype=float).tolist()
    else:
        nodes = _field_elements(values, modulus)
    if len(set(nodes)) != len(nodes):
        where = "" if modulus is None else f" modulo the modulus {modulus}"
        raise ValueError(f"{name} must contain unique values{where}.")
    return nodes


def lagrange_basis(
    i: int,
    x_values: Union[List[float], np.ndarray],
    x: Union[float, int],
    modulus: Optional[int] = None,
) -> Union[float, int]:
    """
    Compute the i-th Lagrange basis polynomial evaluated at x.

    The i-th basis polynomial is defined as:
        L_i(x) = product over j != i of (x - x_j) / (x_i - x_j)

    If modulus is provided, all arithmetic is performed in the finite
    field Z/modulus using modular inverse (for Shamir's Secret Sharing).

    Args:
        i: Index of the basis polynomial.
        x_values: Array of x coordinates of the data points.
        x: Point at which to evaluate the basis polynomial.
        modulus: Optional prime modulus for finite field arithmetic.

    Returns:
        Value of the i-th Lagrange basis polynomial at x.

    Raises:
        ValueError: If i is out of range or x_values has duplicate entries.
            With a modulus, also if a value is not a whole number, or if the
            modulus is not prime and a difference has no inverse.
    """
    x_values = _distinct_nodes(x_values, modulus, "x_values")

    if i < 0 or i >= len(x_values):
        raise ValueError(
            f"Index i={i} is out of range for {len(x_values)} data points."
        )

    if modulus is not None:
        (x,) = _field_elements([x], modulus)

    result: Union[float, int] = 1

    for j in range(len(x_values)):
        if j == i:
            continue
        numerator = x - x_values[j]
        denominator = x_values[i] - x_values[j]
        if modulus is None:
            result = result * numerator / denominator
            continue
        try:
            inverse = pow(denominator, -1, modulus)
        except ValueError as exc:
            raise ValueError(
                f"{denominator} has no inverse modulo {modulus}: "
                "the modulus must be prime."
            ) from exc
        result = result * numerator * inverse % modulus

    return result


def lagrange_interpolate(
    x_data: Union[List[float], np.ndarray],
    y_data: Union[List[float], np.ndarray],
    x: Union[float, int],
    modulus: Optional[int] = None,
) -> Union[float, int]:
    """
    Evaluate the Lagrange interpolating polynomial at point x.

    Constructs the unique polynomial of degree at most n-1 that passes
    through all n data points and evaluates it at x.  When a modulus is
    provided, computation is done in the finite field Z/modulus, which
    is the core operation used to reconstruct a secret in Shamir's
    Secret Sharing scheme.

    Args:
        x_data: Array of x coordinates of the data points.
        y_data: Array of y coordinates of the data points.
        x: Point at which to evaluate the interpolating polynomial.
        modulus: Optional prime modulus for finite field arithmetic.

    Returns:
        Value of the interpolating polynomial at x.

    Raises:
        ValueError: If x_data and y_data differ in length, are empty,
            or contain duplicate x values.  With a modulus, also if a value is
            not a whole number, or if the modulus is not prime and a difference
            has no inverse.
    """
    if len(x_data) != len(y_data):
        raise ValueError(
            f"x_data (length {len(x_data)}) and y_data (length {len(y_data)}) "
            "must have the same length."
        )

    if len(x_data) == 0:
        raise ValueError("At least one data point is required.")

    x_data = _distinct_nodes(x_data, modulus, "x_data")
    if modulus is not None:
        y_data = _field_elements(y_data, modulus)

    result: Union[float, int] = 0

    for i in range(len(x_data)):
        result = result + y_data[i] * lagrange_basis(i, x_data, x, modulus)
        if modulus is not None:
            result %= modulus

    return result


def generate_shares(
    secret: int,
    num_shares: int,
    threshold: int,
    prime: int,
) -> List[Tuple[int, int]]:
    """
    Generate shares for Shamir's Secret Sharing.

    A random polynomial of degree (threshold - 1) is constructed with the
    constant term equal to the secret.  Each share is a point (x, f(x))
    evaluated over the finite field Z/prime.

    Args:
        secret: The integer secret to share (must be >= 0).
        num_shares: Total number of shares to generate.
        threshold: Minimum number of shares required to reconstruct the secret.
        prime: A prime number strictly greater than the secret.

    Returns:
        List of (x, y) tuples representing the shares.

    Raises:
        TypeError: If the secret is not an integer.
        ValueError: If the secret is negative or not smaller than the prime, the
            threshold is below 1 or above num_shares, there are not fewer shares
            than the prime, or the prime is not prime.
    """
    secret = index(secret)  # an exact Python integer, also for NumPy integers

    if secret < 0:
        raise ValueError("Secret must be a non-negative integer.")

    if threshold < 1:
        raise ValueError("Threshold must be at least 1.")

    if threshold > num_shares:
        raise ValueError(
            f"Threshold ({threshold}) must be <= num_shares ({num_shares})."
        )

    if num_shares >= prime:
        raise ValueError(
            f"num_shares ({num_shares}) must be less than prime ({prime}); "
            "otherwise share x-coordinates repeat modulo the prime or hit x = 0."
        )

    if prime <= secret:
        raise ValueError(
            f"Prime ({prime}) must be strictly greater than the secret ({secret})."
        )

    # Modulo a composite number not every division is possible: some groups could
    # not reconstruct, and some shares would give away part of the secret.
    if not _is_prime(prime):
        raise ValueError(f"The modulus must be prime, got {prime}.")

    # Build a random polynomial of degree (threshold - 1) with constant term = secret
    coefficients = [secret] + [secrets.randbelow(prime) for _ in range(threshold - 1)]

    shares: List[Tuple[int, int]] = []
    for i in range(1, num_shares + 1):
        y = 0
        for power, coeff in enumerate(coefficients):
            y = (y + coeff * pow(i, power, prime)) % prime
        shares.append((i, y))

    return shares


def reconstruct_secret(
    shares: List[Tuple[int, int]],
    prime: int,
) -> int:
    """
    Reconstruct the secret from shares using Lagrange interpolation at x=0.

    Given at least *threshold* shares produced by ``generate_shares``, this
    function recovers the original secret by evaluating the Lagrange
    interpolating polynomial at x = 0 over the finite field Z/prime.

    Args:
        shares: List of (x, y) tuples (at least *threshold* shares).
        prime: The prime modulus used during share generation.

    Returns:
        The reconstructed secret as an integer.

    Raises:
        ValueError: If the list is empty, the modulus is not prime, or two shares
            have the same x.  Also if a share has x = 0: that is the position of
            the secret, so no honest dealer hands it out.
    """
    if not shares:
        raise ValueError("At least one share is required.")
    if not _is_prime(prime):
        raise ValueError(f"The modulus must be prime, got {prime}.")

    x_data = [s[0] for s in shares]
    y_data = [s[1] for s in shares]
    if any(x % prime == 0 for x in x_data):
        raise ValueError("A share with x = 0 is not valid.")

    return int(lagrange_interpolate(x_data, y_data, 0, modulus=prime))
