import warnings
import numpy as np
from scipy.linalg import lu_factor, lu_solve
from typing import Optional, Tuple


def inverse_power_method(
    A: np.ndarray,
    tol: float = 1e-8,
    max_iterations: int = 10000,
    x0: Optional[np.ndarray] = None,
    shift: float = 0.0,
) -> Tuple[float, np.ndarray]:
    """
    Shifted inverse iteration: the eigenvalue of a real matrix closest to `shift`.

    This is the power method applied to the inverse of A - shift*I. The matrix is
    factored once, and each step solves (A - shift*I) y = x with the factors. The
    direction error shrinks by about |lambda_closest - shift| / |lambda_next - shift|
    per step, where lambda_next is the second-closest eigenvalue.

    Args:
        A: Real square matrix, shape (n, n).
        tol: Stop when a step turns the unit vector x by an angle of at most tol;
            then |A x - lambda x| <= tol * |lambda - shift|.
        max_iterations: Maximum number of steps.
        x0: Starting vector, nonzero; a fixed vector of random numbers by default.
        shift: Where to look. With 0, the eigenvalue of smallest magnitude is found.

    Returns:
        (eigenvalue, eigenvector), the eigenvector having length one.

    Raises:
        ValueError: If A is not real and square, if shift is exactly an
            eigenvalue, or if there is no convergence, as when two eigenvalues
            (possibly a complex pair) are equally close to the shift.
    """
    A = np.asarray(A)
    if A.ndim != 2 or A.shape[0] != A.shape[1] or np.iscomplexobj(A):
        raise ValueError("Matrix must be real and square.")
    n = A.shape[0]
    if x0 is None:
        x = np.random.default_rng(0).random(n)
    else:
        x = np.array(x0, dtype=float)
    if not np.any(x):
        raise ValueError("The starting vector must not be zero.")
    x /= np.linalg.norm(x)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # a zero pivot is reported below
        factors = lu_factor(A - shift * np.eye(n))
    # Only an exact zero is fatal. A tiny pivot means that the shift is very close
    # to an eigenvalue, which makes the iteration faster, not less accurate.
    if np.any(np.diag(factors[0]) == 0):
        raise ValueError(
            "Matrix (A - shift * I) is singular and cannot be inverted: the shift "
            "is an eigenvalue. Change it slightly to compute the eigenvector."
        )

    for _ in range(max_iterations):
        y = lu_solve(factors, x)
        y /= np.linalg.norm(y)
        turned = np.linalg.norm(y - (x @ y) * x)  # sine of the angle from x to y
        x = y
        if turned <= tol:
            return x @ A @ x, x  # Rayleigh quotient
    raise ValueError(
        "Inverse Power method did not converge within the maximum number of "
        "iterations. Two eigenvalues may be equally close to the shift; move it."
    )
