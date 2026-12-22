# power_method.py
import numpy as np
from typing import Optional, Tuple


def power_method(
    A: np.ndarray,
    tol: float = 1e-8,
    max_iterations: int = 1000,
    x0: Optional[np.ndarray] = None,
) -> Tuple[float, np.ndarray]:
    """
    Power method: the eigenvalue of largest magnitude of a real matrix.

    The direction error shrinks by about |lambda_2 / lambda_1| per step. This
    requires a single dominant eigenvalue and a start with a component along its
    eigenvector.

    Args:
        A: Real square matrix, shape (n, n).
        tol: Stop when |A x - lambda x| <= tol * |A x| for the unit vector x.
        max_iterations: Maximum number of multiplications by A.
        x0: Starting vector, nonzero. The default is a fixed vector of random
            numbers between 0 and 1. A regular vector such as (1, ..., 1) is
            often exactly perpendicular to the wanted eigenvector; a random one
            practically never is, and positive entries suit nonnegative matrices.

    Returns:
        (eigenvalue, eigenvector), the eigenvector having length one.

    Raises:
        ValueError: If A is not real and square, an iterate becomes zero, or the
            residual is not small after max_iterations steps. The last happens
            when lambda and -lambda, or a complex pair, tie for the largest
            magnitude.
    """
    A = np.asarray(A)
    if A.ndim != 2 or A.shape[0] != A.shape[1] or np.iscomplexobj(A):
        raise ValueError("Matrix must be real and square.")
    if x0 is None:
        x = np.random.default_rng(0).random(A.shape[0])
    else:
        x = np.array(x0, dtype=float)
    if not np.any(x):
        raise ValueError("The starting vector must not be zero.")
    x /= np.linalg.norm(x)
    for _ in range(max_iterations):
        y = A @ x
        y_norm = np.linalg.norm(y)
        if y_norm == 0:
            raise ValueError(
                "Encountered zero vector during iterations: A maps the iterate to "
                "zero. Try another x0 (if A is nilpotent, all eigenvalues are 0)."
            )
        eigenvalue = x @ y  # Rayleigh quotient, since x has length one
        if np.linalg.norm(y - eigenvalue * x) <= tol * y_norm:
            return float(eigenvalue), x
        # Dividing by the signed length keeps x from flipping at every step when
        # the eigenvalue is negative.
        x = y / np.copysign(y_norm, eigenvalue)
    raise ValueError(
        "Power method did not converge within the maximum number of iterations. "
        "If several eigenvalues share the largest magnitude, such as 1 and -1, "
        "apply it to A + s*I and subtract s; otherwise increase max_iterations."
    )
