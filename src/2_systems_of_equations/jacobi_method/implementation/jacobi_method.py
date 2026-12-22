# jacobi_method.py
import numpy as np
from typing import List, Optional


def _estimated_error(steps: List[float]) -> float:
    """
    Estimate the remaining error from the sizes of the last three steps.

    Suppose two sweeps multiply the step size by q. Then the steps still to come
    add up to (last two steps) * (q + q^2 + ...) = (last two steps) * q / (1 - q).
    Two sweeps are compared, not one, because the step sizes often alternate.
    """
    if len(steps) < 3:
        return np.inf
    q = steps[-1] / steps[-3]
    return (steps[-1] + steps[-2]) * q / (1 - q) if q < 1 else np.inf


def jacobi_method(
    A: np.ndarray,
    b: np.ndarray,
    x0: Optional[np.ndarray] = None,
    epsilon: float = 1e-8,
    max_iterations: int = 1000,
) -> np.ndarray:
    """
    Solve A x = b by Jacobi iteration.

    Converges from every start if A is strictly diagonally dominant, and in
    general exactly when the spectral radius of I - D^-1 A is below one.

    Args:
        A: Square matrix with nonzero diagonal entries, shape (n, n).
        b: Right-hand side, shape (n,).
        x0: Starting guess, shape (n,); zero by default. It is not modified.
        epsilon: Stop when the estimated largest error is at most epsilon times
            the largest component of x. With epsilon=np.inf a single sweep is done.
        max_iterations: Maximum number of sweeps.

    Returns:
        The approximate solution, shape (n,).

    Raises:
        ValueError: If the shapes do not fit, a diagonal entry is zero, or the
            iteration diverges or needs more than max_iterations sweeps.
    """
    dtype = np.result_type(np.asarray(A), np.asarray(b), float)
    A, b = np.asarray(A, dtype=dtype), np.asarray(b, dtype=dtype)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("Matrix A must be square.")
    n = A.shape[0]
    x = np.zeros(n, dtype=dtype) if x0 is None else np.array(x0, dtype=dtype)
    if b.shape != (n,) or x.shape != (n,):
        raise ValueError("b and x0 must be vectors with one entry per row of A.")
    D = np.diag(A)
    if np.any(D == 0):
        raise ValueError("Matrix A has zero diagonal elements.")
    R = A - np.diagflat(D)
    # The solution for b = 0 is 0, which sets no scale; the start does instead.
    floor = 0.0 if np.any(b) else np.abs(x).max(initial=0.0)
    steps: List[float] = []
    for _ in range(max_iterations):
        x_new = (b - R @ x) / D
        steps.append(np.abs(x_new - x).max(initial=0.0))
        x = x_new
        scale = max(np.abs(x).max(initial=0.0) + steps[-1], floor)
        if steps[-1] == 0 or _estimated_error(steps) <= epsilon * scale:
            return x
        if not steps[-1] <= 1e16 * steps[0]:  # hopeless; also catches NaN
            raise ValueError(
                "Jacobi method did not converge: the steps keep growing. Reorder "
                "the equations to put large entries on the diagonal, or use a "
                "direct solver."
            )
    raise ValueError(
        "Jacobi method did not converge within the maximum number of iterations. "
        "Increase max_iterations or use a direct solver."
    )
