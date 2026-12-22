import warnings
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


def gauss_seidel(
    A: np.ndarray,
    b: np.ndarray,
    x0: Optional[np.ndarray] = None,
    epsilon: float = 1e-8,
    max_iterations: int = 1000,
    max_iter: Optional[int] = None,
) -> np.ndarray:
    """
    Solve A x = b by Gauss-Seidel iteration.

    Converges from every start if A is strictly diagonally dominant or symmetric
    positive definite.

    Args:
        A: Square matrix with nonzero diagonal entries, shape (n, n).
        b: Right-hand side, shape (n,).
        x0: Starting guess with the shape of b; zero by default. It is not
            modified.
        epsilon: Stop when the estimated largest error is at most epsilon times
            the largest component of x. With epsilon=np.inf a single sweep is done.
        max_iterations: Maximum number of sweeps (same as in jacobi_method).
        max_iter: Deprecated alias of max_iterations; overrides it if given.

    Returns:
        The approximate solution, with the shape of b.

    Raises:
        ValueError: If the shapes do not fit, a diagonal entry is zero, or the
            iteration diverges or needs more than max_iterations sweeps.
    """
    if max_iter is not None:
        warnings.warn(
            "'max_iter' is deprecated; use 'max_iterations' instead.",
            DeprecationWarning,
            stacklevel=2,
        )
        max_iterations = max_iter
    dtype = np.result_type(np.asarray(A), np.asarray(b), float)
    A, b = np.asarray(A, dtype=dtype), np.asarray(b, dtype=dtype)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("Matrix A must be square.")
    n: int = A.shape[0]
    x: np.ndarray = np.zeros_like(b) if x0 is None else np.array(x0, dtype=dtype)
    if b.shape[:1] != (n,) or x.shape != b.shape:
        raise ValueError("b and x0 must have one entry per row of A.")
    if np.any(np.diag(A) == 0):
        raise ValueError("Matrix A has zero diagonal elements.")
    # The solution for b = 0 is 0, which sets no scale; the start does instead.
    floor = 0.0 if np.any(b) else np.abs(x).max(initial=0.0)
    steps: List[float] = []
    for _ in range(max_iterations):
        step = 0.0  # largest change of any unknown in this sweep
        for i in range(n):
            # x[:i] already holds new values, x[i + 1:] still the old ones.
            new = (b[i] - A[i, :i] @ x[:i] - A[i, i + 1 :] @ x[i + 1 :]) / A[i, i]
            step = np.maximum(step, np.abs(new - x[i]).max())  # keeps a NaN
            x[i] = new
        steps.append(step)
        scale = max(np.abs(x).max(initial=0.0) + step, floor)
        if step == 0 or _estimated_error(steps) <= epsilon * scale:
            return x
        if not step <= 1e16 * steps[0]:  # hopeless; also catches NaN
            raise ValueError(
                "Gauss-Seidel method did not converge: the steps keep growing. "
                "Reorder the equations to put large entries on the diagonal, or "
                "use a direct solver."
            )
    raise ValueError(
        "Gauss-Seidel method did not converge within the maximum number of "
        "iterations. Increase max_iterations or use a direct solver."
    )
