# gradient_descent.py
import numpy as np
from typing import Callable

# So many increases of f in a row are divergence, not noise or a single overshoot.
MAX_RISES = 10


@np.errstate(over="ignore", invalid="ignore")  # overflow is reported as an error below
def gradient_descent(
    f: Callable[[np.ndarray], float],
    grad_f: Callable[[np.ndarray], np.ndarray],
    x0: np.ndarray,
    learning_rate: float = 0.01,
    tol: float = 1e-6,
    max_iterations: int = 1000,
) -> np.ndarray:
    """
    Minimize f by repeated steps against its gradient, with a fixed step size.

    Args:
        f: The function to minimize. Its value is used to notice divergence.
        grad_f: The gradient of f, an array of the same shape as x.
        x0: Starting point.
        learning_rate: Multiple of the gradient to move in each step. It has to be
            smaller than 2 / L, where L is the largest curvature of f.
        tol: Stop when the length of the gradient is below this. It is measured in
            the units of the gradient, so scale f sensibly.
        max_iterations: Largest number of gradient evaluations.

    Returns:
        A point where the gradient nearly vanishes: usually a local minimum, but
        a saddle point also qualifies.

    Raises:
        ValueError: If the iteration diverges, if the gradient has the wrong
            shape, or if max_iterations is too small.
    """
    x = np.array(x0, dtype=float)
    value, rises = f(x), 0
    for _ in range(max_iterations):
        grad = np.asarray(grad_f(x))
        if grad.shape != x.shape:
            raise ValueError(f"The gradient has shape {grad.shape}, but x has {x.shape}.")
        if np.linalg.norm(grad) < tol:
            return x
        x = x - learning_rate * grad
        previous, value = value, f(x)
        rises = rises + 1 if value > previous else 0
        if rises == MAX_RISES or not (np.all(np.isfinite(x)) and np.isfinite(value)):
            raise ValueError("Gradient descent diverges. Use a smaller learning_rate.")
    raise ValueError(
        "Gradient descent did not converge within the maximum number of iterations."
    )
