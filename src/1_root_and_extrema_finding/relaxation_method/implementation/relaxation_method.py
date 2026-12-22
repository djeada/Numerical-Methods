# relaxation_method.py
import numpy as np
from typing import Callable, Optional


@np.errstate(over="ignore", invalid="ignore")  # overflow is reported as an error below
def relaxation_method(
    func: Callable[[float], float],
    initial_guess: float,
    omega: Optional[float] = None,
    tol: float = 1e-6,
    max_iterations: int = 100000,
) -> float:
    """
    Relaxation (fixed-point) method for solving x = func(x).

    Each step is x_new = (1 - w) * x + w * func(x). If omega is None, w is
    chosen adaptively at every iterate from the numerical slope g' of func:
    w = -1 / g' when |g'| >= 1, otherwise w = 1 (plain fixed-point iteration).
    Otherwise the supplied omega is used for every step.

    If the equation has several solutions, w influences which one is found. The
    adaptive choice makes steep fixed points attractive, so it may end at a
    different solution than plain iteration (omega=1) from the same start.

    Args:
        func: The map g in x = g(x).
        initial_guess: Starting point.
        omega: Relaxation factor, or None for the adaptive choice.
        tol: Stop when both the step |x_new - x| and the mismatch |func(x) - x|
            are below this. If g' is close to 1 at the solution, the error can
            be much larger.
        max_iterations: Largest number of steps.

    Returns:
        The estimated fixed point.

    Raises:
        ValueError: If the iterates grow without bound, or if the method does
            not converge within max_iterations.
    """
    x = np.float64(1) * initial_guess  # double precision, also for integers
    for _ in range(max_iterations):
        gx = func(x)
        if omega is None:
            # Adaptive relaxation factor based on the slope of func at x
            delta = 1e-8 * max(1.0, np.abs(x))
            f_prime = (func(x + delta) - func(x - delta)) / (2 * delta)
            w = -1.0 / f_prime if np.abs(f_prime) >= 1 else 1.0
        else:
            w = omega
        x_new = (1 - w) * x + w * gx
        if not np.isfinite(x_new):
            raise ValueError("Relaxation method diverges. Try another omega or start.")
        # The step is w * (gx - x). A small w makes it short anywhere, so the
        # mismatch gx - x has to be small as well.
        if max(1.0, np.abs(w)) * np.abs(gx - x) < tol + 4 * np.finfo(float).eps * np.abs(x):
            return x_new
        x = x_new
    raise ValueError(
        "Relaxation method did not converge within the maximum number of iterations."
    )
