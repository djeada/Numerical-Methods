# newton_raphson.py
import numpy as np
from typing import Callable, Optional

EPS = np.finfo(float).eps


def newton_raphson(
    f: Callable[[float], float],
    df: Callable[[float], float],
    x0: float,
    tol: float = 1e-8,
    max_iterations: int = 1000,
) -> float:
    """
    Newton-Raphson method for finding the root of a real-valued function.

    Args:
        f (Callable[[float], float]): The function for which to find the root.
        df (Callable[[float], float]): The derivative of the function f.
        x0 (float): Initial guess for the root.
        tol (float, optional): Stop when a step is shorter than this, in the
            units of x. Defaults to 1e-8.
        max_iterations (int, optional): Maximum number of iterations. Defaults to 1000.

    Returns:
        float: The estimated root of the function. An x with f(x) = 0 is returned
            at once, whatever the derivative is there.

    Raises:
        ValueError: If the derivative is exactly zero (or the Newton step overflows).
        ValueError: If an iterate leaves the domain of f, so that f or df is not a number.
        ValueError: If the method does not converge within the maximum number of iterations.
    """
    x = np.float64(1) * x0  # double precision, also for integers
    for iteration in range(1, max_iterations + 1):
        fx = f(x)
        if fx == 0:
            return x
        dfx = df(x)
        if np.isnan(fx) or np.isnan(dfx):
            raise ValueError(
                f"f or df is not a number at iteration {iteration}, x = {x}. "
                "Start closer to the root."
            )
        # Only an exactly zero derivative (or one so small that the step
        # overflows) is rejected; a fixed absolute threshold would wrongly
        # reject functions whose natural scale is small, e.g. 1e-20 * (x - 2).
        with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
            step = fx / dfx if dfx != 0.0 else np.inf
        if not np.isfinite(step):
            raise ValueError(f"Derivative is zero at iteration {iteration}, x = {x}.")
        x_new = x - step
        # For large x, steps of a few rounding units are as short as they get.
        if np.abs(x_new - x) < tol + 4 * EPS * np.abs(x_new):
            return x_new
        x = x_new
    raise ValueError(
        "Newton-Raphson method did not converge within the maximum number of iterations."
    )


def newton_raphson_system(
    F: Callable[[np.ndarray], np.ndarray],
    J: Callable[[np.ndarray], np.ndarray],
    x0: Optional[np.ndarray] = None,
    tol: float = 1e-8,
    max_iterations: int = 1000,
) -> np.ndarray:
    """
    Newton-Raphson method for finding the root of a system of nonlinear equations.

    Args:
        F (Callable[[np.ndarray], np.ndarray]): The system of functions.
        J (Callable[[np.ndarray], np.ndarray]): The Jacobian matrix of F.
        x0 (Optional[np.ndarray], optional): Initial guess for the roots. Defaults to None.
        tol (float, optional): Stop when no component moves by more than this.
            Defaults to 1e-8.
        max_iterations (int, optional): Maximum number of iterations. Defaults to 1000.

    Returns:
        np.ndarray: The estimated roots of the system.

    Raises:
        ValueError: If the Jacobian is singular at any iteration.
        ValueError: If an iterate is not finite or leaves the domain of F.
        ValueError: If the method does not converge within the maximum number of iterations.
        ValueError: If the initial guess x0 is not provided.
    """
    if x0 is None:
        raise ValueError("Initial guess x0 must be provided")
    x = np.array(x0, dtype=float)
    for iteration in range(1, max_iterations + 1):
        Fx = np.asarray(F(x))
        if np.all(Fx == 0):
            return x
        Jx = np.asarray(J(x))
        try:
            delta = np.linalg.solve(Jx, -Fx)
        except np.linalg.LinAlgError:
            raise ValueError(f"Jacobian is singular at iteration {iteration}, x = {x}.")
        if not np.all(np.isfinite(delta)):
            raise ValueError(f"The step is not finite at iteration {iteration}, x = {x}.")
        x_new = x + delta
        if np.max(np.abs(delta)) < tol + 4 * EPS * np.max(np.abs(x_new)):
            return x_new
        x = x_new
    raise ValueError(
        "Newton-Raphson method did not converge within the maximum number of iterations."
    )
