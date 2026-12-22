# local_optimization.py
import numpy as np
from typing import Callable, Optional, Tuple


def gradient_descent_optimize(
    f: Callable[[np.ndarray], float],
    grad_f: Callable[[np.ndarray], np.ndarray],
    x0: np.ndarray,
    learning_rate: float = 0.01,
    tol: float = 1e-6,
    max_iterations: int = 10000,
) -> np.ndarray:
    """
    Gradient descent for unconstrained minimization.

    Args:
        f: Objective function.
        grad_f: Gradient of the objective function.
        x0: Initial point.
        learning_rate: Step size.
        tol: Convergence tolerance on the gradient norm.
        max_iterations: Maximum number of iterations.

    Returns:
        Approximate minimizer x*. A start where the gradient already vanishes
        is returned unchanged, whether it is a minimum or not.

    Raises:
        ValueError: If the iterates grow without bound.
        ValueError: If the method does not converge.
    """
    x = np.array(x0, dtype=float)
    # Divergence ends in overflow; it is reported below, not as a warning.
    with np.errstate(over="ignore", invalid="ignore"):
        for iteration in range(max_iterations):
            g = np.asarray(grad_f(x), dtype=float)
            norm = np.linalg.norm(g)
            if not np.isfinite(norm):
                raise ValueError(
                    f"Gradient descent diverged after {iteration} iterations. Use a "
                    "smaller learning_rate, or check that f is bounded below."
                )
            if norm < tol:
                return x
            x = x - learning_rate * g
    raise ValueError(
        "Gradient descent did not converge within the maximum number of iterations."
    )


def newtons_method_optimize(
    f: Callable[[np.ndarray], float],
    grad_f: Callable[[np.ndarray], np.ndarray],
    hess_f: Callable[[np.ndarray], np.ndarray],
    x0: np.ndarray,
    tol: float = 1e-8,
    max_iterations: int = 100,
) -> np.ndarray:
    """
    Newton's method for unconstrained minimization.

    Uses exact Hessian information to achieve quadratic convergence
    near the solution. The iteration itself is attracted to any point with
    zero gradient, so the Hessian is checked once more at the end.

    Args:
        f: Objective function.
        grad_f: Gradient of the objective.
        hess_f: Hessian of the objective.
        x0: Initial point.
        tol: Convergence tolerance on the gradient norm.
        max_iterations: Maximum number of iterations.

    Returns:
        Approximate minimizer x*.

    Raises:
        ValueError: If the Hessian is singular during iteration.
        ValueError: If the iterates leave the region where f is defined.
        ValueError: If the limit is a saddle point or a maximum, recognized by
            a negative Hessian eigenvalue.
        ValueError: If the method does not converge.
    """
    x = np.array(x0, dtype=float)
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        for iteration in range(max_iterations):
            g = np.asarray(grad_f(x), dtype=float)
            H = np.asarray(hess_f(x), dtype=float)
            if not (np.all(np.isfinite(g)) and np.all(np.isfinite(H))):
                raise ValueError(
                    f"Newton's method diverged: derivatives are not finite at "
                    f"iteration {iteration}, x = {x}. Start closer to the minimum."
                )
            if np.linalg.norm(g) < tol:
                curvature = np.linalg.eigvalsh(H)
                if curvature[0] < -1e-8 * np.abs(curvature).max():
                    raise ValueError(
                        f"Newton's method converged to x = {x}, which is a saddle "
                        "point or a maximum: the Hessian has the negative "
                        f"eigenvalue {curvature[0]:.3g}. Try another start."
                    )
                return x
            try:
                d = np.linalg.solve(H, -g)
            except np.linalg.LinAlgError:
                raise ValueError(
                    f"Hessian is singular at iteration {iteration}, x = {x}."
                )
            x = x + d
    raise ValueError(
        "Newton's method did not converge within the maximum number of iterations."
    )


def _wolfe_line_search(
    f: Callable[[np.ndarray], float],
    grad_f: Callable[[np.ndarray], np.ndarray],
    x: np.ndarray,
    d: np.ndarray,
    fx: float,
    slope: float,
    c1: float,
    c2: float,
    alpha_init: float = 1.0,
    alpha_max: float = 1e10,
    max_iterations: int = 100,
) -> Optional[Tuple[float, float, np.ndarray]]:
    """
    Line search for a step satisfying the strong Wolfe conditions
    (bracketing phase followed by bisection zoom, cf. Nocedal & Wright,
    Algorithms 3.5 and 3.6).

        f(x + a d) <= f(x) + c1 a g^T d          (sufficient decrease)
        |grad f(x + a d)^T d| <= c2 |g^T d|      (curvature)

    Args:
        f, grad_f: Objective and its gradient.
        x: Current point.
        d: Descent direction.
        fx: f(x).
        slope: Directional derivative g^T d at x (must be negative).
        c1, c2: Wolfe constants with 0 < c1 < c2 < 1.
        alpha_init: First trial step length.
        alpha_max: Upper bound on the step length.
        max_iterations: Maximum trial steps in each phase.

    Returns:
        (alpha, f(x + alpha d), grad f(x + alpha d)) or None if no
        acceptable step was found.
    """

    def phi(a):
        # A trial step may leave the domain of f; NaN there means "too far".
        value = f(x + a * d)
        return np.inf if np.isnan(value) else value

    def dphi(a):
        return grad_f(x + a * d) @ d

    def zoom(lo, hi, phi_lo):
        for _ in range(max_iterations):
            a = 0.5 * (lo + hi)
            phi_a = phi(a)
            if phi_a > fx + c1 * a * slope or phi_a >= phi_lo:
                hi = a
            else:
                dphi_a = dphi(a)
                if abs(dphi_a) <= -c2 * slope:
                    return a
                if dphi_a * (hi - lo) >= 0:
                    hi = lo
                lo, phi_lo = a, phi_a
        return None

    alpha_prev, phi_prev = 0.0, fx
    alpha = alpha_init
    for i in range(max_iterations):
        phi_a = phi(alpha)
        if phi_a > fx + c1 * alpha * slope or (i > 0 and phi_a >= phi_prev):
            found = zoom(alpha_prev, alpha, phi_prev)
            break
        dphi_a = dphi(alpha)
        if abs(dphi_a) <= -c2 * slope:
            found = alpha
            break
        if dphi_a >= 0:
            found = zoom(alpha, alpha_prev, phi_a)
            break
        if alpha >= alpha_max:
            found = None
            break
        alpha_prev, phi_prev = alpha, phi_a
        alpha = min(2.0 * alpha, alpha_max)
    else:
        found = None

    if found is None:
        return None
    x_new = x + found * d
    return found, f(x_new), grad_f(x_new)


def bfgs(
    f: Callable[[np.ndarray], float],
    grad_f: Callable[[np.ndarray], np.ndarray],
    x0: np.ndarray,
    tol: float = 1e-6,
    max_iterations: int = 1000,
    c1: float = 1e-4,
    c2: float = 0.9,
    callback: Optional[Callable[[np.ndarray], None]] = None,
) -> np.ndarray:
    """
    BFGS quasi-Newton method for unconstrained minimization.

    Builds an approximation to the inverse Hessian using gradient
    differences, achieving superlinear convergence without computing
    the exact Hessian. Step lengths satisfy the strong Wolfe conditions,
    which guarantee y^T s > 0 so the update keeps the approximation
    positive definite.

    Args:
        f: Objective function. It may return NaN or inf outside its domain.
        grad_f: Gradient of the objective.
        x0: Initial point.
        tol: Convergence tolerance on the gradient norm.
        max_iterations: Maximum number of iterations.
        c1: Sufficient decrease parameter for Wolfe conditions.
        c2: Curvature condition parameter for Wolfe conditions
            (0 < c1 < c2 < 1).
        callback: Optional function called with the iterate after each step.

    Returns:
        Approximate minimizer x*. A start where the gradient already vanishes
        is returned unchanged, whether it is a minimum or not.

    Raises:
        ValueError: If c1 and c2 do not satisfy 0 < c1 < c2 < 1.
        ValueError: If f is not finite at x0.
        ValueError: If the line search fails along a steepest-descent step.
        ValueError: If the method does not converge.
    """
    if not 0.0 < c1 < c2 < 1.0:
        raise ValueError("Wolfe constants must satisfy 0 < c1 < c2 < 1.")

    x = np.array(x0, dtype=float)
    n = len(x)
    I = np.eye(n)
    H = I.copy()
    fx = f(x)
    g = np.asarray(grad_f(x), dtype=float)
    if not np.isfinite(fx):
        raise ValueError("f must be finite at the starting point x0.")

    for _ in range(max_iterations):
        if np.linalg.norm(g) < tol:
            return x

        d = -H @ g
        slope = g @ d
        if slope >= 0:
            # H lost positive definiteness numerically: restart.
            H = I.copy()
            d = -g
            slope = g @ d

        # Trial points may overflow or leave the domain; the search handles it.
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            result = _wolfe_line_search(f, grad_f, x, d, fx, slope, c1, c2)
        if result is None and not np.array_equal(H, I):
            # Retry along steepest descent with a fresh Hessian model.
            H = I.copy()
            d = -g
            slope = g @ d
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                result = _wolfe_line_search(f, grad_f, x, d, fx, slope, c1, c2)
        if result is None:
            raise ValueError(
                "BFGS line search failed to find a step satisfying the Wolfe "
                f"conditions at x = {x}, where the gradient norm is "
                f"{np.linalg.norm(g):.3g}. Check that grad_f matches f and that f is "
                "smooth and bounded below; near a minimum, use a larger tol."
            )
        alpha, fx, g_new = result

        s = alpha * d
        y = g_new - g
        x = x + s

        ys = y @ s
        # Skip the update when the curvature is lost in rounding.
        if ys > 1e-14 * np.linalg.norm(y) * np.linalg.norm(s):
            rho = 1.0 / ys
            V1 = I - rho * np.outer(s, y)
            V2 = I - rho * np.outer(y, s)
            H = V1 @ H @ V2 + rho * np.outer(s, s)

        g = g_new
        if callback is not None:
            callback(x)

    raise ValueError("BFGS did not converge within the maximum number of iterations.")
