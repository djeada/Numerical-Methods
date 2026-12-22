import numpy as np
from typing import Callable, Tuple


def picard_method(
    f: Callable[[float, np.ndarray], np.ndarray],
    t0: float,
    y0: np.ndarray,
    t_end: float,
    h: float,
    tol: float = 1e-6,
    max_iterations: int = 1000,
) -> Tuple[np.ndarray, np.ndarray]:
    """Integrate y' = f(t, y) with the implicit midpoint rule.

    Despite the name, this is not Picard iteration on whole functions (see the
    notes). Each step solves the implicit midpoint equation
    y_{n+1} = y_n + h f(t_n + h/2, (y_n + y_{n+1})/2)
    by Picard-style repeated substitution, starting from y_{n+1} = y_n. The method
    is second order. With L the Lipschitz constant of f in y, the substitution
    converges when h * L / 2 < 1.

    Steps have length h, except that the last one is shortened when
    (t_end - t0) / h is not an integer, so t[-1] == t_end exactly.

    Args:
        f: Right-hand side f(t, y). It receives y as an array of length d and
            returns d values (or one number when d = 1).
        t0, y0: Initial time and state, real or complex.
        t_end: Final time, not before t0.
        h: Positive step length.
        tol: Stop a step's iteration when y_{n+1} changes by at most tol times
            the size of the solution (largest component).
        max_iterations: Largest number of substitutions per step.

    Returns:
        (t, y). y has shape (n + 1,) when y0 has a single component and
        (n + 1, d) when y0 has d > 1 components; y[i] approximates y(t[i]).

    Raises:
        ValueError: If h <= 0 or t_end < t0. Also if the iteration does not
            converge in some step, usually because h * L / 2 >= 1.
    """
    if h <= 0:
        raise ValueError("Step size h must be positive.")
    if t_end < t0:
        raise ValueError("t_end must be greater than or equal to t0.")
    y0 = np.atleast_1d(y0)
    y0 = y0.astype(np.result_type(y0, np.float64))  # at least double precision
    n_full = int(np.floor((t_end - t0) / h + 1e-9))
    t = t0 + h * np.arange(n_full + 1)
    if t_end - t[-1] > 1e-9 * h:
        t = np.append(t, t_end)  # shortened final step
    else:
        t[-1] = t_end

    def slope(t, y):
        # The copies protect stored states from an f that changes y in place or
        # reuses one output array; np.array also lets f return a list.
        return np.broadcast_to(np.array(f(t, y.copy())), y.shape)

    y = [y0]
    for i in range(len(t) - 1):
        hi = t[i + 1] - t[i]
        y_prev = y[i]
        y_next = y_prev
        for _ in range(max_iterations):
            with np.errstate(all="ignore"):  # divergence is reported below
                y_new = y_prev + hi * slope(t[i] + 0.5 * hi, 0.5 * (y_prev + y_next))
                change = np.max(np.abs(y_new - y_next))
            y_next = y_new
            if not np.isfinite(change):
                raise ValueError(
                    f"Iteration diverged in the step from t = {t[i]:g}. Use a smaller h."
                )
            # Not relative to y_next alone, which may happen to pass through zero.
            if change <= tol * max(np.max(np.abs(y_next)), np.max(np.abs(y_prev))):
                break
        else:
            raise ValueError(
                f"Iteration did not converge in the step from t = {t[i]:g} after "
                f"{max_iterations} substitutions. Use a smaller h, or raise "
                "max_iterations or tol."
            )
        y.append(y_next)
    y = np.array(y)
    return t, (y.reshape(-1) if y0.size == 1 else y)
