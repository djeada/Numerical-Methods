import numpy as np
from typing import Callable, Tuple


def runge_kutta_4(
    f: Callable[[float, np.ndarray], np.ndarray],
    t0: float,
    y0: np.ndarray,
    t_end: float,
    h: float,
) -> Tuple[np.ndarray, np.ndarray]:
    """Integrate y' = f(t, y) from t0 to t_end with classical fourth-order RK.

    Steps have length h, except that the last one is shortened when
    (t_end - t0) / h is not an integer, so t[-1] == t_end exactly.

    Args:
        f: Right-hand side f(t, y). It receives y as an array of length d and
            returns d values (or one number when d = 1).
        t0, y0: Initial time and state, real or complex.
        t_end: Final time, not before t0.
        h: Positive step length.

    Returns:
        (t, y). y has shape (n + 1,) when y0 has a single component and
        (n + 1, d) when y0 has d > 1 components; y[i] approximates y(t[i]).

    Raises:
        ValueError: If h <= 0 or t_end < t0.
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
        ti = t[i]
        yi = y[i]
        hi = t[i + 1] - ti
        k1 = slope(ti, yi)
        k2 = slope(ti + hi / 2, yi + hi * k1 / 2)
        k3 = slope(ti + hi / 2, yi + hi * k2 / 2)
        k4 = slope(ti + hi, yi + hi * k3)
        y.append(yi + (hi / 6) * (k1 + 2 * k2 + 2 * k3 + k4))
    y = np.array(y)
    return t, (y.reshape(-1) if y0.size == 1 else y)
