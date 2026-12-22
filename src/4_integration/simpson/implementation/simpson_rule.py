from typing import Callable, List
import numpy as np


def _values(f: Callable, points: np.ndarray) -> np.ndarray:
    """Return f at every row of points, in one call if f accepts all rows at once.

    A function written for one point can misread the (N, dims) array: x[0] + x[1]
    then adds two points. So f first gets a probe with more rows than columns,
    and only one value per row counts as vectorized. Otherwise go row by row.
    """
    probe = np.resize(points, (points.shape[1] + 1, points.shape[1]))
    try:
        with np.errstate(all="ignore"):  # a misread probe may leave f's domain
            vectorized = np.shape(f(probe)) == (len(probe),)
    except Exception:
        vectorized = False
    values = np.asarray(f(points) if vectorized else [f(p) for p in points])
    if values.size != len(points):
        raise ValueError("f must return one number for each point.")
    return values.reshape(len(points))


def simpson_rule(f: Callable[[float], float], a: float, b: float, n: int) -> float:
    """Integrate f over [a, b] with the composite Simpson rule.

    Fourth order for smooth f, and exact for cubic polynomials.

    Args:
        f: Integrand. It is called with one number at a time.
        a, b: Finite limits of integration.
        n: Number of equal subintervals; even, since each parabola spans two.

    Returns:
        The estimate. Reversed limits (a > b) change its sign.

    Raises:
        ValueError: If n is not a positive even integer or a limit is infinite.
    """
    if n <= 0 or n % 2 != 0:
        raise ValueError("Number of intervals must be a positive even integer.")
    if not np.all(np.isfinite([a, b])):
        raise ValueError("Limits must be finite; substitute or truncate first.")
    x = np.linspace(a, b, n + 1)
    y = np.array([f(xi) for xi in x])
    h = (b - a) / n
    return (h / 3) * (y[0] + y[-1] + 4 * np.sum(y[1:-1:2]) + 2 * np.sum(y[2:-2:2]))


def simpson_rule_multidim(
    f: Callable[[np.ndarray], np.ndarray], bounds: List[tuple], n: int
) -> float:
    """Integrate f over a box with Simpson's rule along every axis.

    Uses (n + 1)^dims evaluations.

    Args:
        f: Integrand. Either takes one point, an array of length dims, or all
            points at once, shape (N, dims), and returns N values.
        bounds: One finite pair (a, b) per axis.
        n: Number of equal subintervals per axis; must be even.

    Returns:
        The estimate.

    Raises:
        ValueError: If n is not a positive even integer, a limit is infinite, or f does not
            return one number per point.
    """
    if n <= 0 or n % 2 != 0:
        raise ValueError("Number of intervals must be a positive even integer.")
    if not np.all(np.isfinite(bounds)):
        raise ValueError("Limits must be finite; substitute or truncate first.")
    dims = len(bounds)
    grids = [np.linspace(a, b, n + 1) for a, b in bounds]
    mesh = np.meshgrid(*grids, indexing="ij")
    points = np.stack(mesh, axis=-1).reshape(-1, dims)
    vals = _values(f, points).reshape([n + 1] * dims)
    h = [(b - a) / n for a, b in bounds]

    w_1d = np.ones(n + 1)
    w_1d[1:-1:2] = 4
    w_1d[2:-2:2] = 2
    W = w_1d
    for _ in range(dims - 1):
        W = np.outer(W, w_1d)
    W = W.reshape([n + 1] * dims)

    return np.sum(vals * W) * np.prod(h) / 3**dims
