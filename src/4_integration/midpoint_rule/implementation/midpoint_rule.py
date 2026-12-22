from typing import Callable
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


def midpoint_rule(f: Callable[[np.ndarray], np.ndarray], a: float, b: float, n: int) -> float:
    """Integrate f over [a, b] with the composite midpoint rule.

    Second order: the error is about h^2 (f'(b) - f'(a)) / 24 for smooth f.

    Args:
        f: Integrand. It receives an array of points; a constant may be returned.
        a, b: Finite limits of integration.
        n: Number of equal panels.

    Returns:
        The estimate. Reversed limits (a > b) change its sign.

    Raises:
        ValueError: If n is not a positive integer or a limit is infinite.
    """
    if n <= 0 or n != int(n):
        raise ValueError("Number of intervals must be a positive integer.")
    if not np.all(np.isfinite([a, b])):
        raise ValueError("Limits must be finite; substitute or truncate first.")
    h = (b - a) / n
    midpoints = a + h * (np.arange(n) + 0.5)
    values = np.broadcast_to(f(midpoints), midpoints.shape)  # f may be constant
    return h * np.sum(values)


def midpoint_rule_multidim(
    f: Callable[[np.ndarray], float], bounds: list, n: int
) -> float:
    """Integrate f over a box with the midpoint rule along every axis.

    Uses n^dims evaluations.

    Args:
        f: Integrand. Either takes one point, an array of length dims, or all
            points at once, shape (N, dims), and returns N values.
        bounds: One finite pair (a, b) per axis.
        n: Number of equal panels per axis.

    Returns:
        The estimate.

    Raises:
        ValueError: If n is not a positive integer, a limit is infinite, or f does not
            return one number per point.
    """
    if n <= 0 or n != int(n):
        raise ValueError("Number of intervals must be a positive integer.")
    if not np.all(np.isfinite(bounds)):
        raise ValueError("Limits must be finite; substitute or truncate first.")
    h = np.array([(b - a) / n for a, b in bounds])
    grids = [a + h_i * (np.arange(n) + 0.5) for (a, _), h_i in zip(bounds, h)]
    mesh = np.meshgrid(*grids, indexing="ij")
    points = np.stack(mesh, axis=-1).reshape(-1, len(bounds))
    return np.prod(h) * np.sum(_values(f, points))
