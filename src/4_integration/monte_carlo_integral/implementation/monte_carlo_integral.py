from typing import Callable, Optional, Tuple, Union
import numpy as np

Estimate = Union[float, Tuple[float, float]]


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


def _estimate(values: np.ndarray, volume: float, return_error: bool) -> Estimate:
    """Return volume * mean(values), with its standard error if requested."""
    integral = volume * np.mean(values)
    if not return_error:
        return integral
    if len(values) < 2:
        raise ValueError("A standard error needs at least two samples.")
    return integral, abs(volume) * np.std(values, ddof=1) / np.sqrt(len(values))


def monte_carlo_integral(
    f: Callable[[np.ndarray], np.ndarray],
    a: float,
    b: float,
    num_samples: int = 1000000,
    seed: Optional[int] = 0,
    return_error: bool = False,
) -> Estimate:
    """Integrate f over [a, b] by averaging it at uniformly random points.

    Args:
        f: Integrand. It receives an array of points; a constant may be returned.
        a, b: Finite limits of integration.
        num_samples: Number of random points N.
        seed: The default 0 gives the same points in every call; None gives
            new points each time.
        return_error: Also return the standard error |b - a| * s / sqrt(N), with
            s the standard deviation of the sampled values.

    Returns:
        The estimate, or (estimate, standard error) if return_error is True.

    Raises:
        ValueError: If num_samples is not positive (or is 1 with return_error),
            or a limit is infinite.
    """
    if num_samples <= 0:
        raise ValueError("Number of samples must be greater than zero.")
    if not np.all(np.isfinite([a, b])):
        raise ValueError("Limits must be finite; substitute or truncate first.")
    rng = np.random.default_rng(seed)  # does not mutate global RNG state
    samples = a + (b - a) * rng.random(num_samples)
    values = np.broadcast_to(f(samples), samples.shape)  # f may be constant
    return _estimate(values, b - a, return_error)


def monte_carlo_integral_multidim(
    f: Callable[[np.ndarray], float],
    bounds: Tuple[Tuple[float, float], ...],
    num_samples: int = 1000000,
    seed: Optional[int] = 0,
    return_error: bool = False,
) -> Estimate:
    """Integrate f over a box by averaging it at uniformly random points.

    Args:
        f: Integrand. Either takes one point, an array of length dims, or all
            points at once, shape (N, dims), and returns N values. The second
            form is much faster.
        bounds: One finite pair (a, b) per axis.
        num_samples, seed, return_error: As in monte_carlo_integral; the volume
            of the box takes the place of b - a.

    Returns:
        The estimate, or (estimate, standard error) if return_error is True.

    Raises:
        ValueError: If num_samples is not positive (or is 1 with return_error),
            a limit is infinite, or f does not return one number per point.
    """
    if num_samples <= 0:
        raise ValueError("Number of samples must be greater than zero.")
    if not np.all(np.isfinite(bounds)):
        raise ValueError("Limits must be finite; substitute or truncate first.")
    rng = np.random.default_rng(seed)  # does not mutate global RNG state
    lower, upper = np.array(bounds, dtype=float).T
    samples = lower + (upper - lower) * rng.random((num_samples, len(bounds)))
    return _estimate(_values(f, samples), np.prod(upper - lower), return_error)
