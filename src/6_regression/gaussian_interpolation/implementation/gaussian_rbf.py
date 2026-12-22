"""Global Gaussian radial basis function (RBF) interpolation.

This is distinct from Gauss's equally spaced central-difference interpolation
implemented in ``gaussian_interpolation.py``.
"""

from __future__ import annotations

import numpy as np


class GaussianRBFInterpolator:
    """Interpolate one-dimensional data with a Gaussian RBF kernel.

    The kernel is ``exp(-(epsilon * (x - center)) ** 2)``. The weights
    solve the dense interpolation system once and are reused for queries.

    Parameters
    ----------
    x_data, y_data : array-like, shape (n,)
        Finite data at distinct nodes; ordering and equal spacing are not
        required. At least one data point must be supplied.
    epsilon : float, optional
        Positive, finite inverse width of the Gaussian; defaults to 1.

    Raises
    ------
    ValueError
        If the data or epsilon are invalid, or if rounding errors destroy the
        interpolant (see the notes).

    Notes
    -----
    Very small epsilon or closely spaced nodes make the rows of the kernel
    matrix nearly equal, and the weights then lose their digits. Large weights
    alone are harmless as long as their sum still reproduces the data, so that
    is what the constructor checks. It does not regularize the data.
    """

    def __init__(
        self, x_data: np.ndarray, y_data: np.ndarray, epsilon: float = 1.0
    ) -> None:
        nodes = np.asarray(x_data, dtype=float)
        values = np.asarray(y_data, dtype=float)
        if nodes.ndim != 1 or values.ndim != 1:
            raise ValueError("X and Y data must be one-dimensional.")
        if nodes.size == 0:
            raise ValueError("At least one data point is required.")
        if nodes.size != values.size:
            raise ValueError("X and Y data must have equal lengths.")
        if not np.all(np.isfinite(nodes)) or not np.all(np.isfinite(values)):
            raise ValueError("X and Y data must contain only finite values.")
        if np.unique(nodes).size != nodes.size:
            raise ValueError("X data must contain distinct nodes.")

        shape = float(epsilon)
        if not np.isfinite(shape) or shape <= 0:
            raise ValueError("epsilon must be finite and positive.")

        # The kernel is 1 - (epsilon * distance)^2 for close nodes. Below 1e-7 the
        # square drowns in the rounding error of the 1.
        if nodes.size > 1 and shape * np.min(np.diff(np.sort(nodes))) < 1e-7:
            raise ValueError(
                "Two nodes are too close together for this epsilon. "
                "Merge them or increase epsilon."
            )

        self.nodes = nodes.copy()
        self.epsilon = shape
        differences = self.nodes[:, None] - self.nodes[None, :]
        kernel = np.exp(-np.square(self.epsilon * differences))
        advice = "increase epsilon to make the bells narrower, or use fewer nodes."
        try:
            self.weights = np.linalg.solve(kernel, values)
        except np.linalg.LinAlgError as exc:
            raise ValueError(f"The kernel matrix is singular; {advice}") from exc
        # One part in 100 000 is invisible in a plot; beyond that, refuse.
        misfit = np.max(np.abs(kernel @ self.weights - values))
        if misfit > 1e-5 * np.max(np.abs(values)):
            raise ValueError(
                "The kernel matrix is so ill-conditioned that the interpolant "
                f"misses its own data; {advice}"
            )

    def __call__(self, points: np.ndarray | float) -> np.ndarray | float:
        """Evaluate a scalar or an array of queries, preserving its shape.

        Raises ValueError if a query is not finite.
        """
        queries = np.asarray(points, dtype=float)
        if not np.all(np.isfinite(queries)):
            raise ValueError("Query points must be finite.")
        basis = np.exp(-np.square(self.epsilon * (queries[..., None] - self.nodes)))
        result = basis @ self.weights
        return float(result) if queries.ndim == 0 else result


def gaussian_rbf_interpolation(
    x_data: np.ndarray, y_data: np.ndarray, point: float, epsilon: float = 1.0
) -> float:
    """Interpolate at a single point; use the class for many queries.

    Takes the data and epsilon of :class:`GaussianRBFInterpolator`, returns the
    value at *point*, and raises ValueError in the same cases.
    """
    return GaussianRBFInterpolator(x_data, y_data, epsilon)(point)
