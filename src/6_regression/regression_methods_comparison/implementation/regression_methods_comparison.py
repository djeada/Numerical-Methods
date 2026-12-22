import numpy as np
from typing import Dict, List, Tuple, Callable


def compute_metrics(y_true: np.ndarray, y_pred: np.ndarray) -> Dict[str, float]:
    """Measure how far the predictions are from the observations.

    Returns a dictionary with ``rmse``, ``mae``, ``r_squared``, ``max_error`` and
    ``rss`` (residual sum of squares). R^2 is undefined for constant ``y_true``;
    it is reported as 1.0 for an exact fit and 0.0 otherwise.

    Raises ValueError if the shapes differ or the arrays are empty.
    """
    # Floating point first: differences of unsigned integers would wrap around.
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)
    if y_true.shape != y_pred.shape:
        raise ValueError("y_true and y_pred must have the same shape.")
    if len(y_true) == 0:
        raise ValueError("Arrays must not be empty.")

    residuals = y_true - y_pred
    rss = float(np.sum(residuals**2))
    tss = float(np.sum((y_true - np.mean(y_true)) ** 2))
    n = len(y_true)

    rmse = float(np.sqrt(rss / n))
    mae = float(np.mean(np.abs(residuals)))
    # The mean of equal numbers can be off in the last digit, so a constant y_true
    # shows up as a sum of squares at rounding level rather than exactly zero.
    rounding = n * (10 * np.finfo(float).eps * np.max(np.abs(y_true))) ** 2
    if tss > rounding:
        r_squared = 1.0 - rss / tss
    else:
        r_squared = 1.0 if rss <= rounding else 0.0
    max_error = float(np.max(np.abs(residuals)))

    return {
        "rmse": rmse,
        "mae": mae,
        "r_squared": r_squared,
        "max_error": max_error,
        "rss": rss,
    }


def compare_methods(
    x_data: np.ndarray,
    y_data: np.ndarray,
    methods: Dict[str, Callable[[np.ndarray, np.ndarray], np.ndarray]],
) -> Dict[str, Dict[str, float]]:
    """Score each method by its error on the data it was fitted to.

    These are *training* metrics: a more flexible model can always match the
    training points at least as well, so ranking by them favours overfitting.
    Use :func:`cross_validate_methods` for a held-out comparison.

    ``methods`` maps a name to ``method(x_data, y_data)``, which returns its
    predictions at ``x_data``. The result maps each name to the dictionary of
    :func:`compute_metrics`. Raises ValueError for mismatched lengths, fewer
    than two points, or no methods.
    """
    x_data, y_data = np.asarray(x_data), np.asarray(y_data)
    if x_data.shape[0] != y_data.shape[0]:
        raise ValueError("X and Y vectors must have equal number of elements.")
    if x_data.shape[0] < 2:
        raise ValueError("At least 2 data points are required.")
    if len(methods) == 0:
        raise ValueError("At least one method must be provided.")

    results = {}
    for name, method in methods.items():
        y_pred = method(x_data, y_data)
        results[name] = compute_metrics(y_data, y_pred)

    return results


def rank_methods(
    results: Dict[str, Dict[str, float]],
    metric: str = "rmse",
) -> List[Tuple[str, float]]:
    """Sort ``(name, value)`` pairs best first for the chosen metric.

    Works on the output of either :func:`compare_methods` (training error)
    or :func:`cross_validate_methods` (held-out error). R^2 is best when large,
    every other metric when small. A method whose metric is NaN comes last.
    Raises ValueError for empty results or an unknown metric.
    """
    if len(results) == 0:
        raise ValueError("Results dictionary must not be empty.")
    if metric not in ("rmse", "mae", "r_squared", "max_error", "rss"):
        raise ValueError(f"Unknown metric: {metric}")

    items = [(name, metrics[metric]) for name, metrics in results.items()]

    # NaN compares false with everything and would scramble the order, so the
    # first part of the key puts it behind all numbers.
    sign = -1 if metric == "r_squared" else 1
    return sorted(items, key=lambda item: (np.isnan(item[1]), sign * item[1]))


def polynomial_fit_predict(
    degree: int,
) -> Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray]:
    """Return a ``fit_predict(x_train, y_train, x_eval)`` for a polynomial fit.

    Raises ValueError for a negative degree. The returned function raises it when
    the training part has fewer than ``degree + 1`` different x values.
    """
    if degree < 0:
        raise ValueError("Degree must be non-negative.")

    def fit_predict(
        x_train: np.ndarray, y_train: np.ndarray, x_eval: np.ndarray
    ) -> np.ndarray:
        if len(np.unique(x_train)) < degree + 1:
            raise ValueError(
                f"Degree {degree} needs at least {degree + 1} different x values "
                "to train on. Lower the degree, or use more folds or more data."
            )
        # Polynomial.fit maps x to [-1, 1] first, which keeps high degrees accurate.
        return np.polynomial.Polynomial.fit(x_train, y_train, degree)(x_eval)

    return fit_predict


def cross_validate_methods(
    x_data: np.ndarray,
    y_data: np.ndarray,
    methods: Dict[str, Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray]],
    n_folds: int = 5,
    seed: int = 0,
) -> Dict[str, Dict[str, float]]:
    """K-fold cross-validated metrics, based on held-out predictions only.

    Unlike :func:`compare_methods`, which scores each method on the very
    points it was fitted to (so a more flexible model always looks at least
    as good), every point here is predicted by a model that never saw it.

    ``methods`` maps a name to ``fit_predict(x_train, y_train, x_eval)``,
    which fits on the training part and returns predictions at ``x_eval``.
    The out-of-fold predictions of all folds are pooled and scored with
    :func:`compute_metrics`; the result has the same layout as
    :func:`compare_methods`, so it can be passed to :func:`rank_methods`.

    ``n_folds`` is clipped to the number of points (leave-one-out). Folds are
    a seeded random partition, identical for every method.

    Raises ValueError for mismatched lengths, fewer than three points, no
    methods, or ``n_folds < 2``.
    """
    x_data, y_data = np.asarray(x_data), np.asarray(y_data)
    if x_data.shape[0] != y_data.shape[0]:
        raise ValueError("X and Y vectors must have equal number of elements.")
    if x_data.shape[0] < 3:
        raise ValueError("At least 3 data points are required for cross-validation.")
    if len(methods) == 0:
        raise ValueError("At least one method must be provided.")
    if n_folds < 2:
        raise ValueError("n_folds must be at least 2.")

    n = x_data.shape[0]
    n_folds = min(n_folds, n)
    order = np.random.default_rng(seed).permutation(n)
    folds = np.array_split(order, n_folds)

    results = {}
    for name, fit_predict in methods.items():
        y_pred = np.empty(n, dtype=float)
        for held_out in folds:
            train = np.ones(n, dtype=bool)
            train[held_out] = False
            y_pred[held_out] = fit_predict(
                x_data[train], y_data[train], x_data[held_out]
            )
        results[name] = compute_metrics(y_data.astype(float), y_pred)

    return results
