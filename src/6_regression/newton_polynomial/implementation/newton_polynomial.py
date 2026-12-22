# newton_polynomial.py
import numpy as np


def newton_polynomial(x_data: np.ndarray, y_data: np.ndarray, point: float) -> float:
    """Evaluate the interpolating polynomial at *point* in Newton's form.

        p(x) = a_0 + a_1 (x - x_0) + a_2 (x - x_0)(x - x_1) + ...

    where a_k is the divided difference f[x_0, ..., x_k].

    Parameters
    ----------
    x_data : 1-D array of at least two distinct x-coordinates, in any order.
    y_data : 1-D array of corresponding y-values.
    point  : the query. Queries outside the data are extrapolated.

    Returns
    -------
    float: p(point).

    Raises
    ------
    ValueError
        If the lengths differ, there are fewer than two points, or an
        x-coordinate is repeated.
    """
    x_data, y_data = np.asarray(x_data), np.asarray(y_data)
    if x_data.shape[0] != y_data.shape[0]:
        raise ValueError("X and Y vectors must have equal number of elements.")
    if x_data.shape[0] < 2:
        raise ValueError("X and Y vectors must contain at least two elements.")
    if len(np.unique(x_data)) != x_data.shape[0]:
        raise ValueError("X data must contain unique values.")

    # Differences of small integer types such as uint8 wrap around, so widen them.
    x_data = x_data.astype(np.result_type(x_data.dtype, np.int64))

    n = x_data.shape[0]
    # A floating-point copy: integers would truncate, and the input stays untouched.
    divided_diff = y_data.astype(np.result_type(y_data.dtype, float))

    for j in range(1, n):
        divided_diff[j:n] = (divided_diff[j:n] - divided_diff[j - 1 : n - 1]) / (
            x_data[j:n] - x_data[0 : n - j]
        )

    result = divided_diff[0]
    product = 1.0
    for i in range(1, n):
        product *= point - x_data[i - 1]
        result += divided_diff[i] * product

    return result
