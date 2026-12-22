import numpy as np


def linear_interpolation(x_data: np.ndarray, y_data: np.ndarray, point: float) -> float:
    """Evaluate the piecewise linear interpolant of a table at *point*.

    Parameters
    ----------
    x_data : 1-D array of strictly increasing x-coordinates (at least 2).
    y_data : 1-D array of corresponding y-values.
    point  : the query, inside [x_data[0], x_data[-1]].

    Returns
    -------
    float: the value at *point* of the chord between the two neighbouring nodes.

    Raises
    ------
    ValueError
        If the lengths differ, there are fewer than two points, x_data is not
        strictly increasing, or the query lies outside the table.
    """
    x_data, y_data = np.asarray(x_data), np.asarray(y_data)
    if x_data.shape[0] != y_data.shape[0]:
        raise ValueError("X and Y vectors must have equal number of elements.")
    if x_data.shape[0] < 2:
        raise ValueError("X and Y vectors must contain at least 2 elements.")

    # Differences of small integer types such as uint8 wrap around, so widen them.
    # 64-bit integers stay integers: time stamps in nanoseconds keep all digits.
    x_data = x_data.astype(np.result_type(x_data.dtype, np.int64))
    y_data = y_data.astype(np.result_type(y_data.dtype, float))
    if not np.all(np.diff(x_data) > 0):
        raise ValueError("X data must be strictly increasing.")

    if point == x_data[0]:
        return y_data[0]
    if point == x_data[-1]:
        return y_data[-1]

    idx = np.searchsorted(x_data, point) - 1
    if idx < 0 or idx >= len(x_data) - 1:
        raise ValueError("Point is outside the interpolation range.")

    x1, x2 = x_data[idx], x_data[idx + 1]
    y1, y2 = y_data[idx], y_data[idx + 1]
    return y1 + (y2 - y1) * (point - x1) / (x2 - x1)
