import numpy as np


def solve_linear_system(A: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Solve the square system A x = b by Gaussian elimination with row pivoting.

    A has shape (n, n) and b has shape (n,). Returns x with shape (n,). Raises
    ValueError if a pivot is lost in rounding error, which means that A is
    singular or nearly singular.
    """
    A, b = np.asarray(A), np.asarray(b)
    n = A.shape[0]
    # hstack copies, so the caller's arrays are not modified.
    augmented = np.hstack((A, b.reshape(-1, 1)))
    augmented = augmented.astype(np.result_type(augmented.dtype, float))
    # Judge each pivot against its original column: the units of A do not matter.
    smallest_pivot = 1e-12 * np.max(np.abs(A), axis=0)
    for i in range(n):
        pivot = np.argmax(np.abs(augmented[i:, i])) + i
        if np.abs(augmented[pivot, i]) <= smallest_pivot[i]:
            raise ValueError("Matrix is singular or nearly singular.")
        if pivot != i:
            augmented[[i, pivot]] = augmented[[pivot, i]]
        augmented[i] = augmented[i] / augmented[i, i]
        for j in range(i + 1, n):
            augmented[j] -= augmented[j, i] * augmented[i]
    x = np.zeros(n, dtype=augmented.dtype)
    for i in range(n - 1, -1, -1):
        x[i] = augmented[i, -1] - np.dot(augmented[i, i + 1 : n], x[i + 1 : n])
    return x


def polynomial_regression(
    x_data: np.ndarray, y_data: np.ndarray, degree: int
) -> np.ndarray:
    """Fit a polynomial of the given degree by least squares.

    Forms the normal equations for the columns 1, x, x^2, ... and solves them.

    Parameters
    ----------
    x_data : 1-D array of x-coordinates; repeated values are allowed.
    y_data : 1-D array of corresponding y-values.
    degree : non-negative degree; it needs at least degree + 1 different x-values.

    Returns
    -------
    Array of degree + 1 coefficients, constant term first.

    Raises
    ------
    ValueError
        If the lengths differ, a value is not finite, the degree is negative or
        too high for the number of points, or the powers of x are too nearly
        dependent to be told apart.
    """
    x_data, y_data = np.asarray(x_data), np.asarray(y_data)
    if x_data.shape[0] != y_data.shape[0]:
        raise ValueError("X and Y vectors must have equal number of elements.")
    if x_data.shape[0] < degree + 1:
        raise ValueError("Number of data points must be at least degree + 1.")
    if degree < 0:
        raise ValueError("Degree must be non-negative.")
    if not (np.all(np.isfinite(x_data)) and np.all(np.isfinite(y_data))):
        raise ValueError("X and Y vectors must contain only finite values.")
    if len(np.unique(x_data)) < degree + 1:
        raise ValueError(
            f"Degree {degree} needs at least {degree + 1} different x values."
        )
    # Use floating point so integer inputs cannot overflow when raised to powers.
    x_data = x_data.astype(float)
    V = np.vander(x_data, N=degree + 1, increasing=True)
    # Scale columns to unit norm so the singularity test in solve_linear_system
    # does not depend on the magnitude of x (powers of x vary enormously).
    col_norms = np.linalg.norm(V, axis=0)
    V = V / col_norms
    AtA = V.T @ V
    AtY = V.T @ y_data
    try:
        return solve_linear_system(AtA, AtY) / col_norms
    except ValueError as exc:
        raise ValueError(
            f"The powers of x up to degree {degree} are too nearly dependent on "
            "these data. Shift and scale x to [-1, 1], lower the degree, or use "
            "numpy.polynomial.Polynomial.fit, which rescales x itself."
        ) from exc
