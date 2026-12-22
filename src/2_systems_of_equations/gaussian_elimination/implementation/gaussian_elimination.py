# gaussian_elimination.py
import numpy as np


def gaussian_elimination(A: np.ndarray, b: np.ndarray) -> np.ndarray:
    """
    Solve A x = b by Gaussian elimination with partial pivoting.

    Args:
        A: Square matrix, shape (n, n). It is not modified.
        b: Right-hand side with n entries. It is not modified.

    Returns:
        The solution x, shape (n,).

    Raises:
        ValueError: If the shapes do not fit, or if no usable pivot is found
            in some column, which means that A is singular to working precision.
    """
    A, b = np.asarray(A), np.asarray(b)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("Matrix A must be square.")
    n: int = A.shape[0]
    if b.size != n:
        raise ValueError("Matrix A and vector b dimensions do not match.")
    dtype = np.result_type(A, b, float)  # at least double precision, or complex
    augmented: np.ndarray = np.column_stack((A, b.reshape(n))).astype(dtype)
    for i in range(n):
        pivot: int = np.argmax(np.abs(augmented[i:, i])) + i
        if pivot != i:
            augmented[[i, pivot]] = augmented[[pivot, i]]
        # The pivot is what remains of an entry of A after i subtractions. If it
        # is no larger than their rounding error, it may as well be zero. The
        # subtracted products are measured, not max|A|, so that rescaling an
        # equation or an unknown does not change the verdict.
        subtracted: float = np.abs(augmented[i, :i]) @ np.abs(augmented[:i, i])
        if np.abs(augmented[i, i]) <= 2 * n * np.finfo(float).eps * subtracted:
            raise ValueError("Matrix is singular or nearly singular.")
        augmented[i, i + 1 :] /= augmented[i, i]
        for j in range(i + 1, n):
            # Only the part right of the pivot column changes. Column i itself
            # would become zero; it is never read as part of the triangle again.
            augmented[j, i + 1 :] -= augmented[j, i] * augmented[i, i + 1 :]
    x: np.ndarray = np.zeros(n, dtype=dtype)
    for i in range(n - 1, -1, -1):
        x[i] = augmented[i, -1] - np.dot(augmented[i, i + 1 : n], x[i + 1 : n])
    return x


def solve_gaussian_elimination(A: np.ndarray, b: np.ndarray) -> np.ndarray:
    """
    Solve A x = b like gaussian_elimination and round the result for display.

    Eight decimals are kept, and correspondingly more if every unknown is
    smaller than one, so that small solutions are not rounded to zero.
    Arguments and errors are those of gaussian_elimination.
    """
    x = gaussian_elimination(A, b)
    largest = np.abs(x).max(initial=0.0)
    decimals = 8
    if 0 < largest < 1:
        decimals -= int(np.floor(np.log10(largest)))
    return np.round(x, decimals=decimals)
