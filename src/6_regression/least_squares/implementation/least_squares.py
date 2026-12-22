import numpy as np

# Rounding errors in A^T A are magnified by up to its condition number. At 1e12
# about four of the sixteen digits of a double survive; beyond it we refuse.
MAX_CONDITION = 1e12


def least_squares(A: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Solve min ||A x - b||_2 through the normal equations A^T A x = A^T b.

    The normal equations are used to keep the implementation educational. They
    square the condition number of A, so columns that are nearly dependent are
    rejected although a QR or SVD method could still handle them.

    Parameters
    ----------
    A : array of shape (m, n) with m >= n >= 1 and independent columns. Rows
        that are entirely zero are allowed: they add nothing to A^T A or A^T b.
    b : array of shape (m,), or (m, k) for k right-hand sides at once.

    Returns
    -------
    Array of shape (n,) or (n, k) with the minimizing coefficients.

    Raises
    ------
    ValueError
        If the shapes do not fit, an entry is not finite, or the columns of A
        are dependent or too nearly dependent for the normal equations.
    """
    A, b = np.asarray(A), np.asarray(b)
    if A.ndim != 2 or not A.shape[0] >= A.shape[1] >= 1:
        raise ValueError("Matrix A must have at least as many rows as columns.")
    if A.shape[0] != b.shape[0]:
        raise ValueError("The number of rows in A must match the size of vector b.")
    A = A.astype(np.result_type(A.dtype, float))
    b = b.astype(np.result_type(b.dtype, float))
    if not (np.all(np.isfinite(A)) and np.all(np.isfinite(b))):
        raise ValueError("A and b must contain only finite values.")

    # Scale every column to size one, so that the units of the columns (metres or
    # kilometres) do not influence the test below. The scaling is undone at the end.
    scale = np.max(np.abs(A), axis=0)
    scale[scale == 0] = 1  # a zero column stays zero and fails the test
    A = A / scale

    At = A.conj().T  # the plain transpose for real data
    AtA = At @ A
    Atb = At @ b
    if not np.linalg.cond(AtA) <= MAX_CONDITION:
        raise ValueError(
            "The columns of A are linearly dependent, or too nearly so for the "
            "normal equations. Remove redundant columns, centre the variables, "
            "or use a QR or SVD solver such as numpy.linalg.lstsq."
        )
    x = np.linalg.solve(AtA, Atb)
    return (x.T / scale).T
