import numpy as np


def inverse_matrix(A: np.ndarray) -> np.ndarray:
    """
    Invert a square matrix by Gauss-Jordan elimination with partial pivoting.

    Args:
        A: Nonsingular matrix, shape (n, n). It is not modified.

    Returns:
        The inverse, shape (n, n).

    Raises:
        ValueError: If A is not square or is singular to working precision.
    """
    A = np.asarray(A)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("Matrix A must be square.")
    n: int = A.shape[0]
    AI: np.ndarray = np.hstack((A, np.eye(n)))
    order: np.ndarray = np.arange(n)  # order[i] = row of A that now stands in row i
    for i in range(n):
        max_row: int = np.argmax(np.abs(AI[i:, i])) + i
        # Swap what has been computed so far, but leave the untouched part of the
        # identity alone. The right half then becomes the inverse of the
        # reordered matrix, and its nonzero columns fill up from the left.
        AI[[i, max_row], : n + i] = AI[[max_row, i], : n + i]
        order[[i, max_row]] = order[[max_row, i]]
        # The pivot is an entry of A minus these products. If it is no larger
        # than their rounding error, it may as well be zero.
        subtracted: float = np.abs(A[order[i], :i]) @ np.abs(AI[:i, i])
        if np.abs(AI[i, i]) <= 2 * n * np.finfo(float).eps * subtracted:
            raise ValueError("Matrix is singular and cannot be inverted.")
        # Columns left of the pivot are finished and columns beyond n + i are
        # still zero in row i, so only a sliding window of n columns changes.
        window = slice(i + 1, n + i + 1)
        AI[i, window] /= AI[i, i]
        for j in range(n):
            if j != i:
                AI[j, window] -= AI[j, i] * AI[i, window]
    inverse: np.ndarray = np.empty_like(AI[:, n:])
    inverse[:, order] = AI[:, n:]  # undo the row swaps: inv(A) = inv(P A) P
    return inverse


def solve_inverse_matrix(A: np.ndarray, b: np.ndarray) -> np.ndarray:
    """
    Solve A x = b as x = inverse(A) b, for comparison with better solvers.

    Costs about three times as much as elimination and leaves a larger residual
    when A is ill-conditioned. Raises ValueError under the same conditions as
    inverse_matrix.
    """
    A_inv: np.ndarray = inverse_matrix(A)
    return A_inv @ b
