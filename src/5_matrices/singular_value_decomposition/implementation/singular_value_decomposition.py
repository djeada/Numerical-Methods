import numpy as np
from typing import Tuple


def _truncate_small_singular_values(A: np.ndarray, S: np.ndarray) -> np.ndarray:
    """Set singular values that cannot be told apart from rounding errors to zero."""
    tol = max(A.shape) * np.finfo(S.dtype).eps * np.max(S, initial=0.0)
    return np.where(S > tol, S, 0.0)


def singular_value_decomposition(
    A: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Full singular value decomposition A = U S V^T.

    Args:
        A: Matrix of any shape (m, n), real or complex.

    Returns:
        (U, S, Vt) of shapes (m, m), (m, n) and (n, n). S is a matrix with the
        singular values on its diagonal in descending order; those below
        max(m, n) * eps * (largest one) are set to zero. The right singular
        vectors are the rows of Vt.
    """
    A = np.asarray(A)
    U, S, Vt = np.linalg.svd(A, full_matrices=True)
    S = _truncate_small_singular_values(A, S)
    S_matrix = np.zeros((U.shape[0], Vt.shape[0]))
    np.fill_diagonal(S_matrix, S)
    return U, S_matrix, Vt


def singular_value_decomposition_reduced(
    A: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Reduced singular value decomposition A = U S V^T, without the parts of U and
    V^T that S multiplies by zero.

    Args:
        A: Matrix of any shape (m, n), real or complex.

    Returns:
        (U, S, Vt) of shapes (m, k), (k, k) and (k, n) with k = min(m, n), and
        with small singular values set to zero as in the full version.
    """
    A = np.asarray(A)
    U, S, Vt = np.linalg.svd(A, full_matrices=False)
    S = _truncate_small_singular_values(A, S)
    S_matrix = np.diag(S)  # Compact diagonal matrix
    return U, S_matrix, Vt
