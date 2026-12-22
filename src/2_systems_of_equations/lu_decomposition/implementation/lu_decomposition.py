# lu_decomposition.py
import numpy as np
from typing import Tuple


def lu_decomposition(A: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Factor a square matrix as P A = L U with partial pivoting.

    Args:
        A: Nonsingular matrix, shape (n, n). It is not modified.

    Returns:
        (P, L, U): permutation matrix, lower triangle with ones on its
        diagonal, and upper triangle. (SciPy's P is the transpose of this one.)

    Raises:
        ValueError: If A is not square or is singular to working precision.
    """
    A = np.asarray(A)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("Matrix A must be square.")
    n: int = A.shape[0]
    U: np.ndarray = A.astype(np.result_type(A, float))  # a copy
    L: np.ndarray = np.zeros_like(U)
    P: np.ndarray = np.eye(n)
    for i in range(n):
        pivot: int = np.argmax(np.abs(U[i:, i])) + i
        if pivot != i:
            U[[i, pivot]] = U[[pivot, i]]
            P[[i, pivot]] = P[[pivot, i]]
            L[[i, pivot], :i] = L[[pivot, i], :i]
        # The pivot is an entry of A minus these products. If it is no larger
        # than their rounding error, it may as well be zero. Unlike a comparison
        # with max|A|, this does not depend on the scaling of rows or columns.
        subtracted: float = np.abs(L[i, :i]) @ np.abs(U[:i, i])
        if np.abs(U[i, i]) <= 2 * n * np.finfo(float).eps * subtracted:
            raise ValueError("Matrix is singular or nearly singular.")
        L[i, i] = 1.0
        for j in range(i + 1, n):
            L[j, i] = U[j, i] / U[i, i]
            U[j, i] = 0.0
            U[j, i + 1 :] -= L[j, i] * U[i, i + 1 :]
    return P, L, U


def solve_lu(P: np.ndarray, L: np.ndarray, U: np.ndarray, b: np.ndarray) -> np.ndarray:
    """
    Solve A x = b from the factors P A = L U.

    Args:
        P, L, U: The factors returned by lu_decomposition.
        b: Right-hand side, shape (n,), or (n, k) for k systems at once.

    Returns:
        The solution x, with the shape of b.
    """
    Pb: np.ndarray = P @ np.asarray(b)
    n: int = L.shape[0]
    y: np.ndarray = np.zeros(Pb.shape, dtype=np.result_type(L, Pb, float))
    for i in range(n):  # forward substitution, L y = P b
        y[i] = Pb[i] - np.dot(L[i, :i], y[:i])
    x: np.ndarray = np.zeros_like(y)
    for i in range(n - 1, -1, -1):  # back substitution, U x = y
        x[i] = (y[i] - np.dot(U[i, i + 1 :], x[i + 1 :])) / U[i, i]
    return x
