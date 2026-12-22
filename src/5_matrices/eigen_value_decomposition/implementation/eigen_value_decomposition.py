# eigen_value_decomposition.py
import numpy as np
from typing import Tuple


def eigen_decomposition_full(
    A: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Factor a diagonalizable matrix as A = P D P^-1.

    Args:
        A: Square matrix, real or complex.

    Returns:
        (P, D, P_inv): unit eigenvectors as columns, the diagonal matrix of
        eigenvalues, and the inverse of P. Real input gives complex factors if
        some eigenvalues are complex.

    Raises:
        ValueError: If A is not square, or if its eigenvectors are so nearly
            dependent that A cannot be told apart from a defective matrix.
    """
    A = np.asarray(A)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("Matrix must be square.")
    eigenvalues, P = np.linalg.eig(A)
    if np.isrealobj(A) and not np.any(eigenvalues.imag):
        # Newer NumPy versions return complex arrays even if nothing is complex.
        eigenvalues, P = eigenvalues.real, P.real
    # Rounding errors of size eps split an m-fold eigenvalue of a defective matrix
    # by about eps^(1/m), and the computed eigenvectors then have a condition
    # number near eps^(-(m-1)/m). That is smallest for m = 2: eps^(-1/2), or 7e7.
    # The factor 0.1 leaves room for rounding errors of a few eps.
    if np.linalg.cond(P) > 0.1 / np.sqrt(np.finfo(float).eps):
        raise ValueError(
            "Matrix is defective, or too close to defective: its eigenvectors are "
            "linearly dependent to working precision, so A = P D P^-1 cannot be "
            "computed. Use the Schur form (scipy.linalg.schur) instead."
        )
    return P, np.diag(eigenvalues), np.linalg.inv(P)


def eigen_decomposition_real_full(
    A: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Factor a symmetric matrix as A = P D P^T with orthonormal eigenvectors.

    Args:
        A: Real symmetric (or complex Hermitian) matrix.

    Returns:
        (P, D, P_inv) as in eigen_decomposition_full. The eigenvalues are real
        and ascending, and P_inv is the (conjugate) transpose of P.

    Raises:
        ValueError: If A is not square or not symmetric. Differences between
            mirrored entries up to 1e-6 of the largest entry are tolerated.
    """
    A = np.asarray(A)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("Matrix must be square.")
    if np.any(np.abs(A - A.conj().T) > 1e-6 * np.abs(A).max(initial=0.0)):
        raise ValueError("Matrix is not symmetric.")
    eigenvalues, P = np.linalg.eigh(A)
    return P, np.diag(eigenvalues), P.conj().T
