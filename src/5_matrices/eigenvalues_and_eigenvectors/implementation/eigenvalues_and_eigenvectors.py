import numpy as np
from scipy.linalg import hessenberg
from typing import List, Tuple


def characteristic_polynomial(matrix: np.ndarray) -> np.ndarray:
    """
    Coefficients of det(lambda*I - A), highest power first; the first one is 1.

    A is first brought to Hessenberg form H (zeros below the first subdiagonal) by
    a change of coordinates, which does not change the determinant. Let p_k be the
    polynomial of the leading k x k block of H. Expanding its determinant along
    the last column gives

        p_k = (lambda - h_kk) p_(k-1) - sum_(i<k) h_ik * s_i * p_(i-1),

    where s_i is the product of the subdiagonal entries in rows i+1 to k.
    """
    H = hessenberg(np.asarray(matrix))
    n = H.shape[0]
    p = [np.ones(1)]
    for k in range(n):
        new = np.append(p[k], 0) - H[k, k] * np.append(0, p[k])
        s = 1.0
        for i in range(k - 1, -1, -1):
            s = s * H[i + 1, i]
            new[k + 1 - i :] -= H[i, k] * s * p[i]
        p.append(new)
    return p[n]


def find_eigenvalues(matrix: np.ndarray) -> np.ndarray:
    """
    Compute eigenvalues as the roots of the characteristic polynomial.

    This is the textbook definition at work, not a method for serious use: the
    roots of a polynomial are very sensitive to its coefficients, and beyond about
    15 rows the result can be useless. Compare numpy.linalg.eigvals.

    Args:
        matrix: Square matrix, real or complex.

    Returns:
        The n eigenvalues in no particular order, complex if necessary.

    Raises:
        ValueError: If the matrix is not square.
    """
    matrix = np.asarray(matrix)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise ValueError("Matrix must be square.")
    # The coefficients contain products of up to n entries. Scaling the entries to
    # at most one keeps them from overflowing or vanishing. A power of two does
    # this without rounding errors.
    largest = np.abs(matrix).max(initial=0.0)
    size = 2.0 ** np.ceil(np.log2(largest)) if largest > 0 else 1.0
    return size * np.roots(characteristic_polynomial(matrix / size))


def _cluster_eigenvalues(
    eigenvalues: np.ndarray, scale: float
) -> List[Tuple[List[int], float]]:
    """
    Group computed eigenvalues into clusters of numerically repeated roots.

    A root of multiplicity m is only recovered by np.roots to about
    eps**(1/m) * scale, so m eigenvalues are declared one m-fold eigenvalue when
    they all lie within (a safety factor times) that accuracy of each other.
    Returns a list of (index_list, radius) pairs; radius is also the accuracy
    to which A - mu*I should be treated as rank deficient for that cluster.
    """
    eps = np.finfo(float).eps
    remaining = list(range(len(eigenvalues)))
    clusters = []
    while remaining:
        seed = eigenvalues[remaining[0]]
        for m in range(len(remaining), 0, -1):
            radius = 10 * scale * eps ** (1.0 / m)
            members = [i for i in remaining if abs(eigenvalues[i] - seed) <= radius]
            if len(members) >= m:
                break
        clusters.append((members, radius))
        remaining = [i for i in remaining if i not in members]
    return clusters


def find_eigenvectors(matrix: np.ndarray) -> np.ndarray:
    """
    Compute unit-norm eigenvectors; column i belongs to find_eigenvalues(matrix)[i].

    Numerically repeated eigenvalues are clustered, and the null space of
    (A - mu*I) is computed once per cluster by SVD with a scale-aware rank
    tolerance. Its orthonormal basis is spread over the cluster's columns, so a
    diagonalizable repeated eigenvalue gets a full set of independent
    eigenvectors. For a defective eigenvalue (fewer eigenvectors than the
    algebraic multiplicity) the basis vectors are reused cyclically, so the
    returned matrix is singular.

    Args:
        matrix: Square matrix, real or complex.

    Returns:
        Matrix of shape (n, n) with one eigenvector per column.

    Raises:
        ValueError: If the matrix is not square.
    """
    matrix = np.asarray(matrix)
    eigenvalues = find_eigenvalues(matrix)
    n = matrix.shape[0]
    A = np.asarray(matrix, dtype=complex if np.iscomplexobj(matrix) else float)
    scale = np.linalg.norm(A, 2) if n else 0.0
    eigenvectors = np.zeros((n, n), dtype=complex)

    for members, radius in _cluster_eigenvalues(eigenvalues, scale):
        mu = np.mean(eigenvalues[members])
        if abs(mu.imag) <= radius:  # real eigenvalue: stay in real arithmetic
            mu = mu.real
        _, s, vh = np.linalg.svd(A - mu * np.eye(n))
        tol = max(radius, n * np.finfo(float).eps * scale)
        # Right singular vectors of (numerically) zero singular values span the
        # null space; there is always at least one, and at most len(members).
        nullity = int(np.clip(np.sum(s <= tol), 1, len(members)))
        basis = vh[n - nullity :].conj()
        for k, col in enumerate(members):
            eigenvectors[:, col] = basis[k % nullity]

    if not np.any(eigenvectors.imag):
        return eigenvectors.real
    return eigenvectors
