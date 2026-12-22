import numpy as np
from scipy.linalg import hessenberg
from typing import Callable, List, Optional, Tuple


def qr_decomposition(A: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Factor A = Q R with orthonormal columns in Q and an upper triangular R."""
    return np.linalg.qr(A)


def _eigenvalues_2x2(block: np.ndarray) -> List[complex]:
    """Eigenvalues of [[a, b], [c, d]], from the quadratic equation for lambda - d."""
    (a, b), (c, d) = block
    p = (a - d) / 2
    discriminant = p * p + b * c
    if discriminant < 0:
        root = 1j * np.sqrt(-discriminant)
        return [d + p + root, d + p - root]
    # The two solutions multiply to -b*c. Computing the larger one without
    # cancellation and dividing keeps the smaller one accurate as well.
    z = p + np.copysign(np.sqrt(discriminant), p)
    return [d + z, d - b * c / z] if z != 0 else [d, d]


def _wilkinson_shift(block: np.ndarray) -> Optional[float]:
    """
    Wilkinson shift: the eigenvalue of the trailing 2x2 block closest to its
    bottom-right entry. Returns None if that block has a complex conjugate pair,
    in which case no real shift exists and a double shift step is used instead.
    """
    corner = block[-1, -1]
    mu1, mu2 = _eigenvalues_2x2(block)
    if np.iscomplexobj(mu1):
        return None
    return float(mu1 if abs(mu1 - corner) <= abs(mu2 - corner) else mu2)


def _qr_step(A_k: np.ndarray, shift: float = 0.0) -> np.ndarray:
    """One QR step: A - shift*I = Q R, then A <- R Q + shift*I."""
    I = np.eye(A_k.shape[0])
    Q, R = qr_decomposition(A_k - shift * I)
    return R @ Q + shift * I


def _shifted_qr_step(A_k: np.ndarray) -> np.ndarray:
    """
    One shifted QR step on a real matrix, with the Wilkinson shift if it is real.
    If the trailing 2x2 block has complex eigenvalues mu, conj(mu), both are used
    at once (Francis double shift):
    Q R = (A - mu I)(A - conj(mu) I) = A^2 - trace*A + det*I stays real, and
    A <- Q^T A Q.
    """
    block = A_k[-2:, -2:]
    shift = _wilkinson_shift(block)
    if shift is not None:
        return _qr_step(A_k, shift)
    I = np.eye(A_k.shape[0])
    M = A_k @ A_k - np.trace(block) * A_k + np.linalg.det(block) * I
    Q, _ = qr_decomposition(M)
    return Q.T @ A_k @ Q


def _iterate_and_deflate(
    A: np.ndarray,
    tol: float,
    max_iterations: int,
    step: Callable[[np.ndarray, int], np.ndarray],
    failure: str,
) -> np.ndarray:
    """
    Apply `step` until the last one or two rows decouple, record their
    eigenvalues, remove them, and continue with the smaller matrix. `step` also
    receives the number of steps taken since the last removal.
    """
    A = np.asarray(A)
    if A.ndim != 2 or A.shape[0] != A.shape[1] or np.iscomplexobj(A):
        raise ValueError("Matrix must be real and square.")
    A_k = hessenberg(A).astype(float)
    # Entries of this size are rounding errors of the similarity transformations.
    noise = A.shape[0] * np.finfo(float).eps * np.linalg.norm(A_k)

    def negligible(k: int) -> bool:
        """Is the subdiagonal entry in row k small beside its diagonal neighbours?"""
        neighbours = abs(A_k[k, k]) + abs(A_k[k - 1, k - 1])
        return abs(A_k[k, k - 1]) <= max(tol * neighbours, noise)

    eigenvalues: List[complex] = []
    steps = since_removal = 0
    while A_k.shape[0] > 2:
        if negligible(-1):
            eigenvalues.append(A_k[-1, -1])
            A_k, since_removal = A_k[:-1, :-1], 0
        elif negligible(-2):
            # A trailing 2x2 block has decoupled (e.g. a complex conjugate pair)
            eigenvalues.extend(_eigenvalues_2x2(A_k[-2:, -2:]))
            A_k, since_removal = A_k[:-2, :-2], 0
        elif steps == max_iterations:
            raise ValueError(failure)
        else:
            A_k = step(A_k, since_removal)
            steps, since_removal = steps + 1, since_removal + 1
    # What remains is small enough to solve directly.
    eigenvalues.extend(_eigenvalues_2x2(A_k) if len(A_k) == 2 else np.diag(A_k))
    return np.sort(eigenvalues)


def qr_algorithm(
    A: np.ndarray, tol: float = 1e-8, max_iterations: int = 2000
) -> np.ndarray:
    """
    All eigenvalues of a real matrix by QR iteration without shifts.

    Args:
        A: Real square matrix. It is not modified.
        tol: A subdiagonal entry counts as zero when it is at most tol times the
            sum of the two diagonal entries beside it (in magnitude).
        max_iterations: Maximum total number of QR steps.

    Returns:
        The sorted eigenvalues, a complex array if any of them is complex.

    Raises:
        ValueError: If A is not real and square, or if max_iterations steps are
            not enough. Without shifts this is unavoidable when three or more
            eigenvalues have the same magnitude.
    """
    return _iterate_and_deflate(
        A,
        tol,
        max_iterations,
        lambda A_k, _: _qr_step(A_k),
        "QR algorithm did not converge within the maximum number of iterations. "
        "Eigenvalues of (nearly) equal magnitude separate slowly or not at all "
        "without shifts; use qr_algorithm_with_shifts.",
    )


def qr_algorithm_with_shifts(
    A: np.ndarray, tol: float = 1e-8, max_iterations: int = 2000
) -> np.ndarray:
    """
    All eigenvalues of a real matrix by QR iteration with Wilkinson shifts, and
    double shifts for complex pairs.

    Arguments, return value and errors are those of qr_algorithm, but a few steps
    per eigenvalue are normally enough.
    """

    def step(A_k: np.ndarray, since_removal: int) -> np.ndarray:
        # Some matrices, such as cyclic permutations, are mapped to themselves by
        # the usual shift. After every ten steps without success, try an arbitrary
        # shift of the right size to break the symmetry.
        if since_removal % 10 == 9:
            return _qr_step(A_k, A_k[-1, -1] + 0.75 * abs(A_k[-1, -2]))
        return _shifted_qr_step(A_k)

    return _iterate_and_deflate(
        A,
        tol,
        max_iterations,
        step,
        "QR algorithm with shifts did not converge within the maximum number of "
        "iterations. Increase max_iterations.",
    )
