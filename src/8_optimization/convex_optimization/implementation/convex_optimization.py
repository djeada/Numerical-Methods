# convex_optimization.py
import numpy as np
from typing import Callable, Optional, Tuple


def _project_feasible(
    y: np.ndarray,
    A_ub: Optional[np.ndarray],
    b_ub: Optional[np.ndarray],
    A_eq: Optional[np.ndarray],
    b_eq: Optional[np.ndarray],
    tol: float,
    max_sweeps: int = 5000,
) -> np.ndarray:
    """
    Euclidean projection of y onto {A_ub x <= b_ub, A_eq x = b_eq} using
    Dykstra's algorithm.

    Plain cyclic projections onto the individual sets only find *a* point
    of the intersection, not the nearest one, so the correction terms of
    Dykstra's method are required for an exact projection.

    The iterate can stand still for many sweeps while the corrections are
    still changing, so a sweep counts as converged only when neither moves.
    """
    sets = []
    if A_ub is not None and b_ub is not None:
        for a_i, b_i in zip(A_ub, b_ub):
            sets.append(("ub", a_i, b_i))
    if A_eq is not None and b_eq is not None:
        sets.append(("eq", A_eq, b_eq))

    x = y.copy()
    increments = [np.zeros_like(y) for _ in sets]

    for _ in range(max_sweeps):
        x_prev = x.copy()
        change = 0.0
        for k, (kind, a, b) in enumerate(sets):
            z = x + increments[k]
            if kind == "ub":
                violation = a @ z - b
                x = z - (violation / (a @ a)) * a if violation > 0 else z
            else:
                x = z - a.T @ np.linalg.solve(a @ a.T, a @ z - b)
            change = max(change, float(np.linalg.norm(z - x - increments[k])))
            increments[k] = z - x

        feasible = True
        if A_ub is not None and b_ub is not None:
            feasible = bool(np.all(A_ub @ x - b_ub <= tol))
        if feasible and A_eq is not None and b_eq is not None:
            feasible = bool(np.linalg.norm(A_eq @ x - b_eq) <= tol)
        if feasible and max(change, np.linalg.norm(x - x_prev)) < tol:
            break

    return x


def _normalize_constraints(
    A_ub: np.ndarray, b_ub: np.ndarray, A_eq: np.ndarray, b_eq: np.ndarray
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Rewrite the constraints with unit rows, so that a violation is a distance,
    and replace the equalities by an equivalent set with orthonormal rows, which
    drops redundant ones.

    Raises:
        ValueError: If the equalities contradict each other, or if a zero row
            demands 0 <= b with b negative.
    """
    norms = np.linalg.norm(A_ub, axis=1)
    if np.any(b_ub[norms == 0] < 0):
        raise ValueError("The constraints are infeasible: a zero row has b_ub < 0.")
    used = norms > 0
    A_ub, b_ub = A_ub[used] / norms[used, None], b_ub[used] / norms[used]

    if len(b_eq):
        norms = np.linalg.norm(A_eq, axis=1)
        norms[norms == 0] = 1.0
        A_eq, b_eq = A_eq / norms[:, None], b_eq / norms
        U, sizes, Vt = np.linalg.svd(A_eq, full_matrices=False)
        keep = sizes > 1e-10 * sizes.max()
        U, sizes, Vt = U[:, keep], sizes[keep], Vt[keep]
        coordinates = U.T @ b_eq
        if np.linalg.norm(U @ coordinates - b_eq) > 1e-9 * np.linalg.norm(b_eq):
            raise ValueError("The equality constraints contradict each other.")
        A_eq, b_eq = Vt, coordinates / sizes
    return A_ub, b_ub, A_eq, b_eq


def quadratic_programming(
    Q: np.ndarray,
    c: np.ndarray,
    A_ub: Optional[np.ndarray] = None,
    b_ub: Optional[np.ndarray] = None,
    A_eq: Optional[np.ndarray] = None,
    b_eq: Optional[np.ndarray] = None,
    x0: Optional[np.ndarray] = None,
    tol: float = 1e-8,
    max_iterations: int = 1000,
) -> np.ndarray:
    """
    Solve a convex quadratic programming problem using projected gradient descent.

    Each gradient step is followed by an exact Euclidean projection onto the
    feasible polyhedron (computed with Dykstra's algorithm).

    Minimizes:
        0.5 * x^T Q x + c^T x

    Subject to:
        A_ub @ x <= b_ub  (inequality constraints)
        A_eq @ x == b_eq  (equality constraints)

    Args:
        Q: Positive semidefinite matrix (n x n). Only its symmetric part
            matters, because x^T Q x = x^T Q^T x.
        c: Linear cost vector (n,).
        A_ub: Inequality constraint matrix (m x n), optional.
        b_ub: Inequality constraint vector (m,), optional.
        A_eq: Equality constraint matrix (p x n), optional.
        b_eq: Equality constraint vector (p,), optional.
        x0: Initial point (n,), optional; it need not be feasible. Defaults
            to zeros.
        tol: Convergence tolerance on the step length, relative to the size of
            the points visited.
        max_iterations: Maximum number of iterations.

    Returns:
        Optimal solution x*.

    Raises:
        ValueError: If Q is not positive semidefinite.
        ValueError: If a constraint matrix is given without its vector.
        ValueError: If the constraints are infeasible.
        ValueError: If Q is zero, i.e. the problem is a linear
            program; use a linear programming solver instead.
        ValueError: If the method does not converge, which also happens when
            the objective is unbounded below on the feasible set.
    """
    Q, c = np.asarray(Q, dtype=float), np.asarray(c, dtype=float)
    Q = 0.5 * (Q + Q.T)
    n = Q.shape[0]
    eigenvalues = np.linalg.eigvalsh(Q)
    if eigenvalues[0] < -1e-10 * np.abs(eigenvalues).max():
        raise ValueError("Q must be positive semidefinite for convex QP.")

    if (A_ub is None) != (b_ub is None) or (A_eq is None) != (b_eq is None):
        raise ValueError("A_ub/b_ub and A_eq/b_eq must be given in pairs.")
    if A_ub is None:
        A_ub, b_ub = np.zeros((0, n)), np.zeros(0)
    if A_eq is None:
        A_eq, b_eq = np.zeros((0, n)), np.zeros(0)
    A_ub, b_ub, A_eq, b_eq = _normalize_constraints(
        *(np.asarray(v, dtype=float) for v in (A_ub, b_ub, A_eq, b_eq))
    )
    constrained = len(b_ub) + len(b_eq) > 0

    x = np.zeros(n) if x0 is None else np.array(x0, dtype=float)

    # L = ||Q||_2 = lambda_max(Q) is the Lipschitz constant of the gradient,
    # so the step 1/L guarantees monotone decrease of projected gradient.
    L = float(np.max(eigenvalues))
    if L <= 0.0:
        raise ValueError(
            "Q is zero, so this is a linear program with no "
            "curvature to set a step size; use a linear programming solver."
        )
    alpha = 1.0 / L

    size = np.linalg.norm(x)  # largest point seen so far, the scale for tol

    for _ in range(max_iterations):
        x_new = x - alpha * (Q @ x + c)
        size = max(size, np.linalg.norm(x_new))
        if constrained:
            accuracy = tol * size
            x_new = _project_feasible(x_new, A_ub, b_ub, A_eq, b_eq, accuracy)
            violation = max(
                np.max(A_ub @ x_new - b_ub, initial=0.0),
                np.max(np.abs(A_eq @ x_new - b_eq), initial=0.0),
            )
            if violation > 10.0 * accuracy:
                raise ValueError(
                    "No feasible point was found: the constraints are infeasible, "
                    "or they meet at so sharp an angle that the projection is too "
                    f"slow. It still violates them by {violation:.3g}."
                )

        if np.linalg.norm(x_new - x) <= tol * size:
            return x_new
        x = x_new

    raise ValueError(
        "Quadratic programming did not converge within the maximum number of "
        "iterations. Increase max_iterations, or check that the objective is "
        "bounded below on the feasible set."
    )


def is_convex_function(
    f: Callable[[np.ndarray], float],
    domain_points: np.ndarray,
    num_tests: int = 100,
    tol: float = 1e-9,
) -> bool:
    """
    Search for a violation of convexity on random chords between sample points.

    For convexity, f(theta*x + (1-theta)*y) <= theta*f(x) + (1-theta)*f(y)
    for all x, y in the domain and theta in [0,1].

    The two answers differ in strength. False means that a violated chord was
    found, so f is not convex. True means only that none of the tested chords
    was violated; it is not a proof of convexity.

    Args:
        f: Function to test.
        domain_points: Array of points in the domain (k x n), at least two. The
            chords between them must lie in the domain of f.
        num_tests: Number of random chords to test. They are drawn with a fixed
            seed, so the answer is reproducible.
        tol: Violations up to tol times the larger of |f(x)| and |f(y)| are
            put down to rounding. Increase it if f itself is inexact.

    Returns:
        False if a violated chord was found, True otherwise.

    Raises:
        ValueError: If there are fewer than two points, or f returns NaN.
    """
    domain_points = np.asarray(domain_points, dtype=float)
    k = domain_points.shape[0]
    if k < 2:
        raise ValueError("At least two domain points are needed to form a chord.")
    rng = np.random.default_rng(42)
    for _ in range(num_tests):
        i, j = rng.choice(k, size=2, replace=False)
        x, y = domain_points[i], domain_points[j]
        theta = rng.uniform(0, 1)
        fx, fy = f(x), f(y)
        lhs = f(theta * x + (1 - theta) * y)
        rhs = theta * fx + (1 - theta) * fy
        if np.isnan(lhs) or np.isnan(rhs):
            raise ValueError("f returned NaN; keep domain_points inside its domain.")
        if lhs > rhs + tol * max(abs(fx), abs(fy)):
            return False
    return True
