# constrained_optimization.py
import numpy as np
from typing import Callable, Optional, Tuple, List


def _pivot(tableau: np.ndarray, basis: List[int], row: int, col: int) -> None:
    """Gauss-Jordan pivot of the tableau on (row, col), updating the basis."""
    tableau[row] /= tableau[row, col]
    for i in range(tableau.shape[0]):
        if i != row:
            tableau[i] -= tableau[i, col] * tableau[row]
    basis[row] = col


def _simplex_iterations(
    tableau: np.ndarray,
    basis: List[int],
    unit: np.ndarray,
    cost_size: float,
    tol: float,
    max_iterations: int,
) -> bool:
    """
    Run primal simplex pivots on a tableau whose last row holds the reduced
    costs (already priced out against the basis) and whose last column holds
    the right-hand side.

    ``unit[j]`` is the natural size of variable j: 1 for the unknowns, and the
    size of its row for a slack or artificial. Comparing entries in these
    units makes every decision independent of how the data are scaled.

    Dantzig's rule is used, falling back to Bland's rule after a run of
    degenerate pivots to prevent cycling.

    Returns:
        True if an optimal basis was reached, False if the problem is
        unbounded in an improving direction.

    Raises:
        ValueError: If max_iterations pivots are not enough.
    """
    degenerate_run = 0

    for _ in range(max_iterations):
        reduced_costs = tableau[-1, :-1]
        improving = np.flatnonzero(reduced_costs * unit < -tol * cost_size)
        if improving.size == 0:
            return True
        if degenerate_run >= 10:
            pivot_col = int(improving[0])
        else:
            pivot_col = int(improving[np.argmin(reduced_costs[improving])])

        column = tableau[:-1, pivot_col]
        rows = np.flatnonzero(column * unit[pivot_col] > tol * unit[basis])
        if rows.size == 0:
            return False

        ratios = tableau[rows, -1] / column[rows]
        best = ratios.min()
        ties = rows[ratios <= best + tol * abs(best)]
        pivot_row = int(min(ties, key=lambda r: basis[r]))

        before = tableau[-1, -1]
        _pivot(tableau, basis, pivot_row, pivot_col)
        progress = abs(tableau[-1, -1] - before) > 1e-12 * abs(before)
        degenerate_run = 0 if progress else degenerate_run + 1

    raise ValueError(
        "Simplex method did not converge within the maximum number of "
        "iterations; increase max_iterations."
    )


def linear_programming(
    c: np.ndarray,
    A_ub: Optional[np.ndarray] = None,
    b_ub: Optional[np.ndarray] = None,
    tol: float = 1e-10,
    max_iterations: int = 1000,
    A_eq: Optional[np.ndarray] = None,
    b_eq: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, float]:
    """
    Solve a linear programming problem using the two-phase simplex method.

    Minimizes:
        c^T x

    Subject to:
        A_ub @ x <= b_ub
        A_eq @ x == b_eq
        x >= 0

    Constraints of the form a^T x >= b are supplied as -a^T x <= -b. Rows
    with a negative right-hand side are handled by Phase I, which minimizes
    the sum of artificial variables to find a basic feasible solution (or
    proves that none exists).

    Args:
        c: Cost vector (n,).
        A_ub: Inequality constraint matrix (m x n), optional.
        b_ub: Inequality constraint vector (m,), optional. May be negative.
        tol: Relative tolerance for optimality and pivot checks.
        max_iterations: Maximum number of simplex pivots per phase.
        A_eq: Equality constraint matrix (p x n), optional.
        b_eq: Equality constraint vector (p,), optional.

    Returns:
        Tuple of (optimal_x, optimal_value).

    Raises:
        ValueError: If the data have inconsistent shapes or are not finite.
        ValueError: If the problem is infeasible.
        ValueError: If the problem is unbounded.
        ValueError: If the method does not converge.
    """
    c = np.asarray(c, dtype=float)
    n = len(c)

    if (A_ub is None) != (b_ub is None) or (A_eq is None) != (b_eq is None):
        raise ValueError("A_ub/b_ub and A_eq/b_eq must be given in pairs.")
    A_ub = (
        np.zeros((0, n))
        if A_ub is None
        else np.atleast_2d(np.asarray(A_ub, dtype=float))
    )
    b_ub = np.zeros(0) if b_ub is None else np.asarray(b_ub, dtype=float)
    A_eq = (
        np.zeros((0, n))
        if A_eq is None
        else np.atleast_2d(np.asarray(A_eq, dtype=float))
    )
    b_eq = np.zeros(0) if b_eq is None else np.asarray(b_eq, dtype=float)
    if A_ub.shape != (len(b_ub), n) or A_eq.shape != (len(b_eq), n):
        raise ValueError("Constraint matrices and vectors have inconsistent shapes.")
    if not all(np.all(np.isfinite(v)) for v in (c, A_ub, b_ub, A_eq, b_eq)):
        raise ValueError(
            "The data must be finite; leave out a constraint instead of "
            "giving it an infinite bound."
        )

    m_ub, m_eq = len(b_ub), len(b_eq)
    m = m_ub + m_eq

    # Standard form  [A_ub I; A_eq 0] [x; s] = [b_ub; b_eq],  x, s >= 0
    A = np.zeros((m, n + m_ub))
    A[:m_ub, :n] = A_ub
    A[:m_ub, n:] = np.eye(m_ub)
    A[m_ub:, :n] = A_eq
    b = np.concatenate([b_ub, b_eq])

    # Make every right-hand side non-negative
    negative = b < 0
    A[negative] *= -1.0
    b = np.where(negative, -b, b)

    # Rows whose slack column is +1 can start with that slack in the basis;
    # all other rows (flipped inequalities, equalities) need an artificial.
    n_struct = n + m_ub
    basis: List[int] = [-1] * m
    for i in range(m_ub):
        if not negative[i]:
            basis[i] = n + i
    artificial_rows = [i for i in range(m) if basis[i] < 0]
    n_art = len(artificial_rows)

    # Tableau columns: structural (x, s), artificials, rhs. Last row: costs.
    tableau = np.zeros((m + 1, n_struct + n_art + 1))
    tableau[:m, :n_struct] = A
    tableau[:m, -1] = b
    for k, i in enumerate(artificial_rows):
        tableau[i, n_struct + k] = 1.0
        basis[i] = n_struct + k

    row_size = np.max(np.abs(A[:, :n]), axis=1, initial=0.0)
    row_size[row_size == 0.0] = 1.0
    unit = np.concatenate([np.ones(n), row_size[:m_ub], row_size[artificial_rows]])

    def price_out(cost: np.ndarray) -> None:
        tableau[-1, :] = 0.0
        tableau[-1, : len(cost)] = cost
        for i, b_idx in enumerate(basis):
            if tableau[-1, b_idx] != 0.0:
                tableau[-1] -= tableau[-1, b_idx] * tableau[i]

    if n_art:
        # Phase I: minimize the sum of artificial variables, each measured in
        # the units of its own row
        cost1 = np.zeros(n_struct + n_art)
        cost1[n_struct:] = 1.0 / unit[n_struct:]
        price_out(cost1)
        _simplex_iterations(tableau, basis, unit, 1.0, tol, max_iterations)

        # An artificial left above rounding level means a violated constraint
        values = np.zeros(n_struct + n_art)
        values[basis] = tableau[:m, -1]
        x_max = np.max(np.abs(values[:n]), initial=0.0)
        rounding = 1e-9 * (np.abs(A) @ np.abs(values[:n_struct]) + b)
        rounding += 1e-14 * row_size * x_max
        if np.any(values[n_struct:] > rounding[artificial_rows]):
            raise ValueError("The linear program is infeasible.")

        # Drive remaining (zero-level) artificials out of the basis; a row
        # with no usable structural column is redundant and is dropped.
        keep_rows = []
        for i in range(m):
            if basis[i] >= n_struct:
                entries = np.abs(tableau[i, :n_struct]) * unit[:n_struct]
                if entries.max() <= 1e-9 * unit[basis[i]]:
                    continue
                tableau[i, -1] = 0.0
                _pivot(tableau, basis, i, int(np.argmax(entries)))
            keep_rows.append(i)
        tableau = np.vstack([tableau[keep_rows], tableau[-1:]])
        basis = [basis[i] for i in keep_rows]
        tableau = np.delete(tableau, np.s_[n_struct : n_struct + n_art], axis=1)

    # Phase II: original costs
    cost2 = np.zeros(n_struct)
    cost2[:n] = c
    price_out(cost2)
    cost_size = np.max(np.abs(c), initial=0.0)
    if not _simplex_iterations(
        tableau, basis, unit[:n_struct], cost_size, tol, max_iterations
    ):
        raise ValueError("The linear program is unbounded.")

    x = np.zeros(n_struct)
    for i, b_idx in enumerate(basis):
        x[b_idx] = max(tableau[i, -1], 0.0)  # remove rounding below zero
    x = x[:n]
    return x, float(c @ x)


def _lagrangian_hessian_fd(
    grad_f: Callable[[np.ndarray], np.ndarray],
    grad_h: Callable[[np.ndarray], np.ndarray],
    x: np.ndarray,
    lam: np.ndarray,
) -> np.ndarray:
    """Central-difference Hessian of L(x, lam) = f + lam^T h at fixed lam."""
    n = len(x)
    H = np.zeros((n, n))
    for j in range(n):
        step = 1e-6 * max(1.0, abs(x[j]))
        e = np.zeros(n)
        e[j] = step
        gp = np.asarray(grad_f(x + e)) + grad_h(x + e).T @ lam
        gm = np.asarray(grad_f(x - e)) + grad_h(x - e).T @ lam
        H[:, j] = (gp - gm) / (2.0 * step)
    return 0.5 * (H + H.T)


def _tangent_curvature(H: np.ndarray, J: np.ndarray) -> float:
    """
    Smallest curvature d^T H d over unit vectors d with J d = 0, the directions
    tangent to the constraints. Infinite if the constraints fix the point.
    """
    _, sizes, Vt = np.linalg.svd(J)
    rank = int(np.sum(sizes > 1e-10 * sizes.max(initial=0.0)))
    Z = Vt[rank:].T  # orthonormal basis of the null space of J
    if Z.shape[1] == 0:
        return np.inf
    return float(np.linalg.eigvalsh(Z.T @ H @ Z)[0])


def lagrange_multiplier_minimize(
    f: Callable[[np.ndarray], float],
    grad_f: Callable[[np.ndarray], np.ndarray],
    h: Callable[[np.ndarray], np.ndarray],
    grad_h: Callable[[np.ndarray], np.ndarray],
    x0: np.ndarray,
    tol: float = 1e-8,
    max_iterations: int = 1000,
    hess_lagrangian: Optional[Callable[[np.ndarray, np.ndarray], np.ndarray]] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Solve an equality-constrained optimization problem using
    the method of Lagrange multipliers with Newton's method
    applied to the KKT system (a sequential-quadratic-programming step).

    The Newton step uses the Hessian of the Lagrangian
    L(x, lam) = f(x) + lam^T h(x), so convergence is quadratic near a
    regular solution. A backtracking line search on the KKT residual norm
    globalizes the iteration. Newton's method is attracted to every KKT point,
    maxima and saddles included, so the result is accepted only if the
    Lagrangian does not curve downward along any direction tangent to the
    constraints.
    Multipliers are initialized by a least-squares fit to the stationarity
    condition at x0.

    Minimizes:
        f(x)

    Subject to:
        h(x) = 0

    Args:
        f: Objective function.
        grad_f: Gradient of the objective (returns n-vector).
        h: Equality constraint function (returns p-vector).
        grad_h: Jacobian of h (returns p x n matrix; a plain n-vector is
            accepted for a single constraint).
        x0: Initial guess for x (n-vector).
        tol: Convergence tolerance on the norm of the KKT residual.
        max_iterations: Maximum number of iterations.
        hess_lagrangian: Optional function (x, lam) -> (n x n) Hessian of
            the Lagrangian, i.e. hess f(x) + sum_i lam_i hess h_i(x). If
            omitted, it is approximated by central differences of the
            Lagrangian gradient grad_f + J_h^T lam at fixed lam.

    Returns:
        Tuple of (optimal_x, lagrange_multipliers).

    Raises:
        ValueError: If grad_h does not return a p x n matrix.
        ValueError: If the KKT matrix is singular, or so close to singular that
            the iteration stalls away from a solution.
        ValueError: If the point found is a constrained maximum or saddle.
        ValueError: If the method does not converge.
    """
    x = np.array(x0, dtype=float)
    n = len(x)
    p = len(h(x))

    def jacobian(x):
        J = np.atleast_2d(np.asarray(grad_h(x), dtype=float))
        if J.shape != (p, n):
            raise ValueError(f"grad_h must return a {p} x {n} matrix, got {J.shape}.")
        return J

    def kkt_residual(x, lam):
        """[grad_f + J_h^T lam; h(x)], zero at a KKT point."""
        return np.concatenate([grad_f(x) + jacobian(x).T @ lam, h(x)])

    def lagrangian_hessian(x, lam):
        if hess_lagrangian is not None:
            return np.asarray(hess_lagrangian(x, lam), dtype=float)
        return _lagrangian_hessian_fd(grad_f, jacobian, x, lam)

    # Least-squares multiplier estimate: argmin ||grad_f + J_h^T lam||
    gradient = np.asarray(grad_f(x), dtype=float)
    lam = np.linalg.lstsq(jacobian(x).T, -gradient, rcond=None)[0]

    for iteration in range(max_iterations):
        residual = kkt_residual(x, lam)
        norm = np.linalg.norm(residual)
        J = jacobian(x)
        H = lagrangian_hessian(x, lam)
        if norm < tol:
            curvature = _tangent_curvature(H, J)
            if curvature < -1e-6 * np.linalg.norm(H, 2):
                raise ValueError(
                    f"Converged to x = {x} with multipliers {lam}, which is not a "
                    "minimum: the Lagrangian has curvature "
                    f"{curvature:.3g} along the constraints. Try another start."
                )
            return x, lam

        # Newton step on the KKT conditions
        # [H   J^T] [dx  ]   [-grad_f - J^T lam]
        # [J    0 ] [dlam] = [-h(x)            ]
        KKT = np.block([[H, J.T], [J, np.zeros((p, p))]])
        try:
            delta = np.linalg.solve(KKT, -residual)
        except np.linalg.LinAlgError:
            raise ValueError(
                f"KKT system is singular at iteration {iteration}, x = {x}. Remove "
                "redundant constraints or try another start."
            )
        dx, dlam = delta[:n], delta[n:]

        # Halve the step until the residual falls. Along an exact Newton
        # direction it falls at the rate norm, so a short enough step always
        # passes unless the KKT matrix is numerically singular.
        alpha = 1.0
        while True:
            x_new = x + alpha * dx
            lam_new = lam + alpha * dlam
            new_norm = np.linalg.norm(kkt_residual(x_new, lam_new))
            if new_norm <= (1.0 - 1e-4 * alpha) * norm:
                break
            alpha *= 0.5
            if alpha < 1e-10:
                raise ValueError(
                    f"Stalled at x = {x} with KKT residual {norm:.3g}: the KKT "
                    "matrix is nearly singular there and no step along the "
                    "Newton direction helps. Try another start."
                )
        x, lam = x_new, lam_new

    raise ValueError(
        "Lagrange multiplier method did not converge within the maximum number of iterations."
    )
