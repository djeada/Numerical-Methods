import numpy as np
from scipy.linalg import cho_solve_banded, cholesky_banded
from typing import Callable, Tuple


def _time_grid(t_end: float, dt: float) -> np.ndarray:
    """Time grid 0, dt, 2*dt, ... ending exactly at t_end (last step shortened)."""
    n_full = int(np.floor(t_end / dt + 1e-9))
    t = dt * np.arange(n_full + 1)
    if t_end - t[-1] > 1e-9 * dt:
        t = np.append(t, t_end)
    else:
        t[-1] = t_end
    return t


def _grid_spacing(x: np.ndarray) -> float:
    """Spacing of an equally spaced grid, which all the difference formulas assume."""
    steps = np.diff(x)
    dx = np.mean(steps)
    # Generous enough for a grid stored in single precision or rounded in a file.
    if dx == 0 or not np.allclose(steps, dx, rtol=1e-3, atol=0):
        raise ValueError("Grid points x must be equally spaced.")
    return abs(dx)


def heat_equation_explicit(
    u0: np.ndarray,
    x: np.ndarray,
    t_end: float,
    dt: float,
    alpha: float,
    bc_left: float = 0.0,
    bc_right: float = 0.0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Solve u_t = alpha * u_xx with the explicit FTCS scheme.

    Steps have length dt, except that the last one is shortened when
    t_end / dt is not an integer, so t[-1] == t_end exactly. Stability
    (alpha*dt/dx^2 <= 1/2) is checked for the nominal dt; the shorter final
    step is then stable too. Dirichlet boundaries bc_left and bc_right.
    First order in time, second order in space.

    Args:
        u0: Initial values at the grid points x.
        x: Equally spaced grid.
        t_end, dt: Final time and time step, both positive.
        alpha: Diffusion coefficient, positive.
        bc_left, bc_right: Fixed values at the two ends, applied from the first
            step on; row 0 of the result is u0 unchanged.

    Returns:
        (t, x, u) with u[n, j] approximating u(t[n], x[j]).

    Raises:
        ValueError: If a parameter is out of range, x is not equally spaced,
            or alpha*dt/dx^2 > 1/2.
    """
    if dt <= 0:
        raise ValueError("Time step dt must be positive.")
    if t_end <= 0:
        raise ValueError("t_end must be positive.")
    if alpha <= 0:
        raise ValueError("Diffusion coefficient alpha must be positive.")
    if len(x) < 3:
        raise ValueError("Spatial grid must have at least 3 points.")
    if len(u0) != len(x):
        raise ValueError("Initial condition u0 must match the spatial grid size.")

    dx = _grid_spacing(x)
    r = alpha * dt / dx**2

    if r > 0.5 * (1 + 1e-9):  # allow rounding when r = 1/2 is intended
        raise ValueError(
            f"Stability condition violated: alpha*dt/dx^2 = {r} > 0.5. "
            "Reduce dt or increase dx."
        )

    t = _time_grid(t_end, dt)
    n_steps = len(t) - 1
    u = np.zeros((n_steps + 1, len(x)))
    u[0] = u0

    for n in range(n_steps):
        rn = alpha * (t[n + 1] - t[n]) / dx**2
        u[n + 1, 0] = bc_left
        u[n + 1, -1] = bc_right
        u[n + 1, 1:-1] = u[n, 1:-1] + rn * (u[n, 2:] - 2 * u[n, 1:-1] + u[n, :-2])

    return t, x, u


def heat_equation_implicit(
    u0: np.ndarray,
    x: np.ndarray,
    t_end: float,
    dt: float,
    alpha: float,
    bc_left: float = 0.0,
    bc_right: float = 0.0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Solve u_t = alpha * u_xx with the implicit (backward Euler) scheme.

    Unconditionally stable. Steps have length dt, except that the last one is
    shortened when t_end / dt is not an integer, so t[-1] == t_end exactly.
    Dirichlet boundaries bc_left and bc_right. First order in time, second
    order in space.

    Args:
        u0: Initial values at the grid points x.
        x: Equally spaced grid.
        t_end, dt: Final time and time step, both positive.
        alpha: Diffusion coefficient, positive.
        bc_left, bc_right: Fixed values at the two ends, applied from the first
            step on; row 0 of the result is u0 unchanged.

    Returns:
        (t, x, u) with u[n, j] approximating u(t[n], x[j]).

    Raises:
        ValueError: If a parameter is out of range or x is not equally
            spaced.
    """
    if dt <= 0:
        raise ValueError("Time step dt must be positive.")
    if t_end <= 0:
        raise ValueError("t_end must be positive.")
    if alpha <= 0:
        raise ValueError("Diffusion coefficient alpha must be positive.")
    if len(x) < 3:
        raise ValueError("Spatial grid must have at least 3 points.")
    if len(u0) != len(x):
        raise ValueError("Initial condition u0 must match the spatial grid size.")

    dx = _grid_spacing(x)

    t = _time_grid(t_end, dt)
    n_steps = len(t) - 1
    u = np.zeros((n_steps + 1, len(x)))
    u[0] = u0
    u[1:, 0] = bc_left
    u[1:, -1] = bc_right

    def factorize(r: float) -> np.ndarray:
        # The matrix has 1 + 2r on the diagonal and -r beside it. It is symmetric
        # positive definite, so a banded Cholesky factor costs only O(len(x)).
        bands = np.full((2, len(x) - 2), -r)
        bands[1] = 1 + 2 * r
        return cholesky_banded(bands)

    r = alpha * dt / dx**2
    factor = factorize(r)  # the same for every full step
    for n in range(n_steps):
        if n == n_steps - 1:  # the last step may be shorter
            r = alpha * (t[n + 1] - t[n]) / dx**2
            factor = factorize(r)
        b = u[n, 1:-1].copy()
        b[0] += r * bc_left
        b[-1] += r * bc_right
        u[n + 1, 1:-1] = cho_solve_banded((factor, False), b)

    return t, x, u


def wave_equation_explicit(
    u0: np.ndarray,
    v0: np.ndarray,
    x: np.ndarray,
    t_end: float,
    dt: float,
    c: float,
    bc_left: float = 0.0,
    bc_right: float = 0.0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Solve u_tt = c^2 * u_xx with the explicit leapfrog scheme.

    The CFL condition c*dt/dx <= 1 is checked for the nominal dt. To hit
    t_end exactly while keeping a uniform grid (leapfrog needs constant
    steps), n = ceil(t_end / dt) steps of size dt_eff = t_end / n <= dt are
    used, so t[-1] == t_end and the CFL condition still holds. The first step
    uses the initial velocity v0 (Taylor expansion). Second order in time and
    space. Dirichlet boundaries bc_left and bc_right.

    Args:
        u0: Initial values at the grid points x.
        v0: Initial velocities at the grid points.
        x: Equally spaced grid.
        t_end, dt: Final time and time step, both positive.
        c: Wave speed, positive.
        bc_left, bc_right: Fixed values at the two ends, applied from the first
            step on; row 0 of the result is u0 unchanged.

    Returns:
        (t, x, u) with u[n, j] approximating u(t[n], x[j]).

    Raises:
        ValueError: If a parameter is out of range, x is not equally spaced,
            or c*dt/dx > 1.
    """
    if dt <= 0:
        raise ValueError("Time step dt must be positive.")
    if t_end <= 0:
        raise ValueError("t_end must be positive.")
    if c <= 0:
        raise ValueError("Wave speed c must be positive.")
    if len(x) < 3:
        raise ValueError("Spatial grid must have at least 3 points.")
    if len(u0) != len(x):
        raise ValueError("Initial condition u0 must match the spatial grid size.")
    if len(v0) != len(x):
        raise ValueError("Initial velocity v0 must match the spatial grid size.")

    dx = _grid_spacing(x)
    r = c * dt / dx

    if r > 1 + 1e-9:  # allow rounding when r = 1 is intended
        raise ValueError(
            f"CFL condition violated: c*dt/dx = {r} > 1.0. Reduce dt or increase dx."
        )

    n_steps = max(int(np.ceil(t_end / dt - 1e-9)), 1)
    t = np.linspace(0.0, t_end, n_steps + 1)
    dt = t_end / n_steps  # effective step, <= nominal dt
    r2 = (c * dt / dx) ** 2
    u = np.zeros((n_steps + 1, len(x)))
    u[0] = u0

    u[1:, 0] = bc_left
    u[1:, -1] = bc_right

    def second_difference(w: np.ndarray) -> np.ndarray:
        return w[2:] - 2 * w[1:-1] + w[:-2]

    v = np.asarray(v0)[1:-1]
    u[1, 1:-1] = u[0, 1:-1] + dt * v + 0.5 * r2 * second_difference(u[0])
    for n in range(1, n_steps):
        u[n + 1, 1:-1] = 2 * u[n, 1:-1] - u[n - 1, 1:-1] + r2 * second_difference(u[n])

    return t, x, u


def laplace_equation_2d(
    nx: int,
    ny: int,
    x_range: Tuple[float, float],
    y_range: Tuple[float, float],
    bc: Callable[[np.ndarray, np.ndarray], np.ndarray],
    tol: float = 1e-6,
    max_iter: int = 10000,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Solve u_xx + u_yy = 0 on a rectangle by Gauss-Seidel sweeps.

    Every sweep replaces each interior value by a weighted average of its four
    neighbours. Sweeping stops once no value changes by more than tol times the
    largest value of bc on the grid. The remaining error is usually much larger
    than that last change, since the changes shrink slowly on fine grids.

    Args:
        nx, ny: Number of grid points in each direction, at least 3.
        x_range, y_range: Limits (start, end) of the rectangle.
        bc: Function of the coordinate arrays (X, Y). Its values on the edge are
            the boundary condition; those inside are only the starting guess.
        tol: Relative size of the last change.
        max_iter: Largest number of sweeps.

    Returns:
        (x, y, u) with u[i, j] approximating u(x[i], y[j]).

    Raises:
        ValueError: If a parameter is out of range, bc is not finite, or
            max_iter sweeps are not enough.
    """
    if nx < 3 or ny < 3:
        raise ValueError("Grid dimensions must be at least 3 in each direction.")
    if tol <= 0:
        raise ValueError("Tolerance must be positive.")
    if max_iter <= 0:
        raise ValueError("Maximum iterations must be positive.")

    x = np.linspace(x_range[0], x_range[1], nx)
    y = np.linspace(y_range[0], y_range[1], ny)
    X, Y = np.meshgrid(x, y, indexing="ij")

    u = np.empty((nx, ny))
    u[:] = bc(X, Y)  # copies, and spreads a constant over the grid
    scale = np.max(np.abs(u))
    if not np.isfinite(scale):
        raise ValueError("bc must return finite values on the whole grid.")

    # Weighted 5-point stencil; reduces to the plain 0.25 average when dx == dy.
    wx = (y[1] - y[0]) ** 2
    wy = (x[1] - x[0]) ** 2
    denom = 2.0 * (wx + wy)

    for _ in range(max_iter):
        u_old = u.copy()
        for i in range(1, nx - 1):
            for j in range(1, ny - 1):
                u[i, j] = (
                    wx * (u[i + 1, j] + u[i - 1, j]) + wy * (u[i, j + 1] + u[i, j - 1])
                ) / denom

        change = np.max(np.abs(u - u_old))
        if change <= tol * scale:
            return x, y, u

    raise ValueError(
        f"No convergence in {max_iter} sweeps: the last one still changed a value by "
        f"{change:.2g}. Raise max_iter, loosen tol, or use a coarser grid."
    )
