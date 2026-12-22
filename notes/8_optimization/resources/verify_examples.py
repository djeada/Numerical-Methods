"""Recompute every number quoted in the optimization notes.

Run: python notes/8_optimization/resources/verify_examples.py
"""

import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import plot_genetic_algorithms as genetic
import plot_global_optimization as search
import plot_simulated_annealing as annealing
from scipy.optimize import differential_evolution
from numpy.testing import assert_allclose

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src" / "8_optimization"))

import constrained_optimization.implementation.constrained_optimization as constrained
from convex_optimization.implementation.convex_optimization import (
    _project_feasible,
    is_convex_function,
    quadratic_programming,
)
from global_optimization.implementation.global_optimization import (
    _typical_change,
    genetic_algorithm,
    grid_search,
    simulated_annealing,
)
from local_optimization.implementation.local_optimization import (
    _wolfe_line_search,
    bfgs,
    gradient_descent_optimize,
    newtons_method_optimize,
)


WORKERS = 4  # processes for the repeated random runs


def close(actual, quoted, digits):
    """Assert that ``quoted`` is ``actual`` rounded to ``digits`` decimals."""
    assert_allclose(actual, quoted, rtol=0, atol=0.5001 * 10.0**-digits)


def rel(actual, quoted, tol=0.05):
    """Assert agreement to a relative tolerance, for values quoted to 1-3 figures."""
    assert_allclose(actual, quoted, rtol=tol, atol=0)


def raises(call, text):
    """Assert that ``call`` raises a ValueError mentioning ``text``."""
    try:
        call()
    except ValueError as error:
        assert text in str(error), error
    else:
        raise AssertionError(f"expected a ValueError containing {text!r}")


class Reached(Exception):
    """Raised by an objective to end a run whose outcome is already decided."""


def reaches(goal, f, run):
    """Whether the best value of ``run(f)`` is below ``goal``, stopping as soon as it is."""

    def watched(x):
        value = f(x)
        if value < goal:
            raise Reached
        return value

    try:
        run(watched)
    except Reached:
        return True
    return False


class Recorder:
    """Wrap a function; remember every argument it is called with."""

    def __init__(self, f):
        self.f, self.args = f, []

    def __call__(self, *args):
        self.args.append([np.array(a, dtype=float) for a in args])
        return self.f(*args)

    @property
    def n(self):
        return len(self.args)

    @property
    def points(self):
        return np.array([a[0] for a in self.args])


def rosenbrock(p):
    return (1 - p[0]) ** 2 + 100 * (p[1] - p[0] ** 2) ** 2


def rosenbrock_grad(p):
    r = p[1] - p[0] ** 2
    return np.array([-2 * (1 - p[0]) - 400 * p[0] * r, 200 * r])


def rosenbrock_hess(p):
    return np.array([[2 + 1200 * p[0] ** 2 - 400 * p[1], -400 * p[0]], [-400 * p[0], 200]])


def check_line_search():
    A = np.diag([1.0, 10.0])
    f, g = lambda x: 0.5 * x @ A @ x, lambda x: A @ x
    x0 = np.array([10.0, 1.0])
    p = -g(x0)
    close(p, [-10, -10], 12)
    phi = lambda a: f(x0 + a * p)
    close([phi(0), phi(1), phi(0.5), phi(0.25)], [55, 405, 92.5, 39.375], 10)
    close(55 - 60 * np.array([1, 0.5, 0.25]), [-5, 25, 40], 10)
    close(x0 + 0.25 * p, [7.5, -1.5], 12)
    close([2 / 11, phi(2 / 11)], [0.182, 36.82], 2)
    rel((55 - phi(0.25)) / (55 - phi(2 / 11)), 0.86, 0.005)
    close(0.7 * 200 / 550, 0.2545, 4)
    close(2 * 0.7 * 200 / (10 * 200), 0.14, 10)
    close([20 / 1100, 380 / 1100, -200 + 1100 * 0.01], [0.018, 0.345, -189], 3)

    k = np.arange(30)
    for xs in ((-1.0) ** k * (1 + 0.5**k), 1 + 0.5**k):
        assert np.all(np.diff(xs**2) < 0) and abs(xs[-1]) > 1

    flat, dflat = lambda x: x @ x / 200, lambda x: x / 100
    z = np.array([10.0])
    d = -dflat(z)
    for c2, step in ((0.1, 96), (0.9, 16)):
        rel(_wolfe_line_search(flat, dflat, z, d, flat(z), dflat(z) @ d, 1e-4, c2)[0], step, 1e-9)
    for a, value, slope in ((0, 0.5, -0.01), (1, 0.4901, -0.0099), (64, 0.0648, -0.0036),
                            (128, 0.0392, 0.0028), (96, 0.0008, -0.0004)):
        close(flat(z + a * d), value, 4)
        close(dflat(z + a * d) @ d, slope, 4)
    close(dflat(z + 16 * d) @ d, -0.0084, 6)

    f = lambda x: np.sqrt(1 + x * x)
    close([-(1.5**3), 1.5**9], [-3.375, 38.4], 1)
    rel(-(1.5**27), -56815, 1e-4)
    close([f(1.5), f(-3.375)], [1.80, 3.52], 2)
    x, halvings = 1.5, []
    for _ in range(6):
        p, a, n = -(x**3) - x, 1.0, 0
        while f(x + a * p) > f(x) + 1e-4 * a * x / f(x) * p:
            a, n = a / 2, n + 1
        x += a * p
        halvings.append(n)
        if len(halvings) == 1:
            close(x, -0.9375, 10)
    assert halvings == [1, 0, 0, 0, 0, 0]
    rel(abs(x), 1.5e-7, 0.04)


def check_newton_and_quasi_newton():
    seen = Recorder(lambda x: 1 - 1 / x)
    newtons_method_optimize(None, seen, lambda x: np.array([[1 / x[0] ** 2]]), np.array([0.5]))
    x = seen.points[:, 0]
    close(x[:4], [0.5, 0.75, 0.9375, 0.99609375], 10)
    close(x[4:6], [0.99998474, 0.9999999998], 8)
    rel(1 - x[3:6], [0.0039, 1.5e-5, 2.3e-10], 0.03)
    close(2 * 2.5 - 2.5**2, -1.25, 10)

    g, h = np.array([0.3**3 - 0.3, 0.5]), np.array([3 * 0.09 - 1, 1])
    close(g, [-0.273, 0.5], 10)
    close(h, [-0.73, 1], 10)
    close(-g / h, [-0.374, -0.5], 3)
    close(0.3 - g[0] / h[0], -0.074, 3)
    grad = lambda p: np.array([p[0] ** 3 - p[0], p[1]])
    seen = Recorder(grad)
    raises(lambda: newtons_method_optimize(None, seen, lambda p: np.diag([3 * p[0] ** 2 - 1, 1]), np.array([0.3, 0.5])),
           "saddle point or a maximum")
    close(seen.points[-1], [0, 0], 8)

    A = np.diag([1.0, 10.0])
    pts = [np.array([10.0, 1.0])]
    bfgs(lambda p: 0.5 * p @ A @ p, lambda p: A @ p, pts[0], callback=lambda p: pts.append(p.copy()))
    close(pts[1], [7.5, -1.5], 10)
    H, I = np.eye(2), np.eye(2)
    for k in range(2):
        s = pts[k + 1] - pts[k]
        y = A @ s
        rho = 1 / (y @ s)
        V = I - rho * np.outer(y, s)
        H = V.T @ H @ V + rho * np.outer(s, s)
        close(H @ y, s, 10)
        if k == 0:
            close(s, [-2.5, -2.5], 10)
            close(y, [-2.5, -25], 10)
            close([y @ s, rho], [68.75, 0.014545], 6)
            close(V, [[0.9091, -0.0909], [-0.9091, 0.0909]], 4)
            close(H, [[1.7438, -0.0744], [-0.0744, 0.1074]], 4)
    close(np.diag(H), [1.0032, 0.1014], 4)


def check_local_optimization():
    A, b = np.diag([8.0, 2.0]), np.array([4.0, 2.0])
    best = np.array([0.5, 1.0])
    f = lambda p: 0.5 * p @ A @ p - b @ p
    close(f(best), -2, 10)
    x = np.zeros(2)
    for row in ([0, 0, 1.1180], [0.8, 0.4, 0.6708], [0.32, 0.64, 0.4025], [0.608, 0.784, 0.2415]):
        close([*x, np.linalg.norm(x - best)], row, 4)
        x = x - 0.2 * (A @ x - b)

    start = np.array([-1.2, 1.0])
    g = Recorder(rosenbrock_grad)
    gradient_descent_optimize(rosenbrock, g, start, 0.001, max_iterations=50000)
    assert g.n == 32077
    assert 0.3 < g.points[1000][0] < 0.35
    raises(lambda: gradient_descent_optimize(rosenbrock, rosenbrock_grad, start, 0.002,
                                             max_iterations=200000), "converge")

    g, h = Recorder(rosenbrock_grad), Recorder(rosenbrock_hess)
    newtons_method_optimize(rosenbrock, g, h, start)
    assert (g.n, h.n) == (7, 7)
    close(g.points[2], [0.76, -3.18], 2)
    close([rosenbrock(g.points[1])], [4.7], 1)
    rel(rosenbrock(g.points[2]), 1412, 1e-3)
    rel(np.linalg.norm(g.points[-3:] - 1, axis=1), [5.6e-2, 9.6e-6, 1.9e-11], 0.03)

    fun, g, path = Recorder(rosenbrock), Recorder(rosenbrock_grad), [start]
    bfgs(fun, g, start, callback=lambda p: path.append(p.copy()))
    assert (len(path) - 1, fun.n, g.n) == (34, 89, 70)
    err = np.linalg.norm(np.array(path) - 1, axis=1)
    assert err[-8] / err[-1] > 1e8 and np.all(np.diff([rosenbrock(p) for p in path]) < 0)

    lam = np.linalg.eigvalsh(rosenbrock_hess(np.ones(2)))
    close(lam, [0.3994, 1001.6], 1)
    close(lam[0], 0.3994, 4)
    rel(lam[1] / lam[0], 2508, 1e-3)
    close(2 / lam[1], 0.001997, 6)
    close(1 - 0.001 * lam[0], 0.9996, 4)
    rel(np.log(10) / (0.001 * lam[0]), 5800, 0.01)

    # Newton basins on Himmelblau's function, same grid as the figure
    minima = np.array([[3, 2], [-2.805118, 3.131313], [-3.779310, -3.283186], [3.584428, -1.848127]])
    x, y = np.meshgrid(np.linspace(-5, 5, 241), np.linspace(-5, 5, 241))
    for _ in range(200):
        a, b = x**2 + y - 11, x + y**2 - 7
        gx, gy = 4 * x * a + 2 * b, 2 * a + 4 * y * b
        xx, yy, xy = 12 * x**2 + 4 * y - 42, 12 * y**2 + 4 * x - 26, 4 * (x + y)
        det = xx * yy - xy**2
        x, y = x - (yy * gx - xy * gy) / det, y - (xx * gy - xy * gx) / det
    d = np.min([(x - m[0]) ** 2 + (y - m[1]) ** 2 for m in minima], axis=0)
    close(np.mean(d > 1e-4), 0.42, 2)


def check_convex_optimization():
    assert is_convex_function(lambda x: 1 - 1e-11 * x[0] ** 2, np.linspace(-5, 5, 200)[:, None])
    rel(1e-11 * 10**2 / 4, 2.5e-10, 1e-12)
    close([np.sqrt(16), 10 / 2], [4, 5], 12)
    ellipse = lambda t: (np.cos(t) - 0.2) ** 2 + 4 * np.sin(t) ** 2
    close([ellipse(0), ellipse(np.pi)], [0.64, 1.44], 10)
    near = ellipse(np.pi + np.linspace(-0.5, 0.5, 101))
    assert np.argmin(near) == 50

    f = lambda p: p[0] ** 2 + 4 * p[1] ** 2 + 2 * p[0] - 8 * p[1]
    close(f([-1, 1]), -5, 12)
    p = np.array([3.0, 3.0])
    for k, row in enumerate(([3, 3, 32], [2, 1, 9], [1.25, 1, 5.0625], [0.6875, 1, 2.8477])):
        close([*p, f(p) + 5], row, 4)
        close(32 * 0.75**k, [32, 24, 18, 13.5][k], 10)
        p = p - np.array([2 * p[0] + 2, 8 * p[1] - 8]) / 8


def check_quadratic_programming():
    Q, c = np.diag([2.0, 8.0]), np.array([-8.0, -16.0])
    A, b = np.array([[1.0, 1.0], [-1.0, 0.0], [0.0, -1.0]]), np.array([3.0, 0.0, 0.0])
    q = lambda x: 0.5 * x @ Q @ x + c @ x
    best = quadratic_programming(Q, c, A, b)
    close(best, [1.6, 1.4], 6)
    close([q(best), q(np.array([4.0, 2.0]))], [-24.8, -32], 6)
    kkt = np.linalg.solve([[2, 0, 1], [0, 8, 1], [1, 1, 0]], [8, 16, 3])
    close(kkt, [1.6, 1.4, 4.8], 10)

    x, errors = np.zeros(2), []
    for point, trial, excess, dist in (
        ([0, 0], [1, 2], 0, 2.1260),
        ([1, 2], [1.75, 2], 0.75, 0.8485),
        ([1.375, 1.625], [2.0313, 2], 1.0313, 0.3182),
        ([1.5156, 1.4844], [2.1367, 2], 1.1367, 0.1193),
    ):
        y = x - (Q @ x + c) / 8
        close(x, point, 4)
        close(y, trial, 4)
        close(y.sum() - 3, excess, 4)
        errors.append(np.linalg.norm(x - [1.6, 1.4]))
        close(errors[-1], dist, 4)
        x = _project_feasible(y, A, b, None, None, 1e-12)
    close(errors[2] / errors[1], 0.375, 6)

    rows, rhs, y = np.array([[1.0, 1.0], [0.0, 1.0]]), np.array([1.0, 0.0]), np.array([0.0, 3.0])
    close(_project_feasible(y, rows, rhs, None, None, 1e-10), [0, 0], 8)
    close(np.sqrt(10), 3.16, 2)
    rows, rhs = np.array([[-2.0, -2.0], [3.0, 1.0], [2.0, -2.0]]), np.ones(3)
    for sweeps, point in ((2, [0.3, -0.2]), (5, [0.3, -0.2]), (6, [0, -0.5])):
        close(_project_feasible(np.array([2.0, -6.0]), rows, rhs, None, None, 0, sweeps), point, 8)
    raises(lambda: quadratic_programming(np.diag([1.0, 0.0]), np.array([0.0, -1.0])), "did not converge")
    raises(lambda: quadratic_programming(np.diag([1.0, -1.0]), np.zeros(2)), "semidefinite")
    raises(lambda: quadratic_programming(np.zeros((2, 2)), np.ones(2)), "linear program")
    raises(lambda: quadratic_programming(np.eye(1), np.zeros(1), np.array([[1.0], [-1.0]]), np.array([1.0, -3.0])),
           "infeasible, or they meet at so sharp an angle that the projection is too slow. It still violates them by 2.")


def check_lagrange_multipliers_and_kkt():
    circle = lambda c, start=-1.5: constrained.lagrange_multiplier_minimize(
        lambda p: p[0] + 2 * p[1], lambda p: np.array([1.0, 2.0]),
        lambda p: np.array([p @ p - c]), lambda p: 2 * p[None, :], np.array([start, start]))
    point, nu = circle(5)
    close(point, [-1, -2], 7)
    close(nu, [0.5], 7)
    point, _ = circle(5.1)
    close(point @ [1, 2], -5.0498, 4)
    close(-np.sqrt(25.5), -5.0498, 4)
    raises(lambda: circle(5, 1.5), "x = [1. 2.] with multipliers [-0.5]")
    raises(lambda: circle(5, 1.5), "curvature -1 along the constraints")

    def solve(b1, b2):
        x = quadratic_programming(2 * np.eye(2), np.array([-6.0, -4.0]),
                                  np.array([[1.0, 1.0], [1.0, 0.0]]), np.array([b1, b2]))
        return [*x, (x[0] - 3) ** 2 + (x[1] - 2) ** 2]

    close(solve(3, 1.5), [1.5, 1.5, 2.5], 6)
    close(solve(3.1, 1.5), [1.5, 1.6, 2.41], 6)
    close(solve(3, 1.6), [1.6, 1.4, 2.32], 6)
    close(solve(3, 2.5), [2, 1, 2], 6)
    close(solve(3.5, 1.5)[2], solve(4, 1.5)[2], 6)
    forces = lambda x, y: np.linalg.solve([[1, 1], [1, 0]], [-2 * (x - 3), -2 * (y - 2)])
    close(forces(1.5, 1.5), [1, 2], 10)
    close(forces(2.5, 0.5), [3, -2], 10)


def check_linear_programming():
    solve, original, pivots = constrained.linear_programming, constrained._pivot, []

    def record(tableau, basis, row, col):
        original(tableau, basis, row, col)
        pivots.append((row, col, tableau.copy()))

    def count(*args):
        pivots.clear()
        solve(*args)
        return len(pivots)

    c, A = [-5, -4], [[2, 1], [1, 2]]
    constrained._pivot = record
    try:
        x, value = solve(c, A, [8, 7])
        close([*x, value], [3, 2, -23], 10)
        assert [p[:2] for p in pivots] == [(0, 0), (1, 1)]
        close(pivots[0][2], [[1, 0.5, 0.5, 0, 4], [0, 1.5, -0.5, 1, 3], [0, -1.5, 2.5, 0, 20]], 10)
        close(pivots[1][2], [[1, 0, 0.667, -0.333, 3], [0, 1, -0.333, 0.667, 2], [0, 0, 2, 1, 23]], 3)
        assert count([2, 3], [[-1, -1], [-1, -2]], [-4, -6]) == 2

        rng, cube, typical = np.random.default_rng(0), [], []
        for n in range(2, 9):
            M = np.array([[2 * 10.0 ** (i - j) if j < i else float(i == j) for j in range(n)] for i in range(n)])
            cube.append(count(-(10.0 ** np.arange(n - 1, -1, -1)), M, 100.0 ** np.arange(n)))
            typical.append(np.mean([count(-rng.uniform(0, 1, n), rng.uniform(0, 1, (n, n)), np.ones(n))
                                    for _ in range(200)]))
        assert cube == [2**n - 1 for n in range(2, 9)] and cube[-1] == 255
        close(typical[-1], 3.8, 1)
    finally:
        constrained._pivot = original
    from math import comb

    rel(comb(40, 20), 1.4e11, 0.02)
    x, value = solve([2, 3], [[-1, -1], [-1, -2]], [-4, -6])
    close([*x, value], [2, 2, 10], 10)
    y, dual = solve([8, 7], [[-2, -1], [-1, -2]], [-5, -4])
    close([*y, dual], [2, 1, 23], 10)
    x, value = solve(c, A, [9, 7])
    close([*x, value], [11 / 3, 5 / 3, -25], 10)
    v = lambda b1: -solve(c, A, [b1, 7])[1]
    close([v(3) - v(2), v(10) - v(9), v(16) - v(15)], [4, 2, 0], 9)
    close([v(3.5), v(14)], [14, 35], 9)
    raises(lambda: solve([1, 1], [[1, 1], [-1, -1]], [1, -2]), "infeasible")
    raises(lambda: solve([-1, 0], [[1, -1]], [1]), "unbounded")


def check_constrained_optimization():
    for m, row in ((1, [0.8571, 0.4286, -1.7143, -1.7143]), (10, [1.7647, 0.8824, -0.3529, -3.5294]),
                   (100, [1.9737, 0.9868, -0.0395, -3.9474]), (1000, [1.9973, 0.9987, -0.0040, -3.9947])):
        x, y = np.linalg.solve(np.diag([2.0, 4.0]) + m, [3.0 * m, 3.0 * m])
        close([x, y, x + y - 3, m * (x + y - 3)], row, 4)
    close([np.linalg.cond(np.diag([2.0, 4.0]) + m) for m in (1, 10, 100, 1000)], [2.1, 7.8, 67.8, 667.8], 1)

    nu = 0.0
    for row in ([1.764706, 0.882353, -0.352941, -3.529412], [1.972318, 0.986159, -0.041522, -3.944637],
                [1.996743, 0.998372, -0.004885, -3.993487], [1.999617, 0.999808, -0.000575, -3.999234]):
        x, y = np.linalg.solve(np.diag([2.0, 4.0]) + 10, [30 - nu, 30 - nu])
        nu += 10 * (x + y - 3)
        close([x, y, x + y - 3, nu], row, 6)
    close(4 / 34, 0.118, 3)

    for t, point, lam in ((3, [2.414, 1.207], 4.83), (0.1, [2.0165, 1.0083], 4.03)):
        y = 0.5 + 0.5 * np.sqrt(1 + t / 3)
        close([2 * y, y], point, 3)
        close(t / (3 * y - 3), lam, 2)

    def newton(start):
        hess = Recorder(lambda p, nu: 2 * nu[0] * np.eye(2))
        constrained.lagrange_multiplier_minimize(
            lambda p: p.sum(), lambda p: np.ones(2), lambda p: np.array([p @ p - 2]),
            lambda p: 2 * p[None, :], np.array(start), hess_lagrangian=hess)
        return hess.args

    path = newton([-1.5, -0.5])
    for (p, nu), row in zip(path, ([-1.5, -0.5, 0.4], [-1.1, -1.2, 0.44], [-1.01655, -1.00566, 0.48792],
                                   [-0.99994, -1.00021, 0.49983], [-1, -1, 0.5])):
        close([*p, nu[0]], row, 5)
    rel([np.linalg.norm(p + 1) for p, _ in path[:5]], [0.7071, 0.2236, 0.0175, 2.2e-4, 6.6e-8], 0.02)
    close(1.1**2 + 1.2**2 - 2, 0.65, 10)
    step = np.linalg.solve([[0.8, 0, -3], [0, 0.8, -1], [-3, -1, 0]], [0.2, -0.6, -0.5])
    close(step, [0.4, -0.7, 0.04], 10)
    raises(lambda: newton([1.5, 0.5]), "x = [1. 1.] with multipliers [-0.5]")
    raises(lambda: newton([1.5, 0.5]), "curvature -1 along the constraints")


def annealing_wins(task):
    T0, sigma, seed = task
    cooling = (0.01 / T0) ** (1 / 2000)
    return reaches(0.1, annealing.wavy, lambda f: simulated_annealing(
        f, annealing.BOUNDS, np.array([-4.0]), T0, cooling, sigma, 2000, seed))


def genetic_best(task):
    centre, mutation, seed = task
    return genetic_algorithm(genetic.rastrigin(centre), genetic.BOX, 50, 39, mutation, 0.7, seed)[1]


def genetic_wins(task):
    centre, mutation, seed = task
    return reaches(0.5, genetic.rastrigin(centre), lambda f: genetic_algorithm(f, genetic.BOX, 50, 39, mutation, 0.7, seed))


def genetic_spread(task):
    return genetic.populations(*task).std(axis=1).mean(axis=1)


def evolution_best(seed):
    f = genetic.rastrigin((1.7, -2.3))
    result = differential_evolution(f, genetic.BOX, popsize=25, maxiter=39, polish=False, seed=seed)
    assert result.nfev <= 2000
    return result.fun


def search_best(task):
    method, n, budget, seed = task
    return getattr(search, method)(n, budget, seed)


def check_simulated_annealing():
    close(np.exp([-0.1, -1, -10]), [0.905, 0.368, 0.000045], 3)
    rel(np.exp(-10), 0.000045, 0.02)

    rng, x, T = np.random.default_rng(12), -1.3, 2.0
    f = lambda v: annealing.wavy([v])
    for row in (
        (2.000, -1.300, 2.250, -1.303, 0.005, 0.997, 0.947, True),
        (1.400, -1.303, 2.255, -0.933, 1.986, 0.242, 0.179, True),
        (0.980, -0.933, 4.241, -0.123, -2.576, None, None, True),
        (0.686, -0.123, 1.665, -0.726, 2.647, 0.021, 0.670, False),
        (0.480, -0.123, 1.665, -0.784, 2.869, 0.003, 0.896, False),
        (0.336, -0.123, 1.665, 0.376, 0.944, 0.060, 0.003, True),
        (0.235, 0.376, 2.609, 0.624, -2.153, None, None, True),
    ):
        y = x + 0.5 * rng.standard_normal()
        delta = f(y) - f(x)
        close([T, x, f(x), y, delta], row[:5], 3)
        accept = delta <= 0
        if not accept:
            u = rng.random()
            close([np.exp(-delta / T), u], row[5:7], 3)
            accept = u < np.exp(-delta / T)
        assert accept == row[7]
        x, T = (y if accept else x), 0.7 * T
    close(f(x), 0.457, 3)

    close((0.01 / 10) ** (1 / 2000), 0.99655, 5)
    assert 10 * 0.95**134 > 0.01 > 10 * 0.95**135
    rel(np.exp(30), 1e13, 0.1)
    rate = 0.001 ** (1 / 2000)
    hot = annealing.chain(lambda k: 10 * rate**k, 0.2, 2000, -4.0, 3)
    values = np.array([f(v) for v in hot])
    close([hot[-1], values[-1]], [2.70, 0.252], 2)
    assert values.argmin() == 508 and abs(hot[508] - 1.7) < 0.005
    close(values.min(), 0.0006, 4)

    # The defaults: temperatures and steps follow the units of f and x.
    f = genetic.rastrigin((1.7, -2.3))
    starts = [_typical_change(f, np.full(2, -5.12), np.full(2, 5.12), np.full(2, 0.512), np.random.default_rng(s)) for s in range(100)]
    assert round(min(starts)) == 8 and round(max(starts)) == 17
    g, h = Recorder(f), Recorder(lambda x: 1000 * f(x))
    for objective in (g, h):
        simulated_annealing(objective, genetic.BOX, max_iterations=2000, seed=0)
    assert g.n == h.n == 2041 and np.array_equal(g.points, h.points)

    with Pool(WORKERS) as pool:
        share = lambda T0, sigma: np.mean(pool.map(annealing_wins, [(T0, sigma, s) for s in range(200)]))
        assert share(0.3, 0.2) == share(0.1, 0.2) == share(0.03, 0.2) == 0
        assert all(0.66 < share(T0, 0.2) < 0.72 for T0 in (10, 30, 100))
        assert share(0.03, 0.5) == share(100, 0.5) == 1
    centred = genetic.rastrigin((0, 0))
    assert simulated_annealing(centred, genetic.BOX, np.zeros(2), max_iterations=0)[1] == 0


def check_genetic_algorithms():
    f = lambda x: (np.array(x) - 3) ** 2
    pop = np.array([-4, -1, 1, 5, 7, 9])
    pool = [min(pair, key=f) for pair in ((-4, 1), (5, 9), (-1, -4), (7, 9), (1, 7), (5, -1))]
    assert pool == [1, 5, -1, 7, 1, 5]
    blend = lambda a, b, t: [t * a + (1 - t) * b, (1 - t) * a + t * b]
    children = blend(1, 5, 0.3) + blend(-1, 7, 0.9) + [1, 5]
    close(children, [3.8, 2.2, -0.2, 6.2, 1, 5], 10)
    mutated = children[:5] + [5 - 0.9 * 2]
    close(f(mutated), [0.64, 0.64, 10.24, 10.24, 4, 0.04], 10)
    close([f(g).mean() for g in (pop, pool, children, mutated)], [20.83, 8, 4.96, 4.30], 2)

    close(1 - 0.7 / 3, 0.77, 2)
    rng = np.random.default_rng(0)
    a, t = rng.normal(size=(2, 400000)), rng.uniform(size=400000)
    close(np.var(t * a[0] + (1 - t) * a[1]), 2 / 3, 2)
    with Pool(WORKERS) as workers:
        for m, end in ((0.0, 1.2e-5), (0.1, 0.35), (1.0, 1.47)):
            spread = np.mean(workers.map(genetic_spread, [(m, s) for s in range(30)]), axis=0)
            close(spread[0], 2.9, 1)
            rel(spread[-1], end, 0.02)

        wins = lambda c, m, n: np.mean(workers.map(genetic_wins, [(c, m, s) for s in range(n)]))
        best = lambda c, m, n: np.array(workers.map(genetic_best, [(c, m, s) for s in range(n)]))
        home = (1.7, -2.3)
        assert wins(home, 0.0, 200) == 0.45
        some, more = best(home, 0.1, 200), best(home, 0.3, 200)
        close([np.median(some), np.median(more)], [0.014, 0.064], 3)
        # These 200 runs are also the genetic row of the table in global_optimization.md.
        close(np.mean(some < 0.5), 0.86, 3)
        close(np.mean(more < 0.5), 0.965, 3)
        for c, share in ((0, 0.915), (2, 0.87), (4, 0.45), (5, 0.365)):
            close(wins((c, -c), 0.1, 200), share, 3)
        assert max(workers.map(evolution_best, range(100))) < 0.5


def check_global_optimization():
    close(0.95**40, 0.129, 3)
    f = search.Rastrigin(1)
    x = 1.7 + np.linspace(0.8, 1.2, 40001)
    close(min(f(np.array([v])) for v in x), 0.995, 3)

    with Pool(WORKERS) as pool:
        run = lambda name, n, budget, seeds: np.array(pool.map(search_best, [(name, n, budget, s) for s in range(seeds)]))
        close(run("grid", 2, 2000, 1), [1.65], 2)
        for name, share, median, digits in (("random_search", 0.115, 1.28, 2), ("multistart", 0.47, 0.995, 3),
                                            ("annealing", 0.90, 0.074, 3),
                                            ("annealing_then_bfgs", 0.955, 0, 14)):
            v = run(name, 2, 2000, 200)
            close(np.mean(v < 0.5), share, 3)
            close(np.median(v), median, digits)
        rel(run("grid", 6, 5000, 1), 42, 0.02)
        close(np.median(run("genetic", 6, 5000, 28)), 4.5, 1)

    wavy = lambda v: annealing.wavy(v)
    x, value = grid_search(wavy, [(-5, 5)], 41)
    close([x[0], value], [1.75, 0.074], 3)
    L = 0.5 * 6.7 + 3 * np.pi
    close(L, 12.8, 1)
    close(value - L * 0.125, -1.52, 2)
    close(1e10 * 5e-6 / 3600, 14, 0)
    points = 10 / (2 * 0.01 / L)
    rel(points, 6400, 0.01)
    # On a square both L and delta grow by sqrt(2), so the spacing must halve.
    rel((2 * points) ** 2, 1.6e8, 0.03)


def check_optimization():
    from plot_optimization import START, f, grad, hess

    g = Recorder(grad)
    x = gradient_descent_optimize(f, g, START, 0.05)
    close([*x, f(x)], [0.960, 0.480, 0.294], 3)
    assert g.n == 90
    g, h = Recorder(grad), Recorder(hess)
    close(f(newtons_method_optimize(f, g, h, START)), 0.294, 3)
    assert (g.n, h.n) == (6, 6)
    fun, g = Recorder(f), Recorder(grad)
    x = bfgs(fun, g, START)
    close([*x, f(x)], [-1.036, -0.518, -0.305], 3)
    assert (fun.n, g.n) == (21, 19)
    close(np.linalg.eigvalsh(hess(x)), [3.38, 10.49], 2)
    assert bfgs(f, grad, np.array([1.0, 0.0]))[0] > 0

    box = [(-2, 2)] * 2
    for solve, value, evaluations in (
        (lambda q: grid_search(q, box, 41), -0.300, 1681),
        (lambda q: simulated_annealing(q, box, START, 2, 0.995, 0.5, 2000, 0), -0.304, 2001),
        (lambda q: genetic_algorithm(q, box, 40, 49, seed=0), -0.305, 2000),
    ):
        q = Recorder(f)
        close(solve(q)[1], value, 3)
        assert q.n == evaluations

    wall = np.array([-0.9, -0.45])
    close(f(wall), -0.234, 3)
    close(grad(wall), [0.984, 0], 10)
    for step in (1e-3, 1e-2):
        for d in ([1, 0], [0, 1], [0, -1], [1, 1], [1, -1]):
            assert f(wall + step * np.array(d)) > f(wall)


if __name__ == "__main__":
    for name, check in list(globals().items()):
        if name.startswith("check_"):
            check()
            print(f"{name[6:]}: ok")
