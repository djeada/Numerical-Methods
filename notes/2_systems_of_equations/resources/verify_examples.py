"""Recompute every number quoted in the notes on systems of equations.

Run: python notes/2_systems_of_equations/resources/verify_examples.py
"""

import sys
from importlib import import_module
from math import factorial
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "src"))
CHAPTER = "2_systems_of_equations"
gaussian = import_module(f"{CHAPTER}.gaussian_elimination.implementation.gaussian_elimination")
lu = import_module(f"{CHAPTER}.lu_decomposition.implementation.lu_decomposition")
inverse = import_module(f"{CHAPTER}.matrix_inverse.implementation.inverse_matrix")
jacobi_method = import_module(f"{CHAPTER}.jacobi_method.implementation.jacobi_method").jacobi_method
gauss_seidel = import_module(f"{CHAPTER}.gauss_seidel.implementation.gauss_seidel").gauss_seidel


def close(actual, quoted, digits):
    """Assert that ``quoted`` is ``actual`` rounded to ``digits`` decimals."""
    assert_allclose(actual, quoted, rtol=0, atol=0.5001 * 10.0**-digits)


def raises(function, *args, **options):
    try:
        function(*args, **options)
    except ValueError:
        return True
    return False


def factor_cost(n):
    """Count divisions, multiplications and subtractions of plain elimination."""
    return sum(r * (2 * r + 1) for r in range(1, n))


def solve_cost(n):
    return 2 * n**2 - n


def spectral_radius(T):
    return np.abs(np.linalg.eigvals(T)).max()


def iteration_matrix(A, method):
    M = np.diag(np.diag(A)) if method is jacobi_method else np.tril(A)
    return np.eye(len(A)) - np.linalg.solve(M, A)


def stops_after(method, A, b, sweeps):
    """Solve with the default tolerance, checking that exactly ``sweeps`` are needed."""
    assert raises(method, A, b, max_iterations=sweeps - 1)
    x = method(A, b, max_iterations=sweeps)
    return x, np.abs(x - np.linalg.solve(A, b)).max()


def run(method, A, b, tol=None, sweeps=10**6, exact=None):
    """Iterate one sweep at a time, until the step is below ``tol`` if it is given."""
    exact = np.linalg.solve(A, b) if exact is None else exact
    path = [np.zeros(len(b))]
    for _ in range(sweeps):
        path.append(method(A, b, x0=path[-1], epsilon=np.inf))
        if tol and np.linalg.norm(path[-1] - path[-2], np.inf) < tol:
            break
    path = np.array(path)
    return path, np.abs(path - exact).max(axis=1)


def rod(n):
    return 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1), 100 * np.eye(n)[0]


def last_pivot(A):
    """Last pivot with partial pivoting, and the size of the products subtracted for it."""
    M = A.astype(float)
    for i in range(len(M) - 1):
        p = i + np.argmax(np.abs(M[i:, i]))
        M[[i, p]] = M[[p, i]]
        for j in range(i + 1, len(M)):
            M[j, i] /= M[i, i]
            M[j, i + 1 :] -= M[j, i] * M[i, i + 1 :]
    return abs(M[-1, -1]), np.abs(M[-1, :-1]) @ np.abs(M[:-1, -1])


def check_gaussian_elimination():
    A = np.array([[2.0, 1, -1], [-3, -1, 2], [-2, 1, 2]])
    b = np.array([8.0, -11, -3])
    M = np.column_stack([A, b])
    M[1] += 1.5 * M[0]
    M[2] += M[0]
    assert_array_equal(M[1:], [[0, 0.5, 0.5, 1], [0, 2, 1, 5]])
    M[2] -= 4 * M[1]
    assert_array_equal(M[2], [0, 0, -1, 1])
    close(gaussian.gaussian_elimination(A, b), [2, 3, -1], 12)
    close(gaussian.gaussian_elimination(np.array([[2.0, 1], [1, 3]]), np.array([5.0, 5])), [2, 1], 12)

    for n in (2, 5, 50, 1000):
        assert factor_cost(n) == n * (n - 1) * (4 * n + 1) // 6
    assert factor_cost(1000) == 666_166_500 and solve_cost(1000) == 1_999_000
    close(factor_cost(1000) / solve_cost(1000), 333, 0)
    close(factor_cost(2000) / factor_cost(1000), 8, 1)

    assert np.spacing(1e17) == 16.0
    assert 1 - 1e17 == -1e17 and 2 - 1e17 == -1e17
    tiny, rhs = np.array([[1e-17, 1.0], [1, 1]]), np.array([1.0, 2])
    assert_array_equal(gaussian.gaussian_elimination(tiny, rhs), [1, 1])
    close(np.linalg.cond(tiny), 2.6, 1)

    singular = np.array([[1.0, 2], [2, 4]])
    assert raises(gaussian.gaussian_elimination, singular, np.array([3.0, 6]))
    assert raises(gaussian.gaussian_elimination, singular, np.array([3.0, 5]))
    close(gaussian.gaussian_elimination(np.diag([1, 1e-17]), np.array([1, 1e-17])), [1, 1], 12)
    tenths = 0.1 * np.arange(1, 10).reshape(3, 3)
    pivot, products = last_pivot(tenths)
    assert 2e-17 < pivot < 5e-16 and products > 0.1
    for scale in (1e-12, 1, 1e12):
        assert raises(gaussian.gaussian_elimination, scale * tenths, np.ones(3))
    close(gaussian.solve_gaussian_elimination(np.eye(1), np.array([1.23456789e-9])) * 1e9, [1.23456789], 8)

    n = 60
    W = np.eye(n) - np.tril(np.ones((n, n)), -1)
    W[:, -1] = 1
    x = np.random.default_rng(0).uniform(-1, 1, n)
    close(np.abs(gaussian.gaussian_elimination(W, W @ x) - x).max(), 0.88, 2)
    close(np.linalg.cond(W), 27, 0)
    assert np.abs(lu.lu_decomposition(W)[2]).max() == 2.0 ** (n - 1)


def check_lu_decomposition():
    A = np.array([[2.0, 3, -4], [3, -3, 2], [-2, 6, -1]])
    L = np.array([[1, 0, 0], [1.5, 1, 0], [-1, -1.2, 1]])
    U = np.array([[2, 3, -4], [0, -7.5, 8], [0, 0, 4.6]])
    close(L @ U, A, 12)
    b = np.array([1.0, -2, 3])
    close(np.linalg.solve(L, b), [1, -3.5, -0.2], 12)
    P, Lp, Up = lu.lu_decomposition(A)
    x = lu.solve_lu(P, Lp, Up, b)
    close(x, [-0.217391, 0.420290, -0.043478], 6)
    close(x, [-5 / 23, 29 / 69, -1 / 23], 12)
    close(np.linalg.solve(L, [1, 2, 3]), [1, 0.5, 4.6], 12)
    close(lu.solve_lu(P, Lp, Up, np.array([1.0, 2, 3])), [1, 1, 1], 12)
    assert_array_equal(P, np.eye(3)[[1, 0, 2]])
    close(np.diag(Up), [3, 5, 4.6], 12)
    assert np.abs(Lp).max() == 1
    close(np.linalg.det(A), -69, 10)
    close(2 * -7.5 * 4.6, -69, 10)

    f, s = factor_cost(1000), solve_cost(1000)
    close(100 * (f + s) / (f + 100 * s), 77, 0)
    k = np.arange(1, 10001)
    assert np.all(2 * 1000**3 + k * s > f + k * s)
    close(2 * 1000**3 / f, 3, 1)

    R = np.random.default_rng(0).normal(size=(50, 50))
    _, L, U = lu.lu_decomposition(R)
    assert not np.tril(U, -1).any() and not np.triu(L, 1).any()

    n = 16
    arrow = n * np.eye(n)
    arrow[0, 1:] = arrow[1:, 0] = 1
    for M, nonzeros in ((arrow, 256), (arrow[::-1, ::-1], 46)):
        _, L, U = lu.lu_decomposition(M)
        assert np.count_nonzero(M) == 46
        assert np.count_nonzero(np.tril(L, -1) + np.triu(U)) == nonzeros


def check_inverse_matrix():
    A = np.array([[4.0, 7], [2, 6]])
    B = inverse.inverse_matrix(A)
    close(B, [[0.6, -0.7], [-0.2, 0.4]], 12)
    close([np.linalg.det(A), np.linalg.det(B)], [10, 0.1], 12)
    close(B @ [1, 3], [-1.5, 1], 12)
    close(factorial(20) / 1e18, 2.4, 1)
    close(factorial(20) / 1e9 / (365.25 * 86400), 77, 0)
    assert factor_cost(20) < 10_000

    # same experiment as the plot, at kappa = 1e10
    rng, n, trials = np.random.default_rng(0), 30, []
    for kappa in 10.0 ** np.arange(0, 11):
        trials = []
        for _ in range(20):
            Q1, Q2 = (np.linalg.qr(rng.normal(size=(n, n)))[0] for _ in range(2))
            M = Q1 * np.logspace(0, -np.log10(kappa), n) @ Q2
            x = rng.normal(size=n)
            b = M @ x
            answers = lu.solve_lu(*lu.lu_decomposition(M), b), inverse.inverse_matrix(M) @ b
            trials.append([np.linalg.norm(b - M @ y) / np.linalg.norm(b) for y in answers])
    direct, inverted = np.median(trials, axis=0)
    close(inverted * 1e8, 4, 0)
    assert direct < 1e-15 and inverted / direct > 1e8

    T, _ = rod(30)
    assert np.count_nonzero(T) == 88 and np.count_nonzero(inverse.inverse_matrix(T)) == 900
    close([3e6 * 8 / 1e6, 1e12 * 8 / 1e12], [24, 8], 0)
    assert_allclose(np.linalg.det(0.1 * np.eye(100)), 1e-100)
    # n stages, n rows, n columns in the window, a multiplication and a subtraction each
    n = 1000
    close((n * (n - 1) * 2 * n + n * n) / n**3, 2, 2)


def check_jacobi_method():
    A, b = np.array([[2.0, -1], [1, 3]]), np.array([5.0, 7])
    path, error = run(jacobi_method, A, b, sweeps=7)
    close(np.linalg.solve(A, b), [22 / 7, 9 / 7], 12)
    close([22 / 7, 9 / 7], [3.142857, 1.285714], 6)
    close(path[:7], [[0, 0], [2.5, 2.3333], [3.6667, 1.5], [3.25, 1.1111],
                     [3.0556, 1.25], [3.125, 1.3148], [3.1574, 1.2917]], 4)
    close(error[:7], [3.142857, 1.047619, 0.523810, 0.174603, 0.087302, 0.029101, 0.014550], 6)
    close(error[:5] / error[2:7], 6, 8)
    close(error[:6] / error[1:7], [3, 2, 3, 2, 3, 2], 8)
    error = stops_after(jacobi_method, A, b, 21)[1]
    close([error * 1e8, error / (22 / 7) * 1e9], [1.7, 5.5], 1)
    T = iteration_matrix(A, jacobi_method)
    close(T, [[0, 1 / 2], [-1 / 3, 0]], 12)
    close(T @ T, -np.eye(2) / 6, 12)
    close(spectral_radius(T), 0.408, 3)
    close(spectral_radius(iteration_matrix(A[::-1], jacobi_method)), 2.449, 3)
    close(run(jacobi_method, A[::-1], b[::-1], sweeps=3)[0], [[0, 0], [7, -5], [22, 9], [-20, 39]], 10)

    for n, rho, per_digit in ((20, 0.98883, 205), (100, 0.99952, 4759)):
        close(np.cos(np.pi / (n + 1)), rho, 5)
        close(spectral_radius(iteration_matrix(rod(n)[0], jacobi_method)), rho, 5)
        close(-1 / np.log10(np.cos(np.pi / (n + 1))), per_digit, 0)
    path, _ = run(jacobi_method, *rod(20), sweeps=5)
    assert np.all(path[5][:5] > 0) and np.all(path[5][5:] == 0)
    path, error = run(jacobi_method, *rod(100), tol=1e-8)
    assert len(path) - 1 == 32313
    close(error[-1] * 1e5, 1.0, 1)
    x, error = stops_after(jacobi_method, *rod(100), 38557)
    close([error * 1e7, error / x.max() * 1e9], [5.0, 5.1], 1)
    A, b = rod(100)
    close(np.abs(x - jacobi_method(A, b, x0=x, epsilon=np.inf)).max() * 1e10, 4.9, 1)
    assert raises(jacobi_method, *rod(100))

    S = np.full((3, 3), 0.9) + 0.1 * np.eye(3)
    close(np.linalg.eigvalsh(S), [0.1, 0.1, 2.8], 10)
    close(np.sort(np.linalg.eigvalsh(np.eye(3) - S)), [-1.8, 0.9, 0.9], 10)


def check_gauss_seidel():
    A, b = np.array([[5.0, -1], [7, 8]]), np.array([6.0, 20])
    path, error = run(gauss_seidel, A, b, sweeps=5)
    close(np.linalg.solve(A, b), [68 / 47, 58 / 47], 12)
    close([68 / 47, 58 / 47], [1.446809, 1.234043], 6)
    close(path, [[0, 0], [1.2, 1.45], [1.49, 1.19625], [1.43925, 1.240656],
                 [1.448131, 1.232885], [1.446577, 1.234245]], 6)
    close(error, [1.446809, 0.246809, 0.043191, 0.007559, 0.001323, 0.000231], 6)
    close(error[2:] / error[1:-1], 0.175, 8)
    jacobi = run(jacobi_method, A, b, sweeps=5)[1]
    close(jacobi, [1.446809, 1.265957, 0.253191, 0.221543, 0.044309, 0.038770], 6)
    close(jacobi[2:] / jacobi[:-2], 0.175, 8)
    close(iteration_matrix(A, gauss_seidel), [[0, 1 / 5], [0, -7 / 40]], 12)
    close(spectral_radius(iteration_matrix(A, jacobi_method)) ** 2, 0.175, 10)

    A, b = rod(20)
    rho = [spectral_radius(iteration_matrix(A, m)) for m in (jacobi_method, gauss_seidel)]
    close(rho, [0.98883, 0.97779], 5)
    close(rho[0] ** 2, rho[1], 8)
    close(-1 / np.log10(rho), [205, 103], 0)
    close(stops_after(gauss_seidel, A, b, 798)[1] * 1e7, 9.4, 1)

    S = np.full((3, 3), 0.9) + 0.1 * np.eye(3)
    close(spectral_radius(iteration_matrix(S, jacobi_method)), 1.8, 10)
    close(spectral_radius(iteration_matrix(S, gauss_seidel)), 0.854, 3)
    O = np.array([[1.0, 2, -2], [1, 1, 1], [2, 2, 1]])
    assert_array_equal(np.linalg.matrix_power(iteration_matrix(O, jacobi_method), 3), np.zeros((3, 3)))
    close(spectral_radius(iteration_matrix(O, gauss_seidel)), 2, 6)
    error = run(jacobi_method, O, O @ np.ones(3), sweeps=3)[1]
    assert error[3] == 0 and error[2] > 0


def check_systems_of_equations():
    def norm(M):
        return np.linalg.norm(M, np.inf)

    solve = gaussian.gaussian_elimination
    close(solve(np.array([[2.0, 1], [1, 3]]), np.array([5.0, 5])), [2, 1], 12)
    good, bad = np.array([[1.0, 1], [1, -1]]), np.array([[1.0, 1], [1, 1.1]])
    close(solve(good, np.array([2, 0.0])), [1, 1], 10)
    close(solve(good, np.array([2, -0.1])), [0.95, 1.05], 10)
    close(solve(bad, np.array([2, 2.1])), [1, 1], 10)
    close(solve(bad, np.array([2, 2.0])), [2, 0], 10)
    close(np.linalg.inv(bad), [[11, -10], [-10, 10]], 8)
    close([norm(bad), norm(np.linalg.inv(bad)), np.linalg.cond(bad, np.inf)], [2.1, 21, 44.1], 8)
    close(np.linalg.cond(good, np.inf), 2, 10)
    close(100 * 0.1 / 2.1, 4.8, 1)
    close(1 / (0.1 / 2.1), 21, 8)
    close(np.array([2, 2.1]) - bad @ [2, 0], [0, 0.1], 12)
    eta = 1e-8
    close((2 + eta) ** 2 / eta / 1e8, 4, 4)

    n = 50
    A = 2.1 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    b = np.full(n, 2.0)
    b[[0, -1]] += 100
    r, i = np.arccosh(1.05), np.arange(1, n + 1) - (n + 1) / 2
    exact = 20 + 80 * np.cosh(r * i) / np.cosh(r * (n + 1) / 2)
    close(exact.min(), 20.1, 1)
    for x in (solve(A, b), lu.solve_lu(*lu.lu_decomposition(A), b), inverse.solve_inverse_matrix(A, b)):
        assert 1e-14 < np.abs(x - exact).max() < 1e-13
    assert factor_cost(n) + solve_cost(n) == 87_025 and solve_cost(n) == 4950
    assert 2 * n**3 + solve_cost(n) == 254_950
    for method, sweeps, work, middle in ((gauss_seidel, 174, 861_300, 17.0), (jacobi_method, 340, 1_683_000, 12.5)):
        path, error = run(method, A, b, sweeps=400, exact=exact)
        assert np.argmax(error < 1e-6) == sweeps and sweeps * solve_cost(n) == work
        close(path[20][n // 2], middle, 1)
    close(861_300 / 87_025, 10, 0)
    assert 174 * 5 * n == 43_500
    close(43_500 / 87_025, 0.5, 2)
    assert 5 * (n - 1) + 2 * (n - 1) + n == 393  # tridiagonal elimination, then substitution
    close(7e6 * 8 / 1e6, 56, 0)


if __name__ == "__main__":
    for name, check in list(globals().items()):
        if name.startswith("check_"):
            check()
            print(f"{name[6:]}: ok")
