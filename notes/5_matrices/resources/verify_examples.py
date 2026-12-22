"""Recompute every number quoted in the matrix notes.

Run: python notes/5_matrices/resources/verify_examples.py
"""

import sys
from math import factorial
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import hessenberg

HERE = Path(__file__).resolve()
for folder in (HERE.parents[3] / "src" / "5_matrices").glob("*/implementation"):
    sys.path.insert(0, str(folder))
sys.path.insert(0, str(HERE.parent))

import plot_qr_method as qr_plots
import plot_singular_value_decomposition as svd_plots
from eigen_value_decomposition import eigen_decomposition_full, eigen_decomposition_real_full
from eigenvalues_and_eigenvectors import (
    characteristic_polynomial,
    find_eigenvalues,
    find_eigenvectors,
)
from inverse_power_method import inverse_power_method
from power_method import power_method
from qr_method import _shifted_qr_step, _wilkinson_shift, qr_algorithm, qr_algorithm_with_shifts
from singular_value_decomposition import (
    singular_value_decomposition,
    singular_value_decomposition_reduced,
)


def close(actual, quoted, digits):
    """Assert that ``quoted`` is ``actual`` rounded to ``digits`` decimals."""
    assert_allclose(actual, quoted, rtol=0, atol=0.5001 * 10.0**-digits)


def fails(function, *args):
    try:
        function(*args)
    except ValueError:
        return True
    return False


def unit(x):
    return x / np.linalg.norm(x)


def qr_step_count(method, M):
    """The smallest iteration limit with which ``method`` succeeds."""
    count = 0
    while fails(lambda: method(M, max_iterations=count)):
        count += 1
    return count


def rayleigh(M, x):
    return x @ M @ x / (x @ x)


def qr_step(M):
    Q, R = np.linalg.qr(M)
    return R @ Q


def check_eigenvalues_and_eigenvectors():
    A = np.array([[4.0, 1], [2, 3]])
    close(np.sort(find_eigenvalues(A)), [2, 5], 10)
    close(characteristic_polynomial(A), [1, -7, 10], 12)
    h = np.array([[1.0, 2, 3], [4, 5, 6], [0, 7, 8]])
    p1 = np.array([1, -h[0, 0]])
    p2 = np.polysub(np.polymul([1, -h[1, 1]], p1), [h[0, 1] * h[1, 0]])
    p3 = np.polysub(np.polymul([1, -h[2, 2]], p2), h[1, 2] * h[2, 1] * p1)
    p3 = np.polysub(p3, [h[0, 2] * h[1, 0] * h[2, 1]])
    close(p3, np.poly(h), 9)
    close(characteristic_polynomial(h), p3, 9)
    close(A @ [1, 1], [5, 5], 12)
    close(A @ [1, -2], [2, -4], 12)
    close([np.trace(A), np.linalg.det(A)], [7, 10], 10)
    close(np.degrees(np.arctan2(2, -1)), 116.6, 1)
    t = np.radians(np.linspace(0, 180, 18001))
    x = np.array([np.cos(t), np.sin(t)])
    y = A @ x
    turn = np.degrees(np.arctan2(x[0] * y[1] - x[1] * y[0], (x * y).sum(0)))
    close(abs(turn).max(), 35, 0)
    assert np.sum(np.diff(np.sign(turn[1:-1])) != 0) == 2
    close(np.sort_complex(find_eigenvalues(np.array([[0.0, -1], [1, 0]]))), [-1j, 1j], 10)
    J = np.array([[3.0, 1], [0, 3]])
    assert np.linalg.matrix_rank(find_eigenvectors(J), tol=1e-6) == 1

    def poly_error(n):
        exact = np.arange(1, n + 1.0)
        return abs(np.sort(find_eigenvalues(np.diag(exact))) - exact).max()

    close(poly_error(10) * 1e9, 2, 0)
    close(poly_error(15) * 1e5, 2, 0)
    close(poly_error(20), 0.1, 1)
    assert abs(find_eigenvalues(np.diag(np.arange(1, 26.0))).imag).max() > 3
    close(factorial(25) / 1e25, 1.6, 1)
    v = np.array([1, 1]) / np.sqrt(2)
    close(A @ v, [3.5355, 3.5355], 4)
    close(4.9 * v, [3.4648, 3.4648], 4)
    close(np.linalg.norm(A @ v - 4.9 * v), 0.1, 10)


def check_eigen_value_decomposition():
    A = np.array([[4.0, 1], [2, 3]])
    P, D = np.array([[1.0, -1], [1, 2]]), np.diag([5.0, 2])
    P_inv = np.array([[2, 1], [-1, 1]]) / 3
    close(P @ D @ P_inv, A, 12)
    e1 = np.array([1.0, 0])
    close(P_inv @ e1, [0.667, -0.333], 3)
    close(D @ P_inv @ e1, [3.333, -0.667], 3)

    T = np.array([[0.9, 0.5], [0.1, 0.5]])
    close(np.sort(np.linalg.eigvals(T)), [0.4, 1], 12)
    s = np.array([0.0, 1])
    for k, (p, d) in enumerate([(0, 0.8333), (0.5, 0.3333), (0.7, 0.1333), (0.78, 0.0533),
                                (0.812, 0.0213), (0.8248, 0.0085)]):
        close(s[0], p, 10)
        close(5 / 6 - 5 / 6 * 0.4**k, p, 10)
        close(abs(s[0] - 5 / 6), d, 4)
        s = T @ s

    J = np.array([[1.0, 1], [0, 1]])
    values, P = np.linalg.eig(J)
    D = np.diag(values)
    close(P @ D @ np.linalg.inv(P), np.eye(2), 10)
    assert abs(J @ P - P @ D).max() < 1e-15
    close(np.linalg.cond(P) / 1e15, 9, 0)
    assert fails(eigen_decomposition_full, J)
    eps = np.finfo(float).eps
    values, P = np.linalg.eig(np.array([[1, 1], [eps, 1]]))
    close(abs(values - 1) / np.sqrt(eps), [1, 1], 6)
    close([np.linalg.cond(P) / 1e7, 1e-7 / np.sqrt(eps)], [7, 7], 0)

    S, N = np.array([[1.5, 0.5], [0.5, 1.5]]), np.array([[1.0, 100], [0, 2]])
    close(np.linalg.eigvalsh(S), [1, 2], 12)
    close(np.linalg.cond(np.linalg.eig(N)[1]), 200, 0)
    assert np.degrees(np.arctan2(1, 100)) < 1
    changed = N.copy()
    changed[1, 0] = 0.01
    close(np.sort(np.linalg.eigvals(changed)), [0.382, 2.618], 3)
    changed[1, 0] = -0.01
    close(np.sort_complex(np.linalg.eigvals(changed)), [1.5 - 0.866j, 1.5 + 0.866j], 3)
    P, D, P_inv = eigen_decomposition_real_full(S)
    close(P_inv, P.T, 12)
    assert fails(eigen_decomposition_real_full, N)


def check_power_method():
    A = np.array([[2.0, 1], [1, 3]])
    low, high = np.linalg.eigvalsh(A)
    close([low, high], [1.381966, 3.618034], 6)
    close([low / high, (low / high) ** 2], [0.381966, 0.1459], 6 - 2)
    close(low / high, 0.381966, 6)
    v1 = abs(np.linalg.eigh(A)[1][:, 1])
    x = np.array([1.0, 0])
    for power in ([1, 0], [2, 1], [5, 5], [15, 20], [50, 75]):
        close(x, unit(np.array(power)), 10)
        x = unit(A @ x)
    x, stretches = np.array([1.0, 0]), []
    for row in [
        (1.0, 0.0, 58.283, 2.0, 1.618034),
        (0.8944, 0.4472, 31.717, 3.0, 0.618034),
        (0.7071, 0.7071, 13.283, 3.5, 0.118034),
        (0.6, 0.8, 5.152, 3.6, 0.018034),
        (0.5547, 0.8321, 1.973, 3.615385, 0.002649),
        (0.5369, 0.8437, 0.754, 3.617647, 0.000387),
        (0.5300, 0.8480, 0.288, 3.617978, 0.000056),
    ]:
        rho = rayleigh(A, x)
        angle = np.arccos(x @ v1)
        close(x, row[:2], 4)
        close(np.degrees(angle), row[2], 3)
        close([rho, high - rho], row[3:], 6)
        close(high - rho, (high - low) * np.sin(angle) ** 2, 10)
        stretches.append(np.linalg.norm(A @ x))
        x = unit(A @ x)
    close(stretches[:3], [2.2361, 3.1623, 3.5355], 4)
    assert (high - 3.6) / high < 0.005
    close(1 / np.log10(1 / np.array([0.5, 0.9, 0.99])), [3.3, 21.9, 229.1], 1)

    B = np.array([[2.0, -1], [-1, 2]])
    close(np.linalg.eigvalsh(B), [1, 3], 12)
    close(power_method(B, x0=np.ones(2))[0], 1, 12)
    close(power_method(B)[0], 3, 12)
    assert fails(power_method, np.array([[0.0, -1], [1, 0]]))
    assert fails(power_method, np.diag([1.0, -1.0]))
    close(power_method(np.diag([1.0, -1.0]) + 0.5 * np.eye(2))[0] - 0.5, 1, 12)
    G, x = np.diag([1, 0.9999]), unit(np.ones(2))
    close(rayleigh(G, x), 0.99995, 10)
    close((rayleigh(G, unit(G @ x)) - rayleigh(G, x)) * 1e9, 5, 0)
    close(np.linalg.norm(G @ x - rayleigh(G, x) * x) * 1e5, 5, 2)
    assert fails(power_method, G)

    inverse = np.linalg.inv(A - np.eye(2))
    close(inverse, [[2, -1], [-1, 1]], 12)
    x = np.array([1.0, 0])
    for vector, quotient in (([2, -1], 7 / 5), ([5, -3], 47 / 34), ([13, -8], 322 / 233)):
        x = inverse @ x
        close(x, vector, 10)
        close(rayleigh(A, x), quotient, 12)
    close([47 / 34, 322 / 233], [1.382353, 1.381974], 6)
    factor = (low - 1) / (high - 1)
    close([factor, factor**2], [0.1459, 0.0213], 4)
    assert -np.log10(factor**2) > 1.5
    close(inverse_power_method(A, shift=1.0, x0=np.array([1.0, 0]))[0], low, 6)
    K = 2 * np.eye(3) - np.eye(3, k=1) - np.eye(3, k=-1)
    close(np.linalg.eigvalsh(K), [0.586, 2, 3.414], 3)


def check_qr_method():
    A = np.array([[4.0, 1], [2, 3]])
    M, previous = A, None
    for diagonal, below, ratio in [
        ((4, 3), 2, None),
        ((5, 2), 1, 0.5),
        ((5.076923, 1.923077), 0.384615, 0.385),
        ((5.041543, 1.958457), 0.148368, 0.386),
        ((5.018197, 1.981803), 0.058323, 0.393),
        ((5.007521, 1.992479), 0.023157, 0.397),
        ((5.003047, 1.996953), 0.009235, 0.399),
    ]:
        close(np.diag(M), diagonal, 6)
        close(abs(M[1, 0]), below, 6)
        if ratio:
            close(abs(M[1, 0]) / previous, ratio, 3)
        previous, M = abs(M[1, 0]), qr_step(M)
    for _ in range(40):
        M = qr_step(M)
    close(abs(M[0, 1]), 1, 6)
    Q = np.array([[2, -1], [1, 2]]) / np.sqrt(5)
    R = np.array([[2, 1], [0, 1]]) * np.sqrt(5)
    close(Q @ R, A, 12)
    close(R @ Q, [[5, 0], [1, 2]], 12)
    Q = np.array([[3, -1], [1, 3]]) / np.sqrt(10)
    R = np.array([[np.sqrt(10), 0], [0, 0]])
    close(Q @ R, [[3, 0], [1, 0]], 12)
    close(R @ Q + 2 * np.eye(2), [[5, -1], [0, 2]], 12)

    M = qr_plots.test_matrix()
    close(qr_algorithm_with_shifts(M), [1, 2, 4, 7, 11, 16], 6)
    for step in range(1, 31):
        M = qr_step(M)
        if step == 10:
            assert abs(np.tril(M, -4)).max() < 1e-6
    assert abs(np.tril(M, -1)).max() < 1e-3
    H, values = hessenberg(qr_plots.test_matrix()), []
    for _ in range(5):
        values.append(abs(H[-1, -2]))
        H = _shifted_qr_step(H)
    close(values[:2], [1.5, 0.18], 1)
    close(values[1], 0.18, 2)
    close([values[2] * 1e4, values[3] * 1e9], [4.0, 2.0], 1)
    assert values[4] < 1e-19

    C = np.array([[1, -2, 1], [2, 2, 0.5], [0.3, 0.2, 0.5]])
    for method in (qr_algorithm, qr_algorithm_with_shifts):
        close(np.sort_complex(method(C)), [0.4118, 1.5441 - 1.8558j, 1.5441 + 1.8558j], 4)
    assert _wilkinson_shift(np.array([[0.0, 0], [1, 0]])) == 0
    F = np.array([[0.0, 0, 1], [1, 0, 0], [0, 1, 0]])
    roots = [-0.5 - 0.866j, -0.5 + 0.866j, 1]
    close(np.sort_complex(np.linalg.eigvals(F)), roots, 3)
    close(np.sort(abs(np.linalg.eigvals(F) - 0.75)), [0.25, 1.52, 1.52], 2)
    assert fails(qr_algorithm, F)
    assert qr_step_count(qr_algorithm_with_shifts, F) == 13
    close(qr_algorithm_with_shifts(F), roots, 3)
    ordinary = np.array([[4.0, 1, 1], [2, 3, 1], [1, 1, 1]])
    for method in (qr_algorithm, qr_algorithm_with_shifts):
        close(method(1e-9 * ordinary) * 1e9, np.sort(np.linalg.eigvals(ordinary).real), 6)


def check_singular_value_decomposition():
    A = np.array([[3.0, 0], [4, 5]])
    close(A.T @ A, [[25, 20], [20, 25]], 12)
    s = np.diag(singular_value_decomposition(A)[1])
    close(s, [6.7082, 2.2361], 4)
    v1, v2 = np.array([1, 1]) / np.sqrt(2), np.array([1, -1]) / np.sqrt(2)
    u1, u2 = np.array([1, 3]) / np.sqrt(10), np.array([3, -1]) / np.sqrt(10)
    close(A @ v1, s[0] * u1, 12)
    close(A @ v2, s[1] * u2, 12)
    close(s[0] * np.outer(u1, v1), [[1.5, 1.5], [4.5, 4.5]], 12)
    close(s[1] * np.outer(u2, v2), [[1.5, -1.5], [-0.5, 0.5]], 12)
    close(s.prod(), 15, 10)

    image = svd_plots.scene()
    assert image.shape == (120, 120)
    U, S, Vt = singular_value_decomposition_reduced(image)
    s = np.diag(S)
    close([s[0], s[1], s[5]], [75.6, 10.8, 1.5], 1)
    for k, storage, error in ((5, 8, 4.6), (20, 33, 1.7)):
        rest = image - U[:, :k] * s[:k] @ Vt[:k]
        close(np.linalg.norm(rest, 2), s[k], 10)
        close(np.linalg.norm(rest), np.sqrt((s[k:] ** 2).sum()), 10)
        close(100 * np.linalg.norm(rest) / np.linalg.norm(image), error, 1)
        close(100 * 241 * k / 14400, storage, 0)

    close(np.linalg.pinv(np.ones((2, 2))) @ [2, 0], [0.5, 0.5], 12)
    N = np.array([[1, 1], [1, 1.0001]])
    U, S, Vt = singular_value_decomposition(N)
    s = np.diag(S)
    close(s, [2.00005, 0.00005], 5)
    close(s[0] / s[1] / 1e4, 4, 2)
    for b, full, cut in (([2, 2.0001], [1, 1], [0.99998, 1.00003]), ([2, 2.0002], [0, 2], [1, 1.00005])):
        close(np.linalg.solve(N, b), full, 8)
        close(U[:, 0] @ b / s[0] * Vt[0], cut, 5)

    d = 1e-9
    L = np.array([[1, 1], [d, 0], [0, d]])
    assert (L.T @ L == 1).all()
    assert_allclose(singular_value_decomposition(L)[1][1, 1], d, rtol=1e-6)
    nilpotent = np.array([[0.0, 100], [0, 0]])
    close(np.linalg.norm(nilpotent, 2), 100, 10)
    assert not (nilpotent @ nilpotent).any()


def check_matrix_methods():
    A, swap = np.array([[4.0, 1], [2, 3]]), np.array([[0.0, 1], [1, 0]])
    close(np.linalg.det(A), 10, 10)
    close(A @ swap, [[1, 4], [3, 2]], 12)
    close(swap @ A, [[2, 3], [4, 1]], 12)
    assert_allclose(np.linalg.det(0.1 * np.eye(20)), 1e-20)
    close(np.linalg.cond(0.1 * np.eye(20)), 1, 12)
    close(np.linalg.cond(np.array([[1, 1], [1, 1.0001]])) / 1e4, 4, 2)

    n = 10
    K = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    lam = 4 * np.sin(np.arange(1, n + 1) * np.pi / 22) ** 2
    close(lam[[0, -1]], [0.081014, 3.918986], 6)
    close([lam[-1], lam[-2]], [3.9190, 3.6825], 4)
    close([lam[-2] / lam[-1], lam[0] / lam[1]], [0.94, 0.26], 2)

    def steps(M, target):
        x, count = unit(np.arange(1, n + 1.0)), 0
        while abs(rayleigh(K, x) - target) >= 1e-6:
            x, count = unit(M @ x), count + 1
        return count

    assert steps(K, lam[-1]) == 111
    assert steps(np.linalg.inv(K), lam[0]) == 5
    assert steps(np.linalg.inv(K - 0.1 * np.eye(n)), lam[0]) == 3
    trapped, _ = power_method(K, x0=np.ones(n))
    close(trapped, 3.6825, 4)
    close(lam[-1] - trapped, 0.236, 3)
    close(power_method(K)[0], 3.9190, 4)

    assert qr_step_count(qr_algorithm, K) == 158
    assert qr_step_count(qr_algorithm_with_shifts, K) == 19
    close(abs(np.sort(find_eigenvalues(K)) - lam).max() * 1e11, 4, 0)
    assert abs(qr_algorithm(K) - lam).max() < 5e-14
    assert abs(qr_algorithm_with_shifts(K) - lam).max() < 5e-15
    assert abs(np.linalg.eigvalsh(K) - lam).max() < 5e-15
    close(np.sort(np.linalg.svd(K, compute_uv=False)), lam, 10)


if __name__ == "__main__":
    for name, check in list(globals().items()):
        if name.startswith("check_"):
            check()
            print(f"{name[6:]}: ok")
