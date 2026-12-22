"""Recompute every number quoted in the notes on differential equations.

Run: python notes/7_ordinary_differential_equations/resources/verify_examples.py
"""

import sys
from importlib import import_module
from math import factorial
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial
from numpy.testing import assert_allclose
from scipy.integrate import cumulative_trapezoid, solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "src"))
CHAPTER = "7_ordinary_differential_equations"
euler_method = import_module(f"{CHAPTER}.euler.implementation.euler").euler_method
heun_method = import_module(f"{CHAPTER}.heun.implementation.heun").heun_method
runge_kutta_4 = import_module(f"{CHAPTER}.runge_kutta.implementation.runge_kutta").runge_kutta_4
picard_method = import_module(f"{CHAPTER}.picard.implementation.picard").picard_method
pde = import_module(
    f"{CHAPTER}.partial_differential_equations.implementation.partial_differential_equations"
)


def close(actual, quoted, digits):
    """Assert that ``quoted`` is ``actual`` rounded to ``digits`` decimals."""
    assert_allclose(actual, quoted, rtol=0, atol=0.5001 * 10.0**-digits)


def oscillator(t, y):
    return np.array([y[1], -y[0]])


def check_eulers_method():
    def cooling(t, u):
        return -0.1 * (u - 20)

    def exact(t):
        return 20 + 70 * np.exp(-0.1 * np.asarray(t))

    t, u = euler_method(cooling, 0, [90.0], 20, 5)
    close(u, [90, 55, 37.5, 28.75, 24.375], 10)
    close(cooling(t, u)[:4], [-7, -3.5, -1.75, -0.875], 10)
    close(exact(t), [90, 62.46, 45.75, 35.62, 29.47], 2)
    close(u - exact(t), [0, -7.46, -8.25, -6.87, -5.10], 2)

    # local errors and how the first one is carried into the second step
    close(5**2 / 2 * 0.1**2 * 70, 8.75, 10)
    second = 37.5 - (20 + 35 * np.exp(-0.5))
    close(20 + 35 * np.exp(-0.5), 41.23, 2)
    close(second, -3.73, 2)
    close((55 - exact(5)) * np.exp(-0.5), -4.52, 2)
    close((55 - exact(5)) * np.exp(-0.5) + second, 37.5 - exact(10), 10)

    # bounds at t = 20 with h = 5
    close(0.7 / (2 * 0.1) * 5 * (np.exp(2) - 1), 112, 0)
    close(0.7 / 2 * 20 * 5, 35, 10)

    for h, steps, value, error, model in [
        (5, 4, 24.3750, -5.0985, -4.7367),
        (2.5, 8, 27.0079, -2.4656, -2.3684),
        (1.25, 16, 28.2647, -1.2088, -1.1842),
        (0.625, 32, 28.8752, -0.5983, -0.5921),
    ]:
        t, u = euler_method(cooling, 0, [90.0], 20, h)
        assert len(t) == steps + 1
        close(u[-1], value, 4)
        close(u[-1] - exact(20), error, 4)
        close(-h / 2 * 0.1**2 * 20 * 70 * np.exp(-2), model, 4)

    close(euler_method(cooling, 0, [90.0], 45, 15)[1], [90, -15, 37.5, 11.25], 10)
    close(euler_method(cooling, 0, [90.0], 60, 20)[1], [90, -50, 90, -50], 10)
    close(euler_method(cooling, 0, [90.0], 100, 25)[1], [90, -85, 177.5, -216.25, 374.375], 10)

    for h, growth in [(0.1, 6.5), (0.01, 1.21)]:
        _, y = euler_method(oscillator, 0, [1.0, 0.0], 6 * np.pi, h)
        close((y[-1] ** 2).sum(), growth, 1 if h == 0.1 else 2)
    close(np.exp(0.1 * 6 * np.pi), 6.6, 1)


def check_heuns_method():
    def f(t, u):
        return u * (1 - u)

    def exact(t):
        return 1 / (1 + 9 * np.exp(-float(t)))

    def error(method, h, t_end=2):
        return method(f, 0, [0.1], t_end, h)[1][-1] - exact(t_end)

    u = heun_method(f, 0, [0.1], 2, 1)[1]
    close(u, [0.1, 0.22195, 0.42774], 5)
    for n, k1, guess, k2, true in [
        (0, 0.09, 0.19, 0.1539, 0.23197),
        (1, 0.17269, 0.39464, 0.23890, 0.45085),
    ]:
        close(f(0, u[n]), k1, 5)
        close(u[n] + f(0, u[n]), guess, 5)
        close(f(0, u[n] + f(0, u[n])), k2, 5)
        close(exact(n + 1), true, 5)
    close(0.19 - exact(1), -0.0420, 4)
    close(0.22195 - exact(1), -0.0100, 4)

    for h, e, e_ratio, d, d_ratio in [
        (1, -0.10695, None, -0.023110, None),
        (0.5, -0.05904, 1.8, -0.007474, 3.1),
        (0.25, -0.03062, 1.9, -0.002133, 3.5),
        (0.125, -0.01551, 2.0, -0.000571, 3.7),
        (0.0625, -0.00780, 2.0, -0.000148, 3.9),
    ]:
        close(error(euler_method, h), e, 5)
        close(error(heun_method, h), d, 6)
        if e_ratio:
            close(error(euler_method, 2 * h) / error(euler_method, h), e_ratio, 1)
            close(error(heun_method, 2 * h) / error(heun_method, h), d_ratio, 1)

    for h, local in [(1, -0.01002), (0.5, -0.00133), (0.25, -0.00017)]:
        close(error(heun_method, h, h), local, 5)
    close(0.1 + f(0, 0.1 + 0.5 * 0.09), 0.223975, 6)  # explicit midpoint

    # equal cost: 64 evaluations, and cost of an error below 1e-4
    close(error(euler_method, 2 / 64) / error(heun_method, 2 / 32), 26, 0)
    assert abs(error(euler_method, 2 / 2506)) < 1e-4 < abs(error(euler_method, 2 / 2505))
    assert abs(error(heun_method, 2 / 39)) < 1e-4 < abs(error(heun_method, 2 / 38))

    # stiff example
    def g(t, u):
        return -50 * (u - np.cos(t))

    close(1 - 2.1 + 2.1**2 / 2, 1.105, 3)
    close(1 - 1.8 + 1.8**2 / 2, 0.820, 3)
    close(heun_method(g, 0, [0.0], 1.512, 0.042)[1][-1], -36.6, 1)
    close(50 / 2501 * (50 * np.cos(1.512) + np.sin(1.512)), 0.079, 3)

    y = heun_method(oscillator, 0, [1.0, 0.0], 6 * np.pi, 0.1)[1]
    close(100 * ((y[-1] ** 2).sum() - 1), 0.47, 2)


def check_runge_kutta():
    def f(t, u):
        return t * u

    exact = np.exp(0.5)
    close(exact, 1.648721, 6)
    k1 = f(0, 1)
    k2 = f(0.5, 1 + 0.5 * k1)
    k3 = f(0.5, 1 + 0.5 * k2)
    k4 = f(1, 1 + k3)
    close([k1, k2, k3, k4], [0, 0.5, 0.625, 1.625], 12)
    close(1 - exact, -0.65, 2)  # Euler with h = 1

    previous = None
    for h, value, error, ratio in [
        (1, 1.6458333333, -2.89e-3, None),
        (0.5, 1.6485277017, -1.94e-4, 14.9),
        (0.25, 1.6487097361, -1.15e-5, 16.8),
        (0.125, 1.6487206103, -6.60e-7, 17.5),
        (0.0625, 1.6487212322, -3.85e-8, 17.2),
    ]:
        u = runge_kutta_4(f, 0, [1.0], 1, h)[1][-1]
        close(u, value, 10)
        assert_allclose(u - exact, error, rtol=5e-3)
        if ratio:
            close(previous / (u - exact), ratio, 1)
        previous = u - exact

    # all eight order conditions
    A = np.zeros((4, 4))
    A[1, 0] = A[2, 1] = 0.5
    A[3, 2] = 1
    b, c = np.array([1, 2, 2, 1]) / 6, A.sum(axis=1)
    close(A @ c, [0, 0, 0.25, 0.5], 14)
    close(
        [b.sum(), b @ c, b @ c**2, b @ A @ c, b @ c**3, b @ (c * (A @ c)), b @ A @ c**2, b @ A @ A @ c],
        [1, 1 / 2, 1 / 3, 1 / 6, 1 / 4, 1 / 8, 1 / 12, 1 / 24], 14)

    for method, stages, error in [(euler_method, 1, 1.7e-2), (heun_method, 2, 7.2e-5),
                                  (runge_kutta_4, 4, 3.8e-8)]:
        u = method(f, 0, [1.0], 1, stages / 64)[1][-1]
        assert_allclose(abs(u - exact), error, rtol=0.02)

    # step doubling
    full, halves = (runge_kutta_4(f, 0, [1.0], 1, h)[1][-1] for h in (1, 0.5))
    estimate = (halves - full) / 15
    close([full, halves], [1.6458333, 1.6485277], 7)
    close(estimate * 1e4, 1.80, 2)
    close((exact - halves) * 1e4, 1.94, 2)
    assert abs(estimate / (exact - halves) - 1) < 0.08
    close((1e-6 / estimate) ** 0.2, 0.354, 3)
    close(0.9 * (1e-6 / estimate) ** 0.2, 0.319, 3)

    # stability
    def R(z):
        return 1 + z + z**2 / 2 + z**3 / 6 + z**4 / 24

    assert R(-2.785) < 1 < R(-2.786)
    close(abs(R(1j * 2 * np.sqrt(2))), 1, 12)
    assert abs(R(2.8j)) < 1 < abs(R(2.86j))
    close(abs(R(0.7j)) ** 2, 1 - 0.7**6 / 72 + 0.7**8 / 576, 14)
    close(2.785 / 50, 0.0557, 4)
    close(1.5 / 26, 0.0577, 4)
    close(1.5 / 26 / 0.05, 1.15, 2)
    close(R(-75 / 26), 1.16, 2)

    def g(t, u):
        return -50 * (u - np.cos(t))

    close(runge_kutta_4(g, 0, [0.0], 1.5, 1.5 / 26)[1][-1], -47.9, 1)
    close(50 / 2501 * (50 * np.cos(1.5) + np.sin(1.5)), 0.09, 2)

    end = [m(oscillator, 0, [1.0, 0.0], 400 * np.pi, 0.1)[1][-1] for m in (heun_method, runge_kutta_4)]
    close(100 * ((end[0] ** 2).sum() - 1), 37, 0)
    close(100 * (1 - (end[1] ** 2).sum()), 0.017, 3)


def check_picards_method():
    def exact(t):
        return 2 * np.exp(t) - t - 1

    y = Polynomial([1.0])
    coefficients = [[1], [1, 1, 1 / 2], [1, 1, 1, 1 / 6], [1, 1, 1, 1 / 3, 1 / 24]]
    for n, value, error, bound in [
        (0, 1, 2.436564, 2.436564),
        (1, 2.5, 0.936564, 2.436564),
        (2, 3.166667, 0.269897, 1.218282),
        (3, 3.375, 0.061564, 0.406094),
        (4, 3.425, 0.011564, 0.101523),
        (5, 3.434722, 0.001841, 0.020305),
    ]:
        if n < 4:
            close(y.coef, coefficients[n], 12)
        close(y(1), value, 6)
        close(exact(1) - y(1), error, 6)
        close((exact(1) - 1) / factorial(n), bound, 6)
        y = 1 + (Polynomial([0.0, 1.0]) + y).integ()
    close(exact(1), 3.436564, 6)

    # y' = y^2: guaranteed interval and iterates beyond the blow-up
    b = np.linspace(0, 10, 100001)
    close((b / (1 + b) ** 2).max(), 0.25, 10)
    y, values = Polynomial([1.0]), []
    for _ in range(6):
        y = 1 + (y * y).integ()
        values.append(y(1.2))
    close(values[2:4], [7.97, 15.95], 2)
    close(values[4:], [36.7, 110.4], 1)

    # y' = sqrt(y) from y0 = t
    c, p, powers = 1.0, 1.0, []
    for _ in range(60):
        powers.append(p)
        c, p = np.sqrt(c) / (p / 2 + 1), p / 2 + 1
    close(powers[:4], [1, 1.5, 1.75, 1.875], 12)
    close([c, p], [0.25, 2], 10)

    # whole-function iteration on a grid
    for m, floor in [(10, 4.5e-3), (40, 2.8e-4), (160, 1.8e-5)]:
        t = np.linspace(0, 1, m + 1)
        y = np.ones_like(t)
        for _ in range(30):
            y = 1 + cumulative_trapezoid(t + y, t, initial=0)
        assert_allclose(np.max(np.abs(y - exact(t))), floor, rtol=0.02)

    # inner iteration of picard_method
    v, inner = 1.0, []
    for _ in range(40):
        v = 1 + 0.5 * (0.25 + (1 + v) / 2)
        inner.append(v)
    close(inner[:4], [1.625, 1.78125, 1.820313, 1.830078], 6)
    close(np.diff(inner[:5])[1:] / np.diff(inner[:5])[:-1], 0.25, 12)
    close(inner[-1], 1.833333, 6)
    close(picard_method(lambda t, y: t + y, 0, [1.0], 0.5, 0.5, tol=1e-12)[1][-1], 1.833333, 6)
    close(exact(0.5), 1.797443, 6)

    calls = [0]

    def g(t, y):
        calls[0] += 1
        return -50 * (y - np.cos(t))

    picard_method(g, 0, [0.0], 0.01, 0.01)
    assert calls[0] == 12
    calls[0] = 0
    t, _ = picard_method(g, 0, [0.0], 1.5, 0.036)
    close(calls[0] / (len(t) - 1), 104, 0)
    try:
        picard_method(g, 0, [0.0], 1.5, 0.042)
    except ValueError:
        pass
    else:
        raise AssertionError("hL/2 = 1.05 should not converge")
    y = picard_method(oscillator, 0, [1.0, 0.0], 6 * np.pi, 0.1, tol=1e-13)[1]
    close((y[-1] ** 2).sum(), 1, 11)


def check_partial_differential_equations():
    def ftcs(u, r, steps):  # no stability check, unlike the repository function
        u = np.array(u, dtype=float)
        for _ in range(steps):
            u[1:-1] = u[1:-1] + r * (u[2:] - 2 * u[1:-1] + u[:-2])
        return u

    spot = [0, 0, 100, 0, 0]
    close(ftcs(spot, 0.25, 1), [0, 25, 50, 25, 0], 12)
    close(ftcs(spot, 0.25, 2), [0, 25, 37.5, 25, 0], 12)
    close(ftcs(spot, 0.25, 3), [0, 21.875, 31.25, 21.875, 0], 12)
    close(ftcs(spot, 1, 1), [0, 100, -100, 100, 0], 12)
    close(ftcs(spot, 1, 2), [0, -200, 300, -200, 0], 12)
    close(ftcs(spot, 1, 3), [0, 500, -700, 500, 0], 12)

    arch = np.sin(np.pi * np.linspace(0, 1, 5))
    close(arch[1], 0.7071, 4)
    close(ftcs(arch, 0.25, 1)[2], 0.853553, 6)
    close(np.exp(-np.pi**2 / 64), 0.857090, 6)
    close(np.exp(-np.pi**2 / 64) - 0.853553, 0.0035, 4)

    x = np.linspace(0, 1, 41)
    block = np.where(np.abs(x - 0.5) < 0.13, 100.0, 0.0)
    assert_allclose(ftcs(block, 0.52, 100).max(), 7600, rtol=0.01)
    close(0.52 / 0.48, 1.08, 2)

    def heat(solver, cells, dt):
        x = np.linspace(0, 1, cells + 1)
        u = solver(np.sin(np.pi * x), x, 0.1, dt, 1.0)[2][-1]
        return u, np.max(np.abs(u - np.exp(-np.pi**2 * 0.1) * np.sin(np.pi * x)))

    for r, errors in [
        (1 / 2, (6.16e-3, 1.52e-3, 3.79e-4)),
        (1 / 4, (1.52e-3, 3.79e-4, 9.46e-5)),
        (1 / 6, (6.69e-6, 4.16e-7, 2.59e-8)),
    ]:
        for cells, error in zip((10, 20, 40), errors):
            assert_allclose(heat(pde.heat_equation_explicit, cells, r / cells**2)[1], error, rtol=5e-3)
    close(np.exp(-np.pi**2 * 0.1), 0.3727, 4)
    for dt, height in [(0.001, 0.3747), (0.01, 0.3903), (0.05, 0.4485)]:
        close(heat(pde.heat_equation_implicit, 40, dt)[0].max(), height, 4)
    close(0.4485 / 0.3727, 1.20, 2)

    # waves: exact at Courant number 1, growth of the zigzag at 1.05
    x = np.linspace(0, 1, 101)
    pulse = np.exp(-(((x - 0.5) / 0.02) ** 2))
    pulse[[0, -1]] = 0
    u = pde.wave_equation_explicit(pulse, 0 * x, x, 0.3, 0.01, 1.0)[2][-1]
    true = 0.5 * sum(np.exp(-(((x - c) / 0.02) ** 2)) for c in (0.2, 0.8))
    close(u, true, 12)
    b = 1 - 2 * 1.05**2
    close(abs(b - np.sqrt(b**2 - 1)), 1.9, 1)

    def plate(n, **options):
        def edge(X, Y):
            return np.where((Y == 1) & (X > 0) & (X < 1), 100.0, 0.0)

        return pde.laplace_equation_2d(n, n, (0, 1), (0, 1), edge, **options)[2][n // 2, n // 2]

    close(plate(3), 25, 10)
    close(plate(21, tol=1e-9), 25, 5)
    try:
        plate(21, max_iter=20)
    except ValueError:
        pass
    else:
        raise AssertionError("20 sweeps should not be enough")
    close(plate(21, tol=1e-3), 21.1, 1)
    u = np.zeros((21, 21))  # the bare sweeps, to see the unfinished field
    u[1:-1, -1] = 100
    for _ in range(20):
        for i in range(1, 20):
            for j in range(1, 20):
                u[i, j] = (u[i + 1, j] + u[i - 1, j] + u[i, j + 1] + u[i, j - 1]) / 4
    close(u[10, 10], 1.1, 1)


def check_ordinary_differential_equations():
    methods = [(euler_method, 1), (heun_method, 2), (runge_kutta_4, 4)]

    def spring(t, y):
        return np.array([y[1], -y[0] - 0.2 * y[1]])

    def exact(t):
        w = np.sqrt(0.99)
        return np.exp(-0.1 * t) * (np.cos(w * t) + 0.1 / w * np.sin(w * t))

    close(exact(0.5), 0.88155, 5)
    for (method, _), x in zip(methods, (1, 0.875, 0.88167)):
        close(method(spring, 0, [1.0, 0.0], 0.5, 0.5)[1][-1, 0], x, 5)

    def error(method, stages, evaluations):
        t, y = method(spring, 0, [1.0, 0.0], 20, 20 * stages / evaluations)
        return np.max(np.abs(y[:, 0] - exact(t)))

    for evaluations, row in [
        (100, (0.85, 0.099, 0.013)),
        (200, (0.25, 0.025, 0.00080)),
        (800, (0.049, 0.0015, 3.1e-6)),
        (3200, (0.012, 9.6e-5, 1.2e-8)),
    ]:
        for (method, stages), quoted in zip(methods, row):
            assert_allclose(error(method, stages, evaluations), quoted, rtol=0.03)
    for (method, stages), factor in zip(methods, (4, 16, 256)):
        assert_allclose(error(method, stages, 800) / error(method, stages, 3200), factor, rtol=0.06)
    close(abs(1 + 0.2 * (-0.1 + 1j * np.sqrt(0.99))), 1, 12)  # Euler neither damps nor grows

    def stiff(t, u):
        return -1000 * (u - np.cos(t))

    explicit, implicit = (solve_ivp(stiff, (0, 10), [0.0], method=m, rtol=1e-4, atol=1e-6)
                          for m in ("RK45", "Radau"))
    assert_allclose([len(explicit.t) - 1, explicit.nfev], [3000, 21000], rtol=0.05)
    assert 15 < len(implicit.t) - 1 < 40 and implicit.nfev < 300  # depends on the SciPy version
    close(0.9 * 32 ** (-1 / 5), 0.45, 12)

    def van_der_pol(t, y):
        return [y[1], 5 * (1 - y[0] ** 2) * y[1] - y[0]]

    s = solve_ivp(van_der_pol, (0, 25), [2, 0], rtol=1e-5, atol=1e-7)
    steps = np.diff(s.t)[s.t[:-1] > 2]
    assert 9 < steps[:-1].max() / steps[:-1].min() < 13

    t, u = euler_method(lambda t, u: u**2, 0, [1.0], 1.2, 0.1)
    close(u[10], 6.13, 2)
    close(u[12], 19.7, 1)
    close(euler_method(lambda t, u: u**2, 0, [1.0], 1.2, 0.05)[1][-1], 194, 0)


if __name__ == "__main__":
    for name, check in list(globals().items()):
        if name.startswith("check_"):
            check()
            print(f"{name[6:]}: ok")
