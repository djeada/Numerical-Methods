"""Recompute every number quoted in the root and extrema finding notes.

Run: python notes/1_root_and_extrema_finding/resources/verify_examples.py
"""

import importlib.util
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.optimize import brentq

SRC = Path(__file__).resolve().parents[3] / "src" / "1_root_and_extrema_finding"
COS_ROOT = 0.7390851332151607


def load(folder, module):
    path = SRC / folder / "implementation" / f"{module}.py"
    spec = importlib.util.spec_from_file_location(module, path)
    loaded = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(loaded)
    return loaded


bisection_search = load("bisection_search", "bisection_search").bisection_search
golden_ratio_search = load("golden_ratio_search", "golden_ratio_search").golden_ratio_search
gradient_descent = load("gradient_descent", "gradient_descent").gradient_descent
newton = load("newton_raphson", "newton_raphson")
relaxation_method = load("relaxation_method", "relaxation_method").relaxation_method
secant_method = load("secant_method", "secant_method").secant_method


def close(actual, quoted, digits):
    """Assert that ``quoted`` is ``actual`` rounded to ``digits`` decimals."""
    assert_allclose(actual, quoted, rtol=0, atol=0.5001 * 10.0**-digits)


def near(actual, quoted, rel=0.05):
    """Assert that ``quoted`` is ``actual`` to two significant digits or so."""
    assert_allclose(actual, quoted, rtol=rel)


def fails(call, *args, message="", **kwargs):
    try:
        call(*args, **kwargs)
    except ValueError as error:
        assert message in str(error), error
        return
    raise AssertionError("expected a ValueError")


class Recorder:
    """Wrap a function and remember where it was evaluated."""

    def __init__(self, f):
        self.f, self.log = f, []

    def __call__(self, x):
        self.log.append(np.copy(x))
        return self.f(x)


def newton_iterates(f, df, x, steps):
    xs = [x]
    for _ in range(steps):
        xs.append(xs[-1] - f(xs[-1]) / df(xs[-1]))
    return np.array(xs)


def secant_iterates(f, a, b, steps):
    xs = [a, b]
    for _ in range(steps):
        p, q = xs[-2:]
        xs.append(q - f(q) * (q - p) / (f(q) - f(p)))
    return np.array(xs)


def descend(grad, x, rate, steps):
    xs = [np.array(x, float)]
    for _ in range(steps):
        xs.append(xs[-1] - rate * grad(xs[-1]))
    return np.array(xs)


def check_bisection_method():
    close(np.log2(5 / 1e-6), 22.25, 2)
    close(np.log2(10), 3.3, 1)

    def f(h):
        return h**3 - 3 * h**2 + 2.4

    root = brentq(f, 0, 2, xtol=1e-14)
    close(root, 1.134138, 6)
    close([f(0), f(2)], [2.4, -1.6], 10)
    a, b = 0.0, 2.0
    for k, qa, qb, qc, value, error, bound in [
        (1, 0, 2, 1, 0.4, 0.1341, 1),
        (2, 1, 2, 1.5, -0.975, 0.3659, 0.5),
        (3, 1, 1.5, 1.25, -0.3344, 0.1159, 0.25),
        (4, 1, 1.25, 1.125, 0.0270, 0.0091, 0.125),
        (5, 1.125, 1.25, 1.1875, -0.1559, 0.0534, 0.0625),
        (6, 1.125, 1.1875, 1.15625, -0.0649, 0.0221, 0.0313),
        (7, 1.125, 1.15625, 1.140625, -0.0191, 0.0065, 0.0156),
    ]:
        c = (a + b) / 2
        assert (a, b, c) == (qa, qb, qc)
        close([f(c), abs(c - root), 2 / 2**k], [value, error, bound], 4)
        a, b = (a, c) if f(a) * f(c) < 0 else (c, b)
    near(0.0534 / 0.0091, 5.9)  # "almost six times worse"

    g = Recorder(f)
    near(bisection_search(g, 0.0, 2.0) - root, 8e-10)
    assert len(g.log) == 30

    pole = bisection_search(lambda x: 1 / x, -1.0, 2.0)
    near(pole, 1.9e-9)
    near(1 / pole, 5e8, 0.1)
    fails(bisection_search, lambda x: (x - 1) ** 2, 0.0, 2.0)
    g = Recorder(lambda x: (x - 1) ** 9)
    near(bisection_search(g, 0.0, 3.0) - 1, 1.9e-9)
    assert g.log[4] == 1.125 and len(g.log) == 31
    near(0.125**9, 7.5e-9)
    assert all(abs(g.f(x)) > 1e-8 for x in g.log[:4])  # a residual test stops at the fifth
    assert 1e-12 * 4 < 1e-8  # the largest value of 1e-12 (x - 1) on [0, 5]
    small = bisection_search(lambda x: 1e-12 * (x - 1), 0.0, 5.0)
    assert small == bisection_search(lambda x: x - 1, 0.0, 5.0)
    near(bisection_search(lambda x: x - 1e-12, 0.0, 5e-12), 1e-12, 1e-7)
    assert 1e-200 * 1e-200 == 0

    def cubic(x):
        return (x - 1) * (x - 2) * (x - 3)

    close(bisection_search(cubic, 0.0, 5.0), 3, 6)
    close(bisection_search(cubic, 0.0, 3.5), 1, 6)


def check_newtons_method():
    xs = newton_iterates(lambda x: x**2 - 2, lambda x: 2 * x, 1.0, 5)
    close(xs[:5], [1, 1.5, 1.416666666667, 1.414215686275, 1.414213562375], 12)
    close([1.5**2 - 2, xs[2] ** 2 - 2, 2 * xs[2]], [0.25, 0.006944, 2.833333], 6)
    e = xs - np.sqrt(2)
    near(e[:5], [-4.1e-1, 8.6e-2, 2.5e-3, 2.1e-6, 1.6e-12])
    close(e[1:5] / e[:4] ** 2, [0.5, 0.3333, 0.3529, 0.3535], 4)
    assert xs[5] == np.sqrt(2)
    close(2 / (4 * np.sqrt(2)), 0.3536, 4)

    def f(x):
        return x * (x - 1) ** 2

    def df(x):
        return (x - 1) * (3 * x - 1)

    close(newton_iterates(f, df, 2.0, 5) - 1, [1, 0.6, 0.347, 0.194, 0.104, 0.054], 3)
    fixed = newton_iterates(lambda x: 2 * f(x), df, 2.0, 4) - 1
    near(fixed, [1, 0.2, 0.0154, 0.00012, 6.7e-9])

    def g(x):
        return x**3 - 2 * x + 2

    def dg(x):
        return 3 * x**2 - 2

    assert list(newton_iterates(g, dg, 0.0, 4)) == [0, 1, 0, 1, 0]
    fails(newton.newton_raphson, g, dg, 0.0)
    assert newton.newton_raphson(lambda x: x**3, lambda x: 3 * x**2, 0.0) == 0
    with np.errstate(invalid="ignore"):
        fails(newton.newton_raphson, np.log, lambda x: 1 / x, 3.0, message="not a number")
    near(np.spacing(1e10), 2e-6)
    close(newton_iterates(g, dg, 0.1, 4)[1:], [1.0142, 0.0797, 1.0091, 0.0522], 4)
    close(brentq(g, -3, 0), -1.7693, 4)

    def slope(x):
        return 1 / (1 + x**2)

    xs = newton_iterates(np.arctan, slope, 1.45, 5)
    close(xs[1:5], [-1.55, 1.85, -2.89, 8.68], 2)
    close(xs[5], -102.4, 1)
    close(newton.newton_raphson(np.arctan, slope, 1.35), 0, 8)
    close(brentq(lambda x: np.arctan(x) / slope(x) - 2 * x, 1, 2), 1.3917, 4)

    def F(v):
        return np.array([v @ v - 5, v[0] - v[1] - 1])

    def J(v):
        return np.array([[2 * v[0], 2 * v[1]], [1.0, -1.0]])

    v = np.array([1.5, 0.5])
    close(F(v), [-2.5, 0], 10)
    for quoted, error in (
        ([2.125, 1.125], 0.125),
        ([2.004808, 1.004808], 0.0048),
        ([2.000008, 1.000008], 0.0000077),
    ):
        v = v + np.linalg.solve(J(v), -F(v))
        close(v, quoted, 6)
        near(v[0] - 2, error)
    close(newton.newton_raphson_system(F, J, np.array([1.5, 0.5])), [2, 1], 10)


def check_secant_method():
    def f(x):
        return x**2 - 2

    xs = secant_iterates(f, 1.0, 2.0, 5)
    e = xs - np.sqrt(2)
    close(f(xs[2]), -0.222222, 6)
    close(xs[2:], [1.3333333333, 1.4, 1.4146341463, 1.4142114385, 1.4142135621], 10)
    near(e[2:], [-8.1e-2, -1.4e-2, 4.2e-4, -2.1e-6, -3.2e-10])
    close(e[2:] / (e[1:-1] * e[:-2]), [0.3333, 0.3, 0.3659, 0.3553, 0.3535], 4)
    digits = -np.log10(np.abs(e[2:]))
    close(digits, [1.09, 1.85, 3.38, 5.67, 9.50], 2)
    close(-np.log10(1 / (2 * np.sqrt(2))), 0.45, 2)
    close(((1 + np.sqrt(5)) / 2) ** 2, 2.618, 3)
    near(newton_iterates(f, lambda x: 2 * x, 1.0, 3)[3] - np.sqrt(2), 2e-6, 0.1)

    def tail(x):
        return x * np.exp(-x)

    close(secant_iterates(tail, 2.0, 3.0, 4)[2:], [4.23, 5.09, 5.98, 6.81], 2)
    fails(secant_method, tail, 2.0, 3.0, message="stuck at 744.5")
    x = secant_method(tail, 2.0, 4.0)
    close(x, 745.2, 1)
    assert tail(x) == 0
    close(secant_method(tail, 0.2, 0.5), 0, 6)

    def flat(x):
        return x**10 - 1

    xs = secant_iterates(flat, 0.0, 1.3, 3)
    close(xs[2:4], [0.0943, 0.1818], 4)
    close(xs[4] / 1e6, 2.2, 1)
    fails(secant_method, flat, 0.0, 1.3, message="stuck at 0.1817")
    close(flat(xs[3]), -1, 6)
    near(1 / (10 * xs[3] ** 9), 4.6e5, 0.01)
    fails(secant_method, lambda x: x**2 - 4, -1.0, 1.0)
    xs = secant_iterates(lambda x: x**2 - 4, 0.0, 1.0, 5)
    close(xs[2:], [4, 1.6, 1.8571, 2.0165, 1.9994], 4)

    g = Recorder(f)
    secant_method(g, 1.0, 2.0, 1e-10)
    assert len(g.log) == len({float(x) for x in g.log}) == 10


def check_relaxation_method():
    def g(x):
        return (x**2 + 2) / 3

    def relaxed(func, x, w, steps):
        xs = [x]
        for _ in range(steps):
            xs.append((1 - w) * xs[-1] + w * func(xs[-1]))
        return np.array(xs)

    def count(func, x, w, tol=1e-6):
        for n in range(1, 10**5):
            new = (1 - w) * x + w * func(x)
            if abs(new - x) < tol:
                return n
            x = new

    xs = relaxed(g, 0.0, 1, 6)
    close(xs, [0, 0.666667, 0.814815, 0.887974, 0.9295, 0.954656, 0.970456], 6)
    close(1 - xs, [1, 0.333333, 0.185185, 0.112026, 0.0705, 0.045344, 0.029544], 6)
    ratio = (1 - xs[1:]) / (1 - xs[:-1])
    close(ratio, [0.3333, 0.5556, 0.6049, 0.6293, 0.6432, 0.6516], 4)
    x = relaxation_method(g, 0.0)
    close(x, 0.99999832, 8)
    near(1 - x, 1.7e-6)

    h = Recorder(np.sin)
    x = relaxation_method(h, 1.0)
    close(x, 0.0182, 4)
    assert len(h.log) == 3 * 9079
    near(x / 1e-6, 18000)

    errors = np.abs(relaxed(g, 0.5, 3, 4) - 1)
    near(errors, [0.5, 0.25, 0.0625, 0.0039, 0.000015])
    assert (count(g, 0.9, 1), count(g, 0.9, 3)) == (27, 4)

    def steep(x):
        return 1 - x**3

    root = brentq(lambda x: x - steep(x), 0, 1, xtol=1e-14)
    close(root, 0.682328, 6)
    slope = -3 * root**2
    close([slope, 1 / (1 - slope), 1 - 0.4 * (1 - slope)], [-1.397, 0.417, 0.041], 3)
    close(relaxed(steep, 0.5, 1, 5)[1:], [0.875, 0.330, 0.964, 0.104, 0.999], 3)
    close(relaxed(steep, 0.5, 0.4, 4)[1:], [0.65, 0.68015, 0.682234, 0.682324], 6)
    for func, x, w, calls, root_ in (
        (g, 2.5, None, 3 * 42, 2),
        (steep, 0.5, None, 3 * 38, root),
        (steep, 0.5, 0.4, 6, root),
    ):
        h = Recorder(func)
        close(relaxation_method(h, x, omega=w), root_, 5)
        assert len(h.log) == calls
    close(relaxation_method(g, 1.6), 2, 5)
    close(relaxation_method(g, 1.6, omega=1), 1, 5)
    fails(relaxation_method, lambda x: 1 - x, 0.2, max_iterations=1000)
    close(relaxation_method(lambda x: 1 - x, 0.2, omega=0.5), 0.5, 12)
    close(2 * 1.6 / 3, 1.07, 2)
    near(1e-6 * g(0.0), 6.7e-7)
    fails(relaxation_method, g, 0.0, omega=1e-6, max_iterations=1000, message="not converge")
    fails(relaxation_method, g, 2.05, omega=1, message="diverges")


def check_golden_ratio_search():
    rho = (np.sqrt(5) - 1) / 2
    close([rho, np.sqrt(2 / 3), 5 * rho], [0.618, 0.816, 3.0902], 3)

    def area(r):
        return 2 * np.pi * r**2 + 660 / r

    best = (330 / (2 * np.pi)) ** (1 / 3)
    close([best, area(best), 330 / (np.pi * best**2)], [3.7449, 264.36, 7.49], 2)
    close(best, 3.7449, 4)
    close(330 / (np.pi * best**2) / best, 2, 10)

    a, b = 2.0, 7.0
    for qa, qb, q1, q2, f1, f2, length in [
        (2, 7, 3.9098, 5.0902, 264.85, 292.46, 5),
        (2, 5.0902, 3.1803, 3.9098, 271.08, 264.85, 3.0902),
        (3.1803, 5.0902, 3.9098, 4.3607, 264.85, 270.83, 1.9098),
        (3.1803, 4.3607, 3.6312, 3.9098, 264.61, 264.85, 1.1803),
        (3.1803, 3.9098, 3.4590, 3.6312, 265.98, 264.61, 0.7295),
    ]:
        c, d = b - rho * (b - a), a + rho * (b - a)
        close([a, b, c, d, b - a], [qa, qb, q1, q2, length], 4)
        close([area(c), area(d)], [f1, f2], 2)
        a, b = (a, d) if area(c) < area(d) else (c, b)

    close(np.log(5e4) / -np.log(rho), 22.5, 1)
    assert np.ceil(np.log(5e4) / np.log(1.5)) == 27
    h = Recorder(area)
    near(golden_ratio_search(h, 2.0, 7.0, 1e-4) - best, 2.3e-5)
    assert len(h.log) == 24
    fine = golden_ratio_search(area, 2.0, 7.0, 1e-8)
    near(abs(fine - best), 1e-8, 0.15)
    near(abs(golden_ratio_search(area, 2.0, 7.0, 1e-10) - best), 1e-8, 0.15)
    close(12 * np.pi, 37.7, 1)
    near(np.sqrt(2 * np.finfo(float).eps * area(best) / (12 * np.pi)), 5.6e-8, 0.01)
    near(abs(golden_ratio_search(area, 2.0, 7.0, 1e-14) - best), 1e-8, 0.15)

    def wavy(x):
        return np.sin(x) + np.sin(2 * x) + np.sin(3 * x)

    h = Recorder(wavy)
    x = golden_ratio_search(h, -2.0, 4.0)
    close(h.log[:2], [0.29, 1.71], 2)
    close([x, wavy(x)], [1.815, -0.242], 3)
    grid = np.linspace(-2, 4, 600001)
    lowest = grid[np.argmin(wavy(grid))]
    close([lowest, wavy(lowest)], [-0.667, -2.4996], 3)

    h = Recorder(lambda r: np.round(area(r)))
    close(golden_ratio_search(h, 2.0, 7.0), 3.77, 2)
    assert h.f(h.log[2]) == 271 and h.f(h.log[4]) == h.f(h.log[0]) == 265  # fourth comparison
    close([h.log[4], h.log[0]], [3.6312, 3.9098], 4)
    assert np.all(h.f(np.linspace(3.66, 3.83, 1000)) == 264)
    assert h.f(3.65) == h.f(3.84) == 265


def check_gradient_descent():
    for rate, quoted in [
        (0.1, [4, 3.2, 2.56, 2.048]),
        (0.45, [0.5, 0.05, 0.005, 0.0005]),
        (0.9, [-4, 3.2, -2.56, 2.048]),
        (1, [-5, 5, -5, 5]),
        (1.05, [-5.5, 6.05, -6.655, 7.3205]),
    ]:
        close(descend(lambda x: 2 * x, 5.0, rate, 4)[1:], quoted, 8)
    close(descend(lambda x: 4 * x**3, 5.0, 0.1, 2)[1:], [-45, 36405], 6)

    path = descend(lambda v: v * [1, 10], [10.0, 1.0], 2 / 11, 4)
    close(path[:, 0], [10, 8.1818, 6.6942, 5.4771, 4.4813], 4)
    close(path[:, 1], [1, -0.8182, 0.6694, -0.5477, 0.4481], 4)
    close(path**2 @ [0.5, 5], [55, 36.8182, 24.6469, 16.4992, 11.0449], 4)

    def steps(f, grad, start, rate):
        g = Recorder(grad)
        x = gradient_descent(f, g, np.array(start), rate, max_iterations=10**5)
        return len(g.log) - 1, x

    for kappa, best, cautious in ((10, 83, 153), (100, 922, 1604), (1000, 10362, 16111)):
        def valley(v, kappa=kappa):
            return v**2 @ [0.5, kappa / 2]

        def grad(v, kappa=kappa):
            return v * [1, kappa]

        assert steps(valley, grad, [10.0, 1.0], 2 / (1 + kappa))[0] == best
        assert steps(valley, grad, [10.0, 1.0], 1 / kappa)[0] == cautious

    def square(x):
        return x @ x

    def double(x):
        return 2 * x

    for f, grad, start, rate, count in [
        (square, double, [5.0], 1.05, 10),
        (lambda v: v**2 @ [0.5, 5], lambda v: v * [1, 10], [10.0, 1.0], 0.205, 17),
    ]:
        g = Recorder(grad)
        fails(gradient_descent, f, g, np.array(start), rate, message="diverges")
        assert len(g.log) == count
    fails(gradient_descent, square, double, np.array([5.0]), 1.0, message="not converge")

    def pass_height(v):
        return v[0] ** 2 / 2 + v[1] ** 4 / 4 - v[1] ** 2 / 2

    def saddle(v):
        return np.array([v[0], v[1] ** 3 - v[1]])

    count, x = steps(pass_height, saddle, [1.0, 0.0], 0.1)
    assert count == 132
    close(x, [0, 0], 5)
    close(np.abs(steps(pass_height, saddle, [1.0, 0.05], 0.1)[1]), [0, 1], 5)
    close((1e-6 / 4) ** (1 / 3), 0.0063, 4)
    assert steps(square, double, [5.0], 0.1)[0] == 73
    close(np.log(1e-7) / np.log(0.8), 72.2, 1)


def check_root_finding():
    def f(x):
        return x - np.cos(x)

    def df(x):
        return 1 + np.sin(x)

    close(brentq(f, 0, 1, xtol=1e-15), 0.7390851332, 10)
    close([f(0), f(1)], [-1, 0.4597], 4)

    def error(values):
        return np.abs(np.array(values, dtype=float) - COS_ROOT)

    h = Recorder(f)
    bisection_search(h, 0.0, 1.0, 1e-12)
    near(error(h.log[2:7]), [2.4e-1, 1.1e-2, 1.1e-1, 5.2e-2, 2.0e-2])
    near(error(secant_iterates(f, 0.0, 1.0, 5)[2:]), [5.4e-2, 2.8e-3, 3.4e-5, 2.1e-8, 1.6e-13])
    errors = error(newton_iterates(f, df, 0.0, 5)[1:])
    near(errors[:4], [2.6e-1, 1.1e-2, 2.8e-5, 1.7e-10])
    assert errors[4] < 1e-15
    close(np.sin(COS_ROOT), 0.67, 2)
    for w, quoted in ((1.0, 56), (0.6, 6)):
        x, xs = 0.0, []
        while not xs or abs(x - COS_ROOT) > 1e-10:
            x = (1 - w) * x + w * np.cos(x)
            xs.append(x)
        assert len(xs) == quoted
        if w == 1:
            near(error(xs[:5]), [2.6e-1, 2.0e-1, 1.2e-1, 8.5e-2, 5.4e-2])

    def flat(x):
        return x**10 - 1

    h = Recorder(flat)
    close(bisection_search(h, 0.0, 1.3, 1e-10), 1, 9)
    assert len(h.log) == 36
    h = Recorder(flat)
    close(newton.newton_raphson(h, lambda x: 10 * x**9, 0.5, 1e-10), 1, 10)
    assert len(h.log) == 44
    close(h.log[1], 51.65, 2)
    fails(secant_method, flat, 0.0, 1.3, 1e-10, message="stuck at 0.1817")
    for func, end, calls in ((flat, 1.3, 10), (f, 1, 8)):
        h = Recorder(func)
        brentq(h, 0, end, xtol=1e-10)
        assert len(h.log) == calls
    a, b = 0.0, 1.3
    for _ in range(40):  # false position
        c = (a * flat(b) - b * flat(a)) / (flat(b) - flat(a))
        a, b = (a, c) if flat(a) * flat(c) < 0 else (c, b)
    assert b == 1.3
    close(a, 0.99976, 5)
    close(3 - 3 * np.log(3), -0.296, 3)


if __name__ == "__main__":
    for name, check in list(globals().items()):
        if name.startswith("check_"):
            check()
            print(f"{name[6:]}: ok")
