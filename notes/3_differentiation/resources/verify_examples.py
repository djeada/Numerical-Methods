"""Recompute every number quoted in the differentiation notes.

Run: python notes/3_differentiation/resources/verify_examples.py
"""

from math import factorial

import numpy as np
from numpy.testing import assert_allclose
from scipy.signal import savgol_filter


def close(actual, quoted, digits):
    """Assert that ``quoted`` is ``actual`` rounded to ``digits`` decimals."""
    assert_allclose(actual, quoted, rtol=0, atol=0.5001 * 10.0**-digits)


def check_forward_difference():
    def d(f, x, h):
        return (f(x + h) - f(x)) / h

    close(np.sin([1.0, 1.1]), [0.841471, 0.891207], 6)
    close(np.cos(1), 0.540302, 6)
    for h, value, error, model in [
        (0.4, 0.359947, -0.180355, -0.168294),
        (0.2, 0.452841, -0.087462, -0.084147),
        (0.1, 0.497364, -0.042939, -0.042074),
        (0.05, 0.519045, -0.021257, -0.021037),
    ]:
        close(d(np.sin, 1, h), value, 6)
        close(d(np.sin, 1, h) - np.cos(1), error, 6)
        close(-h / 2 * np.sin(1), model, 6)
    close(d(lambda x: x**2, 2, 0.01), 4.01, 10)

    h = 0.1
    second = (-3 * np.sin(1) + 4 * np.sin(1 + h) - np.sin(1 + 2 * h)) / (2 * h)
    close(second, 0.541887, 6)
    close(second - np.cos(1), 0.001585, 6)
    close(h**2 / 3 * np.cos(1), 0.001801, 6)

    t, s = np.arange(5) * 0.5, np.array([0.0, 1.2, 4.9, 11.1, 19.6])
    close(np.diff(s) / np.diff(t), [2.4, 7.4, 12.4, 17.0], 10)
    close((-3 * s[0] + 4 * s[1] - s[2]) / (2 * 0.5), -0.1, 10)

    close(2 * np.sqrt(np.finfo(float).eps) * 1e8, 2.98, 2)

    big = 1e10
    close(np.spacing(big) * 1e6, 1.9, 1)
    close(((big + 1e-5) - big) * 1e5, 0.95, 2)
    close(np.spacing(1e12) * 1e4, 1.2, 1)
    assert 1e12 + 1e-5 == 1e12
    close(2 * np.sqrt(1e-4 / 1), 0.02, 10)


def forward(f, x, h):
    return (f(x + h) - f(x)) / h


def backward(f, x, h):
    return (f(x) - f(x - h)) / h


def central(f, x, h):
    return (f(x + h) - f(x - h)) / (2 * h)


def second(f, x, h):
    return (f(x + h) - 2 * f(x) + f(x - h)) / h**2


def richardson(f, x, h):
    return (4 * central(f, x, h / 2) - central(f, x, h)) / 3


def check_differentiation():
    def c(t):
        return 10 * t * np.exp(-t / 2)

    def dc(t):
        return 10 * np.exp(-t / 2) * (1 - t / 2)

    def three_point(f, x, h):
        return (-3 * f(x) + 4 * f(x + h) - f(x + 2 * h)) / (2 * h)

    close(dc(1.0), 3.0327, 4)
    close(c(np.array([0.5, 1.0, 1.5])), [3.8940, 6.0653, 7.0855], 4)
    for rule, slope in ((backward, 4.3426), (forward, 2.0404), (central, 3.1915)):
        close(rule(c, 1.0, 0.5), slope, 4)
    for rule, errors, ratio, digits in [
        (forward, (-0.9923, -0.5308, -0.2747), 1.93, 4),
        (backward, (1.3100, 0.6099, 0.2944), 2.07, 4),
        (central, (0.1588, 0.0395, 0.0099), 4.00, 4),
        (three_point, (-0.2442, -0.0693, -0.0185), 3.75, 4),
    ]:
        actual = [rule(c, 1.0, h) - dc(1.0) for h in (0.5, 0.25, 0.125)]
        close(actual, errors, digits)
        close(actual[1] / actual[2], ratio, 2)
    actual = np.array([richardson(c, 1.0, h) - dc(1.0) for h in (0.5, 0.25, 0.125)])
    close(actual * [1e4, 1e5, 1e7], [-2.2, -1.4, -8.7], 1)
    close(actual[1] / actual[2], 16.0, 1)

    # Turning points in the error plot, to within a factor of ten or so.
    h = np.logspace(-9, 0, 200)
    for rule, step, floor in [
        (forward, 1e-8, 1e-8),
        (three_point, 1e-5, 1e-11),
        (central, 1e-5, 1e-11),
        (richardson, 1e-3, 1e-13),
    ]:
        error = np.abs(rule(c, 1.0, h) - dc(1.0))
        assert abs(np.log10(h[error.argmin()] / step)) < 1
        assert abs(np.log10(error.min() / floor)) < 1

    dt = 0.1
    t = np.arange(0, 10 + dt / 2, dt)
    y = c(t) + np.random.default_rng(3).uniform(-0.05, 0.05, t.size)
    assert 0.05 / c(2.0) < 0.01
    close(dc(4.0), -1.35, 2)  # the minimum of dc
    inner = slice(5, -5)
    exact = dc(t)[inner]

    def rms(estimate):
        return np.sqrt(np.mean((estimate - exact) ** 2))

    close(rms(np.gradient(y, dt)[inner]), 0.18, 2)
    close(rms((y[10:] - y[:-10]) / 1.0), 0.080, 3)
    close(rms(savgol_filter(y, 15, 3, deriv=1, delta=dt)[inner]), 0.043, 3)

    step = 1e-20
    z = 1 + 1j * step
    assert abs((10 * z * np.exp(-z / 2)).imag / step - dc(1.0)) < 1e-15


def check_backward_difference():
    def coffee(t):
        return 20 + 70 * np.exp(-t / 10)

    def rate(t):
        return -7 * np.exp(-t / 10)

    bend = 0.7 * np.exp(-0.5)
    close([rate(5.0), bend], [-4.2457, 0.4246], 4)
    close(coffee(np.array([3.0, 4.0, 5.0])), [71.8573, 66.9224, 62.4571], 4)
    for h, value, error, model in [
        (2, -4.7001, -0.4544, -0.4246),
        (1, -4.4653, -0.2195, -0.2123),
        (0.5, -4.3536, -0.1079, -0.1061),
        (0.25, -4.2992, -0.0535, -0.0531),
    ]:
        estimate = backward(coffee, 5.0, h)
        close([estimate, estimate - rate(5), -h / 2 * bend], [value, error, model], 4)
    first = backward(coffee, 5.0, 1.0)
    close(100 * (first / rate(5) - 1), 5, 0)
    close(rate(4.5), -4.4634, 4)
    close(abs(first - rate(4.5)), 0.002, 3)

    x, h = np.linspace(0, 6, 50), 0.7
    assert_allclose(backward(np.sin, x, h), np.sin(h / 2) / (h / 2) * np.cos(x - h / 2))
    close(100 * (1 - np.sin(0.5) / 0.5), 4, 0)

    close(coffee(4.99), 62.4996, 4)
    close(np.round(coffee(np.array([4.99, 5.0])), 1), [62.5, 62.5], 10)
    close(2 * np.sqrt(0.05 / bend), 0.69, 2)

    three = (3 * coffee(5) - 4 * coffee(4) + coffee(3)) / 2
    close([three, three - rate(5)], [-4.2304, 0.0153], 4)
    close((first - rate(5)) / (three - rate(5)), -14, 0)
    close([(19.6 - 11.1) / 0.5, 3 * 19.6 - 4 * 11.1 + 4.9], [17.0, 19.3], 10)

    close((1 - 50 * 0.1) ** 3, -64, 10)
    close(1 / 6**3, 0.0046, 4)
    close(np.exp(-15) * 1e7, 3, 0)


def check_central_difference():
    f, x = np.log, 2.0
    close(f([1.6, 1.8 + 0.1, 2.0, 2.4])[[0, 2, 3]], [0.470004, 0.693147, 0.875469], 6)
    close([forward(f, x, 0.4), backward(f, x, 0.4)], [0.455804, 0.557859], 6)
    close([rule(f, x, 1.0) for rule in (forward, central, backward)], [0.405, 0.549, 0.693], 3)
    for h, ahead, behind, middle, model in [
        (0.4, -0.044196, 0.057859, 0.006831, 0.006667),
        (0.2, -0.023449, 0.026803, 0.001677, 0.001667),
        (0.1, -0.012098, 0.012933, 0.000417, 0.000417),
        (0.05, -0.006148, 0.006356, 0.000104, 0.000104),
    ]:
        errors = [rule(f, x, h) - 0.5 for rule in (forward, backward, central)]
        close(errors + [h**2 / 24], [ahead, behind, middle, model], 6)
    close(-errors[0] / errors[2], 59, 0)
    close(central(lambda t: t**3, 2.0, 0.3) - 12, 0.09, 10)

    delta = 1.1e-16 * np.log(2)
    close((3 * delta / 0.25) ** (1 / 3) * 1e5, 1.0, 1)
    assert abs(central(f, x, 1e-5) - 0.5) < 2e-11

    close([central(f, x, 0.4), central(f, x, 0.2)], [0.506831, 0.501677], 6)
    close(richardson(f, x, 0.4), 0.499959, 6)
    close((central(f, x, 0.2) - 0.5) / (0.5 - richardson(f, x, 0.4)), 40, 0)

    close([second(f, x, 0.4), second(f, x, 0.2)], [-0.255137, -0.251258], 6)
    close([-second(f, x, 0.4) - 0.25, -second(f, x, 0.2) - 0.25], [0.0051, 0.0013], 4)
    close((48 * delta / 0.375) ** 0.25 * 1e4, 3, 0)
    assert 5e-7 < abs(second(f, x, 1e-5) + 0.25) < 2e-6
    assert second(f, x, 1e-9) == 0

    lo, hi = 0.1, 0.4
    w = [-hi / (lo * (lo + hi)), (hi - lo) / (lo * hi), lo / (hi * (lo + hi))]
    close(w, [-8, 7.5, 0.5], 10)
    values = f([x - lo, x, x + hi])
    close(values[0], 0.641854, 6)
    close(np.dot(w, values), 0.501507, 6)
    close((values[2] - values[0]) / 0.5, 0.467230, 6)
    close([np.dot(w, values) - 0.5], [0.0015], 4)
    close(0.5 - (values[2] - values[0]) / 0.5, 0.033, 3)


def check_taylor_series():
    def bound(n):
        return 2 * 0.5 ** (n + 1) / factorial(n + 1)

    total = 0.0
    for n, term, value, error, limit in [
        (0, 1, 1, 0.648721, 1),
        (1, 0.5, 1.5, 0.148721, 0.25),
        (2, 0.125, 1.625, 0.023721, 0.041667),
        (3, 0.020833, 1.645833, 0.002888, 0.005208),
        (4, 0.002604, 1.648438, 0.000284, 0.000521),
        (5, 0.000260, 1.648698, 0.000023, 0.000043),
    ]:
        total += 0.5**n / factorial(n)
        close([0.5**n / factorial(n), total], [term, value], 6)
        close([np.exp(0.5) - total, bound(n)], [error, limit], 6)
        assert bound(n) < 2 * (np.exp(0.5) - total)
    close(np.exp(0.5), 1.648721, 6)
    assert bound(7) < 5e-7 < bound(6)
    for x, n in ((4.0, 20), (0.5, 7)):
        error = np.exp(x) - sum(x**k / factorial(k) for k in range(n + 1))
        close(np.log10(error), -7, 0)

    def log_error(x, n):
        k = np.arange(1, n + 1)
        return np.sum((-1.0) ** (k + 1) * x**k / k) - np.log1p(x)

    for n, scale, inside, edge, outside in [
        (5, 1e3, 1.8, 0.090, 0.25),
        (10, 1e5, -3.0, -0.048, -0.32),
        (20, 1e8, -1.5, -0.024, -1.02),
        (40, 1e15, -7.5, -0.012, -19.8),
    ]:
        close(log_error(1.0, n), edge, 3)
        close(log_error(1.2, n), outside, 1 if n == 40 else 2)
        if n == 40:  # below rounding level: use the exact tail instead
            tail = sum((-1.0) ** k * 0.5**k / k for k in range(41, 100))
            close(tail * scale, inside, 1)
        else:
            close(log_error(0.5, n) * scale, inside, 1)
    close(abs(log_error(1.0, 1000)) * 1e4, 5, 0)

    def exp_sum(x):  # same operations, in the same order, as the repository
        k = np.arange(150)
        return np.sum(np.cumprod(np.append(1.0, x / k[1:])))

    close(exp_sum(-20.0) * 1e8, 1.5, 1)  # rounding noise: only its size is meaningful
    close(np.exp(-20) * 1e9, 2.06, 2)
    assert_allclose(1 / exp_sum(20.0), np.exp(-20), rtol=1e-14)
    close(20.0**20 / factorial(20) / 1e7, 4.3, 1)
    assert factorial(170) < int(np.finfo(float).max) < factorial(171)


if __name__ == "__main__":
    for name, check in list(globals().items()):
        if name.startswith("check_"):
            check()
            print(f"{name[6:]}: ok")
