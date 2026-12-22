"""Recompute every number quoted in the integration notes.

Run: python notes/4_integration/resources/verify_examples.py
"""

import math
import sys
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad, trapezoid
from scipy.special import erf, iv

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "src" / "4_integration"))
from midpoint_rule.implementation.midpoint_rule import midpoint_rule, midpoint_rule_multidim
from monte_carlo_integral.implementation.monte_carlo_integral import monte_carlo_integral
from simpson.implementation.simpson_rule import simpson_rule
from trapezoid_rule.implementation.trapezoid_rule import trapezoid_rule

LN2 = np.log(2)
GAUSS = np.sqrt(np.pi) / 2 * erf(1)  # integral of exp(-x^2) over [0, 1]


def close(actual, quoted, digits):
    """Assert that ``quoted`` is ``actual`` rounded to ``digits`` decimals."""
    assert_allclose(actual, quoted, rtol=0, atol=0.5001 * 10.0**-digits)


def about(actual, quoted, rtol):
    """Assert that ``quoted`` is ``actual`` up to a relative tolerance."""
    assert_allclose(actual, quoted, rtol=rtol, atol=0)


def inv(x):
    return 1 / x


def gauss(x):
    return np.exp(-(x**2))


def check_midpoint_rule():
    close(LN2, 0.693147, 6)
    edges = np.linspace(1, 2, 5)
    mid = (edges[1:] + edges[:-1]) / 2
    exact = np.log(edges[1:] / edges[:-1])
    close(mid, [1.125, 1.375, 1.625, 1.875], 12)
    close(inv(mid), [0.888889, 0.727273, 0.615385, 0.533333], 6)
    close(0.25 * inv(mid), [0.222222, 0.181818, 0.153846, 0.133333], 6)
    close(exact, [0.223144, 0.182322, 0.154151, 0.133531], 6)
    close(exact - 0.25 * inv(mid), [0.000921, 0.000503, 0.000305, 0.000198], 6)
    close(0.25**3 / 24 * 2 / 1.125**3, 0.000914, 6)
    for n, value, error, model in [
        (1, 0.666667, 0.026481, 0.031250),
        (2, 0.685714, 0.007433, 0.007813),
        (4, 0.691220, 0.001927, 0.001953),
        (8, 0.692661, 0.000487, 0.000488),
        (16, 0.693025, 0.000122, 0.000122),
    ]:
        m = midpoint_rule(inv, 1, 2, n)
        close([m, LN2 - m, 1 / n**2 / 32], [value, error, model], 6)
    close(100 * (LN2 - midpoint_rule(inv, 1, 2, 4)) / LN2, 0.3, 1)

    close(np.sqrt(32e-6), 0.00566, 5)
    assert np.ceil(1 / np.sqrt(32e-6)) == 177
    assert LN2 - midpoint_rule(inv, 1, 2, 177) < 1e-6

    def singular(x):
        return x**-0.5

    close(2 - np.sqrt(2), 0.586, 3)
    close(midpoint_rule(singular, 0, 1, 1024), 1.9811, 4)
    close(2 - midpoint_rule(singular, 0, 1, 1024), 0.019, 3)
    ratio = (2 - midpoint_rule(singular, 0, 1, 100)) / (2 - midpoint_rule(singular, 0, 1, 1000))
    about(ratio, 3, 0.06)
    close(midpoint_rule(lambda u: 2.0, 0, 1, 1), 2, 12)
    waves = [midpoint_rule(lambda x: 1 + np.cos(8 * np.pi * x), 0, 1, n) for n in (1, 2, 4, 8)]
    close(waves, [2, 2, 0, 1], 12)


def check_trapezoidal_rule():
    close(inv(np.linspace(1, 2, 5)), [1, 0.8, 0.666667, 0.571429, 0.5], 6)
    close(0.5 + 0.8 + 2 / 3 + 4 / 7 + 0.25, 2.788095, 6)
    for n, value, error, model in [
        (1, 0.750000, -0.056853, -0.062500),
        (2, 0.708333, -0.015186, -0.015625),
        (4, 0.697024, -0.003877, -0.003906),
        (8, 0.694122, -0.000975, -0.000977),
        (16, 0.693391, -0.000244, -0.000244),
    ]:
        t = trapezoid_rule(inv, 1, 2, n)
        close([t, LN2 - t, -1 / n**2 / 16], [value, error, model], 6)
    t4, m4 = trapezoid_rule(inv, 1, 2, 4), midpoint_rule(inv, 1, 2, 4)
    close(100 * (t4 - LN2) / LN2, 0.6, 1)
    corrected = t4 - 0.25**2 / 12 * 0.75
    close([corrected, LN2 - corrected], [0.693118, 0.000030], 6)
    close((LN2 - t4) / (LN2 - m4), -2.01, 2)
    close([m4, (t4 + m4) / 2], [0.691220, 0.694122], 6)
    close((t4 + m4) / 2, trapezoid_rule(inv, 1, 2, 8), 12)
    close(trapezoid([0, 4, 10, 12, 9], [0, 1, 3, 4, 6]), 48, 12)

    exact = 2 * np.pi * iv(0, 1)
    close(exact, 7.954926521, 9)
    for n, value, error in [
        (4, 7.989323439822, 3.4e-2),
        (6, 7.955209121874, 2.8e-4),
        (8, 7.954927772702, 1.3e-6),
        (10, 7.954926524472, 3.5e-9),
        (12, 7.954926521019, 6.5e-12),
    ]:
        t = trapezoid_rule(lambda x: np.exp(np.cos(x)), 0, 2 * np.pi, n)
        close(t, value, 12)
        about(t - exact, error, 0.05)

    root = abs(2 / 3 - trapezoid_rule(np.sqrt, 0, 1, 1024))
    about(root, 6.3e-6, 0.01)
    about(abs(LN2 - trapezoid_rule(inv, 1, 2, 1024)), 6.0e-8, 0.01)
    about(abs(2 / 3 - trapezoid_rule(lambda u: 2 * u**2, 0, 1, 1024)), 3.2e-7, 0.01)
    about(LN2 - trapezoid_rule(inv, 1, 2, 100), (LN2 - trapezoid_rule(inv, 1, 2, 10)) / 100, 0.01)


def adaptive_simpson(f, a, b, tol):
    """Return the adaptive Simpson estimate and the set of sample points."""
    seen = {}

    def value(x):
        return seen.setdefault(x, f(x))

    def panel(a, b):
        return (b - a) / 6 * (value(a) + 4 * value((a + b) / 2) + value(b))

    def refine(a, b, tol):
        m = (a + b) / 2
        fine = panel(a, m) + panel(m, b)
        if abs(fine - panel(a, b)) / 15 <= tol:
            return fine
        return refine(a, m, tol / 2) + refine(m, b, tol / 2)

    return refine(a, b, tol), sorted(seen)


def check_simpsons_rule():
    s2 = (2 * midpoint_rule(inv, 1, 2, 1) + trapezoid_rule(inv, 1, 2, 1)) / 3
    close(s2, 0.694444, 6)
    close(s2, simpson_rule(inv, 1, 2, 2), 12)
    close(LN2 - s2, -0.0013, 4)
    close(LN2 - midpoint_rule(inv, 1, 2, 1), 0.0265, 4)
    close(LN2 - trapezoid_rule(inv, 1, 2, 1), -0.0569, 4)
    products = np.array([1, 4, 2, 4, 1]) * inv(np.linspace(1, 2, 5))
    close(products, [1, 3.2, 1.333333, 2.285714, 0.5], 6)
    close(products.sum(), 8.319048, 6)
    s4, s8 = simpson_rule(inv, 1, 2, 4), simpson_rule(inv, 1, 2, 8)
    close([s4, LN2 - s4], [0.693254, -0.000107], 6)
    close((LN2 - trapezoid_rule(inv, 1, 2, 4)) / (LN2 - s4), 36, 0)
    close(-6 / 2**4 + 6, 5.625, 12)
    close(5.625 / 180, 1 / 32, 12)
    for n, value, error, model in [
        (2, 0.69444444, -1.30e-3, -1.95e-3),
        (4, 0.69325397, -1.07e-4, -1.22e-4),
        (8, 0.69315453, -7.35e-6, -7.63e-6),
        (16, 0.69314765, -4.72e-7, -4.77e-7),
        (32, 0.69314721, -2.97e-8, -2.98e-8),
    ]:
        s = simpson_rule(inv, 1, 2, n)
        close(s, value, 8)
        about(LN2 - s, error, 0.005)
        about(-1 / n**4 / 32, model, 0.005)
    estimate = (s8 - s4) / 15
    about(estimate, -6.63e-6, 0.001)
    about(LN2 - s8, -7.35e-6, 0.001)
    about(estimate / (LN2 - s8), 0.9, 0.01)
    about(LN2 - s8 - estimate, -7.2e-7, 0.01)
    for rule in (midpoint_rule, trapezoid_rule):
        assert 2e-10 < abs(LN2 - rule(inv, 1, 2, 8192)) < 2e-9
    assert abs(LN2 - simpson_rule(inv, 1, 2, 4096)) < 3e-16

    def hump(x):
        return x * np.sin(x)

    close(100 * (simpson_rule(hump, 0, np.pi, 2) / np.pi - 1), 5, 0)
    close(100 * (simpson_rule(hump, 0, np.pi, 4) / np.pi - 1), 0.23, 2)
    close(simpson_rule(lambda x: x**3 + x**2 - x, -1.5, 1.5, 2), 2 * 1.5**3 / 3, 12)
    close([quad(lambda t: t**4, -1, 1)[0], simpson_rule(lambda t: t**4, -1, 1, 2)], [2 / 5, 2 / 3], 12)
    basis = (lambda t: t * (t - 1) / 2, lambda t: 1 - t**2, lambda t: t * (t + 1) / 2)
    close([quad(b, -1, 1)[0] for b in basis], [1 / 3, 4 / 3, 1 / 3], 12)
    close(1 / 60 - 1 / 36, -1 / 90, 12)

    value, points = adaptive_simpson(np.sqrt, 0, 1, 1e-6)
    assert len(points) == 105
    assert sum(p < 0.1 for p in points) == 77
    about(2 / 3 - value, 2.7e-7, 0.02)
    assert 2 / 3 - simpson_rule(np.sqrt, 0, 1, 4000) > 2 / 3 - value

    def kink(x):
        return np.abs(x - 0.3)

    about(abs(0.29 - simpson_rule(kink, 0, 1, 1024)), 1.0e-7, 0.02)
    about(abs(0.29 - trapezoid_rule(kink, 0, 1, 1024)), 1.5e-7, 0.02)

    def wave(x):
        return np.exp(np.cos(x))

    exact = 2 * np.pi * iv(0, 1)
    close(abs(exact - simpson_rule(wave, 0, 2 * np.pi, 8)), 0.011, 3)
    t8, t4 = (trapezoid_rule(wave, 0, 2 * np.pi, n) for n in (8, 4))
    about(abs(exact - t8), 1.3e-6, 0.05)
    close((4 * t8 - t4) / 3, simpson_rule(wave, 0, 2 * np.pi, 8), 12)


def check_monte_carlo():
    sigma = np.sqrt(0.5 - LN2**2)
    x = np.random.default_rng(0).uniform(1, 2, 8)
    close(x, [1.6370, 1.2698, 1.0410, 1.0165, 1.8133, 1.9128, 1.6066, 1.7295], 4)
    close(inv(x), [0.6109, 0.7875, 0.9606, 0.9837, 0.5515, 0.5228, 0.6224, 0.5782], 4)
    close(inv(x).mean(), 0.7022, 4)
    close(inv(x).mean() - LN2, 0.0091, 4)
    close(inv(x).std(ddof=1), 0.1845, 4)
    close(inv(x).std(ddof=1) / np.sqrt(8), 0.065, 3)
    close(monte_carlo_integral(inv, 1, 2, 8, return_error=True), [0.7022, 0.0652], 4)
    close([LN2**2, sigma**2, sigma], [0.4805, 0.0195, 0.1398], 4)
    for n, value, error, spread in [
        (8, 0.702215, 0.009068, 0.049430),
        (100, 0.673752, -0.019395, 0.013981),
        (10**4, 0.693534, 0.000387, 0.001398),
        (10**6, 0.693092, -0.000056, 0.000140),
    ]:
        estimate = monte_carlo_integral(inv, 1, 2, n)
        close([estimate, estimate - LN2, sigma / np.sqrt(n)], [value, error, spread], 6)
    about((sigma / (LN2 - trapezoid_rule(inv, 1, 2, 4))) ** 2, 1300, 0.01)
    about((sigma / (LN2 - simpson_rule(inv, 1, 2, 4))) ** 2, 1.7e6, 0.01)

    hits = 0
    for seed in range(100):
        y = inv(np.random.default_rng(seed).uniform(1, 2, 100))
        hits += abs(y.mean() - LN2) <= 1.96 * y.std(ddof=1) / 10
    assert hits == 97

    # exp(-|x|^2) on the unit cube: the grid value is a power of the 1D midpoint value.
    square = np.sqrt(np.pi / 8) * erf(np.sqrt(2))
    spread = {d: np.sqrt((square / GAUSS**2) ** d - 1) for d in (2, 8)}
    close([spread[2], spread[8]], [0.39, 0.87], 2)
    grid = midpoint_rule_multidim(lambda p: np.exp(-np.sum(p**2, axis=1)), [(0, 1)] * 8, 4)
    close(100 * (grid / GAUSS**8 - 1), 2.1, 1)
    close(100 * spread[8] / 256, 0.34, 2)
    assert 4**8 == 65536
    close(100 * ((midpoint_rule(gauss, 0, 1, 16) / GAUSS) ** 2 - 1), 0.03, 2)
    close(100 * spread[2] / 16, 2.4, 1)

    exact = np.sqrt(np.pi) / 2
    close(exact, 0.8862, 4)
    close(0.997**100, 0.74, 2)
    y = np.array([1000 * gauss(np.random.default_rng(s).uniform(0, 1000, 100)) for s in range(1000)])
    mean, error = y.mean(axis=1), y.std(axis=1, ddof=1) / 10
    assert np.sum(mean < 1e-3) == 746
    close(100 * np.mean(np.abs(mean - exact) <= 1.96 * error), 16, 0)
    close(mean.max(), 18.2, 1)
    x = np.random.default_rng(0).exponential(size=100)
    ratio = np.exp(x - x**2)
    close([ratio.mean(), ratio.std(ddof=1) / 10], [0.810, 0.049], 3)
    uniform = 1000 * np.sqrt(np.pi / 8) - exact**2
    weighted = quad(lambda x: np.exp(x - 2 * x**2), 0, 50)[0] - exact**2
    close(np.sqrt(uniform) / 10, 2.50, 2)
    close(np.sqrt(weighted) / 10, 0.044, 3)
    about(uniform / weighted, 3200, 0.01)

    a = 1 + np.arange(100) / 100
    b = a + 0.01
    strata = (1 / a - 1 / b) / 0.01 - (np.log(b / a) / 0.01) ** 2
    close(np.sqrt(strata.sum()) / 100, 0.00016, 5)
    close(sigma / 10, 0.0140, 4)


def check_integration_introduction():
    close(GAUSS, 0.746824, 6)
    close(quad(lambda x: abs(math.sin(x)), 0, 2 * np.pi, points=[np.pi])[0], 4, 10)
    close(simpson_rule(gauss, 0, 1, 2), 0.7472, 4)
    close(trapezoid_rule(gauss, 0, 1, 2), 0.7314, 4)
    for value, quoted, error in [
        (midpoint_rule(gauss, 0, 1, 4), 0.748747, -0.001923),
        (trapezoid_rule(gauss, 0, 1, 4), 0.742984, 0.003840),
        (simpson_rule(gauss, 0, 1, 4), 0.746855, -0.000031),
        (monte_carlo_integral(gauss, 0, 1, 5), 0.822094, -0.075270),
    ]:
        close([value, GAUSS - value], [quoted, error], 6)
    sigma = np.sqrt(np.sqrt(np.pi / 8) * erf(np.sqrt(2)) - GAUSS**2)
    close(sigma / np.sqrt(5), 0.090, 3)

    # Evaluations needed for 1e-6: n for midpoint, n + 1 for the others.
    def first(rule, step):
        return next(n for n in range(step, 1000, step) if abs(GAUSS - rule(gauss, 0, 1, n)) < 1e-6)

    assert first(midpoint_rule, 1) == 176
    assert first(trapezoid_rule, 1) + 1 == 249
    assert first(simpson_rule, 2) + 1 == 11
    about((sigma / 1e-6) ** 2, 40e9, 0.02)
    close(np.sqrt(2), 1.4, 1)

    t2, t4, t8 = (trapezoid_rule(gauss, 0, 1, n) for n in (2, 4, 8))
    close([t2, t4, t8, (t8 - t4) / 3], [0.731370, 0.742984, 0.745866, 0.000961], 6)
    close(GAUSS - t8, 0.000959, 6)
    close((t4 - t2) / (t8 - t4), 4.03, 2)
    s4, s8, s16 = (simpson_rule(np.sqrt, 0, 1, n) for n in (4, 8, 16))
    close((s8 - s4) / (s16 - s8), 2.83, 2)
    value, _, info = quad(lambda x: math.exp(-x * x), 0, 1, full_output=1)
    assert info["neval"] == 21
    assert abs(value - GAUSS) < 1e-15


if __name__ == "__main__":
    for name, check in list(globals().items()):
        if name.startswith("check_"):
            check()
            print(f"{name[6:]}: ok")
