# test_trapezoid_rule.py
# Tolerances follow the error term (b - a) h^2 f''(xi) / 12 for each case.
import pytest
import numpy as np
from ..implementation.trapezoid_rule import trapezoid_rule, trapezoid_rule_multidim


def test_trapezoid_rule_constant():
    f = lambda x: 5.0
    a, b, n = 0.0, 10.0, 100
    result = trapezoid_rule(f, a, b, n)
    expected = 5.0 * (b - a)
    assert np.isclose(result, expected, rtol=1e-12)


def test_trapezoid_rule_linear():
    f = lambda x: 2.0 * x + 3.0
    a, b, n = 0.0, 5.0, 100
    result = trapezoid_rule(f, a, b, n)
    expected = 2.0 * (b**2 - a**2) / 2 + 3.0 * (b - a)
    assert np.isclose(result, expected, rtol=1e-12)


def test_trapezoid_rule_quadratic():
    f = lambda x: x**2
    a, b, n = 0.0, 3.0, 100
    result = trapezoid_rule(f, a, b, n)
    expected = (b**3 - a**3) / 3
    assert np.isclose(result, expected, rtol=1e-4)


def test_trapezoid_rule_sin():
    f = np.sin
    a, b, n = 0.0, np.pi, 100
    result = trapezoid_rule(f, a, b, n)
    expected = 2.0
    assert np.isclose(result, expected, rtol=1e-4)


def test_trapezoid_rule_zero_intervals():
    f = lambda x: x
    a, b, n = 0.0, 1.0, 0
    with pytest.raises(ValueError):
        trapezoid_rule(f, a, b, n)


def test_trapezoid_rule_single_interval():
    f = lambda x: x
    a, b, n = 0.0, 2.0, 1
    result = trapezoid_rule(f, a, b, n)
    expected = 2.0 * 1.0
    assert np.isclose(result, expected, rtol=1e-12)


def test_trapezoid_rule_negative_bounds():
    f = lambda x: x**2
    a, b, n = -1.0, 1.0, 100
    result = trapezoid_rule(f, a, b, n)
    expected = 2.0 / 3
    assert np.isclose(result, expected, rtol=3e-4)


def test_trapezoid_rule_large_n():
    f = lambda x: np.exp(x)
    a, b, n = 0.0, 1.0, 100000
    result = trapezoid_rule(f, a, b, n)
    expected = np.exp(1) - 1
    assert np.isclose(result, expected, rtol=1e-8)


def test_trapezoid_rule_multidim_constant():
    f = lambda x: 4.0
    bounds = [(0.0, 1.0), (0.0, 1.0)]
    n = 100
    result = trapezoid_rule_multidim(f, bounds, n)
    expected = 4.0 * 1.0 * 1.0
    assert np.isclose(result, expected, rtol=1e-12)


def test_trapezoid_rule_multidim_linear():
    f = lambda x: x[:, 0] + x[:, 1]
    bounds = [(0.0, 2.0), (0.0, 3.0)]
    n = 1000
    result = trapezoid_rule_multidim(f, bounds, n)
    expected = 15
    assert np.isclose(result, expected, rtol=1e-10)


def test_trapezoid_rule_multidim_quadratic():
    f = lambda x: x[:, 0] ** 2 + x[:, 1] ** 2
    bounds = [(0.0, 1.0), (0.0, 1.0)]
    n = 1000
    result = trapezoid_rule_multidim(f, bounds, n)
    expected = 1 / 3 + 1 / 3
    assert np.isclose(result, expected, rtol=1e-6)


def test_trapezoid_rule_multidim_sin():
    f = lambda x: np.sin(x[:, 0]) * np.sin(x[:, 1])
    bounds = [(0.0, np.pi), (0.0, np.pi)]
    n = 1000
    result = trapezoid_rule_multidim(f, bounds, n)
    expected = 4.0
    assert np.isclose(result, expected, rtol=2e-6)


def test_trapezoid_rule_multidim_zero_intervals():
    f = lambda x: x[:, 0]
    bounds = [(0.0, 1.0), (0.0, 1.0)]
    n = 0
    with pytest.raises(ValueError):
        trapezoid_rule_multidim(f, bounds, n)


def test_trapezoid_rule_multidim_single_interval():
    f = lambda x: x[:, 0] * x[:, 1]
    bounds = [(0.0, 2.0), (0.0, 3.0)]
    n = 1
    result = trapezoid_rule_multidim(f, bounds, n)
    expected = (1.0 * 1.5) * 2.0 * 3.0
    assert np.isclose(result, expected, rtol=1e-12)


def test_trapezoid_rule_multidim_large_n():
    f = lambda x: np.exp(x[:, 0] + x[:, 1])
    bounds = [(0.0, 1.0), (0.0, 1.0)]
    n = 100
    result = trapezoid_rule_multidim(f, bounds, n)
    expected = (np.e - 1) ** 2
    assert np.isclose(result, expected, rtol=2e-5)


def test_trapezoid_rule_multidim_per_point_function():
    f = lambda x: x[0] ** 2 + x[1] ** 2
    bounds = [(0.0, 1.0), (0.0, 1.0)]
    result = trapezoid_rule_multidim(f, bounds, 100)
    assert np.isclose(result, 2 / 3, rtol=1e-4)


def test_trapezoid_rule_multidim_reducing_per_point_f():
    # np.sum over the whole batch must not be mistaken for a constant integrand.
    per_point = lambda x: np.sum(x**2)
    vectorized = lambda x: np.sum(x**2, axis=1)
    bounds = [(0.0, 1.0), (0.0, 2.0)]
    result = trapezoid_rule_multidim(per_point, bounds, 4)
    assert np.isclose(result, trapezoid_rule_multidim(vectorized, bounds, 4), rtol=1e-12)
    assert np.isclose(result, 10 / 3, rtol=0.04)


def test_trapezoid_rule_multidim_integer_first_value():
    # The value at the first point is the int 0; the later halves must survive.
    per_point = lambda p: 0 if p[0] + p[1] < 0.5 else 1.5
    vectorized = lambda p: np.where(p[:, 0] + p[:, 1] < 0.5, 0.0, 1.5)
    bounds = [(0.0, 1.0), (0.0, 1.0)]
    result = trapezoid_rule_multidim(per_point, bounds, 10)
    assert np.isclose(result, trapezoid_rule_multidim(vectorized, bounds, 10), rtol=1e-12)


def test_trapezoid_rule_multidim_complex():
    f = lambda p: np.exp(1j * p[:, 0])
    result = trapezoid_rule_multidim(f, [(0.0, 1.0), (0.0, 1.0)], 20)
    assert np.isclose(result, (np.exp(1j) - 1) / 1j, rtol=1e-3)


def test_trapezoid_rule_infinite_limit():
    with pytest.raises(ValueError, match="finite"):
        trapezoid_rule(lambda x: np.exp(-(x**2)), 0.0, np.inf, 10)
    with pytest.raises(ValueError, match="finite"):
        trapezoid_rule_multidim(lambda p: 1.0, [(0.0, np.inf)], 10)


def test_trapezoid_rule_multidim_one_value_per_point():
    with pytest.raises(ValueError, match="one number"):
        trapezoid_rule_multidim(lambda p: 1.0 * p, [(0.0, 1.0), (0.0, 1.0)], 4)


def test_trapezoid_rule_wrong_shape_is_an_error():
    # A column of values must not be broadcast against the row of weights.
    with pytest.raises(ValueError):
        trapezoid_rule(lambda x: x.reshape(-1, 1), 0.0, 1.0, 10)
