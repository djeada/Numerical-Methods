# test_backward_difference.py
import pytest
import numpy as np
from ..implementation.backward_difference import (
    backward_difference,
    backward_difference_gradient,
)


def test_backward_difference_constant():
    f = lambda x: 5.0
    x = 2.0
    result = backward_difference(f, x)
    expected = 0.0
    assert np.isclose(result, expected, rtol=1e-4)


def test_backward_difference_linear():
    f = lambda x: 2.0 * x + 3.0
    x = 1.0
    result = backward_difference(f, x)
    expected = 2.0
    assert np.isclose(result, expected, rtol=1e-4)


def test_backward_difference_quadratic():
    f = lambda x: x**2
    x = 3.0
    result = backward_difference(f, x)
    expected = 2 * x
    assert np.isclose(result, expected, rtol=1e-4)


def test_backward_difference_sin():
    f = np.sin
    x = np.pi / 4
    result = backward_difference(f, x)
    expected = np.cos(x)
    assert np.isclose(result, expected, rtol=1e-4)


def test_backward_difference_h_small():
    f = lambda x: x**3
    x = 2.0
    h = 1e-8
    result = backward_difference(f, x, h)
    expected = 3 * x**2
    assert np.isclose(result, expected, rtol=1e-4)


def test_backward_difference_gradient_constant():
    f = lambda x: 5.0
    x = np.array([1.0, 2.0, 3.0])
    result = backward_difference_gradient(f, x)
    expected = np.zeros_like(x)
    assert np.allclose(result, expected, rtol=1e-4)


def test_backward_difference_gradient_linear():
    f = lambda x: 2.0 * x[0] + 3.0 * x[1]
    x = np.array([1.0, 2.0])
    result = backward_difference_gradient(f, x)
    expected = np.array([2.0, 3.0])
    assert np.allclose(result, expected, rtol=1e-4)


def test_backward_difference_gradient_quadratic():
    def f(x):
        return x[0] ** 2 + 3 * x[1] ** 2

    x = np.array([2.0, 3.0])
    result = backward_difference_gradient(f, x)
    expected = np.array([2 * x[0], 6 * x[1]])
    assert np.allclose(result, expected, rtol=1e-4)


def test_backward_difference_gradient_sin():
    def f(x):
        return np.sin(x[0]) + np.cos(x[1])

    x = np.array([np.pi / 3, np.pi / 6])
    result = backward_difference_gradient(f, x)
    expected = np.array([np.cos(x[0]), -np.sin(x[1])])
    assert np.allclose(result, expected, rtol=1e-4)


def test_backward_difference_gradient_mixed():
    def f(x):
        return x[0] * x[1] + x[2] ** 3

    x = np.array([1.0, 2.0, 3.0])
    result = backward_difference_gradient(f, x)
    expected = np.array([x[1], x[0], 3 * x[2] ** 2])
    assert np.allclose(result, expected, rtol=1e-4)


def test_backward_difference_gradient_high_dimensions():
    def f(x):
        return np.sum(x**2)

    x = np.random.default_rng(0).random(10)
    result = backward_difference_gradient(f, x)
    expected = 2 * x
    assert np.allclose(result, expected, rtol=0.0, atol=2e-5)  # error = h*f''/2 = 1e-5


def test_backward_difference_gradient_zero_vector():
    def f(x):
        return np.dot(x, x)

    x = np.zeros(5)
    result = backward_difference_gradient(f, x)
    expected = np.zeros_like(x)
    assert np.allclose(result, expected, atol=1e-4)


def test_backward_difference_gradient_single_element():
    def f(x):
        return x[0] ** 2

    x = np.array([3.0])
    result = backward_difference_gradient(f, x)
    expected = np.array([2 * x[0]])
    assert np.allclose(result, expected, rtol=1e-4)


def test_backward_difference_gradient_non_differentiable():
    def f(x):
        return np.abs(x[0])

    x = np.array([0.0])
    result = backward_difference_gradient(f, x, h=1e-5)
    expected = np.array([-1.0])
    assert np.isclose(result, expected, rtol=1e-4)


def test_backward_difference_gradient_complex_function():
    def f(x):
        return np.exp(x[0] * x[1])

    x = np.array([1.0, 2.0])
    result = backward_difference_gradient(f, x)
    expected = np.array([x[1] * np.exp(x[0] * x[1]), x[0] * np.exp(x[0] * x[1])])
    assert np.allclose(result, expected, rtol=1e-4)


def test_backward_difference_gradient_negative_values():
    def f(x):
        return x[0] ** 3 - x[1] ** 2

    x = np.array([-1.0, -2.0])
    result = backward_difference_gradient(f, x)
    expected = np.array([3 * x[0] ** 2, -2 * x[1]])
    assert np.allclose(result, expected, rtol=1e-4)


def test_backward_difference_gradient_high_precision():
    def f(x):
        return x[0] ** 4 + x[1] ** 4

    x = np.array([1.0, 1.0])
    result = backward_difference_gradient(f, x, h=1e-10)
    expected = np.array([4 * x[0] ** 3, 4 * x[1] ** 3])
    assert np.allclose(result, expected, rtol=1e-4)


def test_backward_difference_gradient_accepts_integer_points():
    # x[i] +/- h used to be truncated when x was an integer array.
    gradient = backward_difference_gradient(lambda p: p[0] ** 2 + 3 * p[1], np.array([1, 2]))
    assert np.allclose(gradient, [2.0, 3.0], atol=1e-4)


def test_backward_difference_lost_step_raises():
    # Near 1e12 neighbouring floats are 1e-4 apart, so x - 1e-5 is x again.
    with pytest.raises(ValueError, match="larger h"):
        backward_difference(lambda x: x**2, 1e12)
    with pytest.raises(ValueError, match="larger h"):
        backward_difference_gradient(lambda p: p[0] + p[1], np.array([1.0, 1e12]))
    assert np.isclose(backward_difference(lambda x: x**2, 1e12, h=1e4), 2e12, rtol=1e-6)


def test_backward_difference_divides_by_the_step_really_taken():
    # Near 1e10 the step 1e-5 is rounded to 0.95e-5.
    assert backward_difference(lambda x: x, 1e10) == 1.0
    assert np.all(backward_difference_gradient(lambda p: p[0], np.array([1e10])) == 1.0)


def test_backward_difference_single_precision_input():
    assert np.isclose(backward_difference(lambda x: x**2, np.float32(3)), 6.0, rtol=1e-5)


def test_backward_difference_gradient_of_a_matrix():
    x = np.array([[1.0, 2.0], [3.0, 4.0]])
    result = backward_difference_gradient(lambda m: np.sum(m**2), x)
    assert np.allclose(result, 2 * x, atol=1e-4)


def test_backward_difference_gradient_number_of_evaluations():
    calls = []

    def f(p):
        calls.append(p)
        return np.sum(p**2)

    backward_difference_gradient(f, np.arange(3.0))
    assert len(calls) == 4
