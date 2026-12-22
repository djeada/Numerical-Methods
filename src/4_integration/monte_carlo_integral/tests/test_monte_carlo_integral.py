# test_monte_carlo_integral.py
import pytest
import numpy as np
from ..implementation.monte_carlo_integral import (
    monte_carlo_integral,
    monte_carlo_integral_multidim,
)


def test_monte_carlo_integral_constant():
    f = lambda x: 5.0
    a, b = 0.0, 10.0
    result = monte_carlo_integral(f, a, b, num_samples=100000)
    expected = 5.0 * (b - a)
    assert np.isclose(result, expected, rtol=1e-12)


def test_monte_carlo_integral_linear():
    f = lambda x: 2.0 * x + 3.0
    a, b = 0.0, 5.0
    result = monte_carlo_integral(f, a, b, num_samples=100000)
    expected = 2.0 * (b**2 - a**2) / 2 + 3.0 * (b - a)
    assert np.isclose(result, expected, rtol=5e-3)


def test_monte_carlo_integral_quadratic():
    f = lambda x: x**2
    a, b = 0.0, 3.0
    result = monte_carlo_integral(f, a, b, num_samples=1000000)
    expected = (b**3 - a**3) / 3
    assert np.isclose(result, expected, rtol=4e-3)


def test_monte_carlo_integral_sin():
    f = np.sin
    a, b = 0.0, np.pi
    result = monte_carlo_integral(f, a, b, num_samples=1000000)
    expected = 2.0
    assert np.isclose(result, expected, rtol=2e-3)


def test_monte_carlo_integral_multidim_constant():
    f = lambda x: 4.0
    bounds = ((0.0, 1.0), (0.0, 1.0))
    result = monte_carlo_integral_multidim(f, bounds, num_samples=100000)
    expected = 4.0 * 1.0 * 1.0
    assert np.isclose(result, expected, rtol=1e-12)


def test_monte_carlo_integral_multidim_linear():
    f = lambda x: x[0] + x[1]
    bounds = ((0.0, 2.0), (0.0, 3.0))
    result = monte_carlo_integral_multidim(f, bounds, num_samples=1000000)
    expected = 15
    assert np.isclose(result, expected, rtol=2e-3)


def test_monte_carlo_integral_multidim_quadratic():
    f = lambda x: x[0] ** 2 + x[1] ** 2
    bounds = ((0.0, 1.0), (0.0, 1.0))
    result = monte_carlo_integral_multidim(f, bounds, num_samples=1000000)
    expected = 1 / 3 + 1 / 3
    assert np.isclose(result, expected, rtol=3e-3)


def test_monte_carlo_integral_multidim_sin():
    f = lambda x: np.sin(x[0]) * np.sin(x[1])
    bounds = ((0.0, np.pi), (0.0, np.pi))
    result = monte_carlo_integral_multidim(f, bounds, num_samples=1000000)
    expected = 4.0
    assert np.isclose(result, expected, rtol=3e-3)


def test_monte_carlo_integral_zero_samples():
    f = lambda x: x
    a, b = 0.0, 1.0
    with pytest.raises(ValueError):
        monte_carlo_integral(f, a, b, num_samples=0)


def test_monte_carlo_integral_multidim_zero_samples():
    f = lambda x: x[0]
    bounds = ((0.0, 1.0),)
    with pytest.raises(ValueError):
        monte_carlo_integral_multidim(f, bounds, num_samples=0)


def test_monte_carlo_integral_negative_bounds():
    f = lambda x: x**2
    a, b = -2.0, 2.0
    result = monte_carlo_integral(f, a, b, num_samples=1000000)
    expected = 2 * (2.0**3) / 3
    assert np.isclose(result, expected, rtol=4e-3)


def test_monte_carlo_integral_narrow_range():
    f = lambda x: 1.0
    a, b = 0.0, 0.01
    result = monte_carlo_integral(f, a, b, num_samples=10000)
    expected = 0.01
    assert np.isclose(result, expected, rtol=1e-12)


def test_monte_carlo_integral_exponential():
    f = lambda x: np.exp(x)
    a, b = 0.0, 1.0
    result = monte_carlo_integral(f, a, b, num_samples=1000000)
    expected = np.e - 1
    assert np.isclose(result, expected, rtol=1.5e-3)


def test_monte_carlo_integral_negative_samples():
    f = lambda x: x
    a, b = 0.0, 1.0
    with pytest.raises(ValueError):
        monte_carlo_integral(f, a, b, num_samples=-1)


def test_monte_carlo_integral_multidim_3d():
    f = lambda x: 1.0
    bounds = ((0.0, 1.0), (0.0, 1.0), (0.0, 1.0))
    result = monte_carlo_integral_multidim(f, bounds, num_samples=100000)
    expected = 1.0
    assert np.isclose(result, expected, rtol=1e-12)


# The standard error of the estimate is V * std(f) / sqrt(N); the tolerances
# above are about four standard errors for the fixed default seed.


def test_monte_carlo_integral_default_seed_is_deterministic():
    f = np.sin
    first = monte_carlo_integral(f, 0.0, np.pi, num_samples=1000)
    second = monte_carlo_integral(f, 0.0, np.pi, num_samples=1000)
    assert first == second
    assert first == monte_carlo_integral(f, 0.0, np.pi, num_samples=1000, seed=0)


def test_monte_carlo_integral_seed_changes_samples():
    f = np.sin
    r1 = monte_carlo_integral(f, 0.0, np.pi, num_samples=1000, seed=1)
    r2 = monte_carlo_integral(f, 0.0, np.pi, num_samples=1000, seed=2)
    assert r1 != r2
    # 1000 samples: std error = pi * std(sin) / sqrt(N) ~ 0.04; allow ~5 sigma.
    assert abs(r1 - 2.0) < 0.2
    assert abs(r2 - 2.0) < 0.2


def test_monte_carlo_integral_seed_none_is_valid():
    f = lambda x: x**2
    result = monte_carlo_integral(f, 0.0, 1.0, num_samples=100000, seed=None)
    # std error ~ 0.298 / sqrt(1e5) ~ 9.4e-4; allow ~6 sigma.
    assert abs(result - 1 / 3) < 6e-3


def test_monte_carlo_integral_multidim_seed():
    f = lambda x: x[0] + x[1]
    bounds = ((0.0, 1.0), (0.0, 1.0))
    a = monte_carlo_integral_multidim(f, bounds, num_samples=1000, seed=3)
    b = monte_carlo_integral_multidim(f, bounds, num_samples=1000, seed=3)
    c = monte_carlo_integral_multidim(f, bounds, num_samples=1000, seed=4)
    assert a == b
    assert a != c


def test_monte_carlo_integral_error_scales_as_inverse_sqrt_n():
    # Averaged over seeds, the RMS error should drop by about 10x for 100x samples.
    f = lambda x: x**2
    exact = 1 / 3

    def rms(n):
        errs = [monte_carlo_integral(f, 0.0, 1.0, n, seed=s) - exact for s in range(40)]
        return np.sqrt(np.mean(np.square(errs)))

    ratio = rms(1000) / rms(100000)
    assert 5.0 < ratio < 20.0


def test_monte_carlo_integral_multidim_vectorized_matches_per_point():
    bounds = ((0.0, 1.0), (0.0, 2.0), (-1.0, 1.0))
    calls = []

    def vectorized(p):
        calls.append(p.shape)
        return p[:, 0] * p[:, 1] + p[:, 2] ** 2

    a = monte_carlo_integral_multidim(vectorized, bounds, 5000)
    b = monte_carlo_integral_multidim(lambda p: p[0] * p[1] + p[2] ** 2, bounds, 5000)
    assert np.isclose(a, b, rtol=1e-12)
    assert len(calls) == 2  # a small probe, then all points at once


@pytest.mark.parametrize("num_samples", [1, 2, 3, 4])
def test_monte_carlo_integral_multidim_as_many_points_as_dimensions(num_samples):
    # Given the 3 x 3 array of three points, x[0] + 10 * x[1] also has 3 entries.
    bounds = ((0.0, 1.0),) * 3
    a = monte_carlo_integral_multidim(lambda x: x[0] + 10 * x[1], bounds, num_samples)
    b = monte_carlo_integral_multidim(lambda x: x[:, 0] + 10 * x[:, 1], bounds, num_samples)
    p = np.random.default_rng(0).random((num_samples, 3))
    assert np.isclose(a, np.mean(p[:, 0] + 10 * p[:, 1]), rtol=1e-12)
    assert np.isclose(b, a, rtol=1e-12)


def test_monte_carlo_integral_multidim_reducing_per_point_f():
    bounds = ((0.0, 1.0), (0.0, 1.0))
    a = monte_carlo_integral_multidim(lambda x: np.sum(x**2), bounds, 1000)
    b = monte_carlo_integral_multidim(lambda x: np.sum(x**2, axis=1), bounds, 1000)
    assert np.isclose(a, b, rtol=1e-12)


def test_monte_carlo_integral_multidim_integer_first_value():
    # The first sample gives the int 0; the later values 1.5 must survive.
    f = lambda p: 0 if p[0] > 0.6 else 1.5
    result = monte_carlo_integral_multidim(f, ((0.0, 1.0), (0.0, 1.0)), 10000)
    assert np.isclose(result, 0.9, rtol=0.05)


def test_monte_carlo_integral_multidim_one_value_per_point():
    with pytest.raises(ValueError, match="one number"):
        monte_carlo_integral_multidim(lambda p: 1.0 * p, ((0.0, 1.0), (0.0, 1.0)), 10)


def test_monte_carlo_integral_reversed_limits():
    f = lambda x: x**2
    forward = monte_carlo_integral(f, 0.0, 1.0, 100000)
    backward = monte_carlo_integral(f, 1.0, 0.0, 100000)
    assert np.isclose(forward, 1 / 3, rtol=1e-2)
    assert np.isclose(backward, -1 / 3, rtol=1e-2)


def test_monte_carlo_integral_infinite_limit():
    with pytest.raises(ValueError, match="finite"):
        monte_carlo_integral(lambda x: np.exp(-(x**2)), 0.0, np.inf, 10)
    with pytest.raises(ValueError, match="finite"):
        monte_carlo_integral_multidim(lambda p: 1.0, ((0.0, np.inf),), 10)


def test_monte_carlo_integral_return_error():
    x = np.random.default_rng(0).uniform(1.0, 3.0, 500)
    value, error = monte_carlo_integral(np.log, 1.0, 3.0, 500, return_error=True)
    assert value == monte_carlo_integral(np.log, 1.0, 3.0, 500)
    assert np.isclose(error, 2 * np.log(x).std(ddof=1) / np.sqrt(500), rtol=1e-12)
    # reversed limits: the estimate changes sign, the error does not
    assert monte_carlo_integral(np.log, 3.0, 1.0, 500, return_error=True)[1] > 0
    assert monte_carlo_integral(lambda x: 5.0, 0.0, 2.0, 10, return_error=True) == (10.0, 0.0)


def test_monte_carlo_integral_multidim_return_error():
    f = lambda p: p[:, 0] * p[:, 1]
    bounds = ((0.0, 2.0), (0.0, 1.0))
    value, error = monte_carlo_integral_multidim(f, bounds, 10000, return_error=True)
    assert value == monte_carlo_integral_multidim(f, bounds, 10000)
    # V^2 (E[f^2] - E[f]^2) = 4 (4/9 - 1/4) = 7/9
    assert np.isclose(error, np.sqrt(7 / 9) / 100, rtol=0.03)
    assert abs(value - 1.0) < 4 * error


def test_monte_carlo_integral_return_error_single_sample():
    with pytest.raises(ValueError, match="two samples"):
        monte_carlo_integral(np.sin, 0.0, 1.0, 1, return_error=True)
