# test_linear_interpolation.py
import pytest
import numpy as np
from ..implementation.linear_interpolation import linear_interpolation


def test_linear_interpolation_basic():
    x = np.array([0, 1, 2, 3])
    y = np.array([0, 1, 4, 9])
    point = 1.5
    result = linear_interpolation(x, y, point)
    expected = 2.5
    assert np.isclose(result, expected, atol=1e-6)


def test_linear_interpolation_exact_point():
    x = np.array([0, 1, 2, 3])
    y = np.array([0, 1, 4, 9])
    point = 2
    result = linear_interpolation(x, y, point)
    expected = 4
    assert np.isclose(result, expected, atol=1e-6)


def test_linear_interpolation_start_point():
    x = np.array([0, 1, 2, 3])
    y = np.array([0, 1, 4, 9])
    point = 0
    result = linear_interpolation(x, y, point)
    expected = 0
    assert np.isclose(result, expected, atol=1e-6)


def test_linear_interpolation_end_point():
    x = np.array([0, 1, 2, 3])
    y = np.array([0, 1, 4, 9])
    point = 3
    result = linear_interpolation(x, y, point)
    expected = 9
    assert np.isclose(result, expected, atol=1e-6)


def test_linear_interpolation_out_of_bounds_low():
    x = np.array([1, 2, 3])
    y = np.array([2, 4, 6])
    point = 0
    with pytest.raises(ValueError):
        linear_interpolation(x, y, point)


def test_linear_interpolation_out_of_bounds_high():
    x = np.array([1, 2, 3])
    y = np.array([2, 4, 6])
    point = 4
    with pytest.raises(ValueError):
        linear_interpolation(x, y, point)


def test_linear_interpolation_non_equal_lengths():
    x = np.array([0, 1, 2])
    y = np.array([0, 1])
    point = 1
    with pytest.raises(ValueError):
        linear_interpolation(x, y, point)


def test_linear_interpolation_insufficient_points():
    x = np.array([0])
    y = np.array([0])
    point = 0
    with pytest.raises(ValueError):
        linear_interpolation(x, y, point)


def test_linear_interpolation_unsorted_x():
    x = np.array([0, 2, 1, 3])
    y = np.array([0, 4, 1, 9])
    point = 1.5
    with pytest.raises(ValueError):
        linear_interpolation(x, y, point)


def test_linear_interpolation_negative_values():
    x = np.array([-3, -2, -1, 0])
    y = np.array([9, 4, 1, 0])
    point = -1.5
    result = linear_interpolation(x, y, point)
    expected = 2.5
    assert np.isclose(result, expected, atol=1e-6)


def test_linear_interpolation_float_precision():
    x = np.array([0.0, 1.0, 2.0, 3.0])
    y = np.array([0.0, 1.0, 4.0, 9.0])
    point = 1.999999
    result = linear_interpolation(x, y, point)
    expected = 3.999996
    assert np.isclose(result, expected, atol=1e-5)


def test_linear_interpolation_multiple_segments():
    x = np.linspace(0, 10, 11)
    y = x ** 2
    point = 7.3
    result = linear_interpolation(x, y, point)
    expected = 7 ** 2 + (8 ** 2 - 7 ** 2) * 0.3
    assert np.isclose(result, expected, atol=1e-6)


def test_linear_interpolation_duplicate_x_values():
    x = np.array([0, 1, 1, 2, 3])
    y = np.array([0, 1, 1, 4, 9])
    point = 1
    with pytest.raises(ValueError):
        linear_interpolation(x, y, point)


def test_linear_interpolation_large_dataset():
    x = np.linspace(0, 1000, 1001)
    y = np.sin(x)
    point = 523.456
    result = linear_interpolation(x, y, point)
    expected = np.sin(523.456)
    assert np.isclose(result, expected, atol=0.2)


def test_linear_interpolation_exact_match_in_middle():
    x = np.array([0, 1, 2, 3, 4])
    y = np.array([0, 1, 4, 9, 16])
    point = 2
    result = linear_interpolation(x, y, point)
    expected = 4
    assert np.isclose(result, expected, atol=1e-6)


def test_linear_interpolation_multiple_queries():
    x = np.array([0, 1, 2, 3, 4])
    y = np.array([0, 1, 4, 9, 16])
    points = [0.5, 1.5, 2.5, 3.5]
    expected = [0.5, 2.5, 6.5, 12.5]
    results = [linear_interpolation(x, y, p) for p in points]
    assert np.allclose(results, expected, atol=1e-6)


def test_linear_interpolation_accepts_lists_and_narrow_integers():
    assert np.isclose(linear_interpolation([1, 2], [3, 4], 1.5), 3.5)
    x = np.array([1, 2], dtype=np.uint8)
    y = np.array([200, 100], dtype=np.uint8)  # 100 - 200 wraps around in uint8
    assert np.isclose(linear_interpolation(x, y, 1.5), 150)
    x = np.array([-100, 100], dtype=np.int8)
    assert np.isclose(linear_interpolation(x, [0, 100], 50), 75)


def test_linear_interpolation_unsigned_decreasing_x_rejected():
    with pytest.raises(ValueError, match="increasing"):
        linear_interpolation(np.array([5, 1], dtype=np.uint8), [3, 4], 2)


def test_linear_interpolation_keeps_nanosecond_time_stamps_exact():
    start = 1_700_000_000_000_000_000
    x = np.array([start, start + 100])
    assert np.isclose(linear_interpolation(x, [0.0, 1.0], start + 25), 0.25)
