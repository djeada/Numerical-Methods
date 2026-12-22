# test_least_squares.py
import pytest
import numpy as np
from ..implementation.least_squares import least_squares


def test_least_squares_simple():
    A = np.array([[1, 1], [1, 2], [2, 2]])
    b = np.array([4, 5, 6])
    x = least_squares(A, b)
    expected = np.linalg.lstsq(A, b, rcond=None)[0]
    assert np.allclose(x, expected, atol=1e-8)


def test_least_squares_overdetermined():
    A = np.array([[1, 1], [1, 2], [1, 3], [1, 4]])
    b = np.array([2, 3, 4, 5])
    x = least_squares(A, b)
    expected = np.linalg.lstsq(A, b, rcond=None)[0]
    assert np.allclose(x, expected, atol=1e-8)


def test_least_squares_exact_solution():
    A = np.array([[2, 1], [1, -1]])
    b = np.array([1, -1])
    x = least_squares(A, b)
    expected = np.linalg.lstsq(A, b, rcond=None)[0]
    assert np.allclose(x, expected, atol=1e-8)


def test_least_squares_singular():
    A = np.array([[1, 2], [2, 4], [3, 6]])
    b = np.array([2, 4, 6])
    with pytest.raises(ValueError):
        least_squares(A, b)


def test_least_squares_non_square():
    A = np.array([[1, 2, 3], [4, 5, 6]])
    b = np.array([7, 8])
    with pytest.raises(ValueError):
        least_squares(A, b)


def test_least_squares_zero_vector():
    A = np.array([[1, 2], [3, 4]])
    b = np.array([0, 0])
    x = least_squares(A, b)
    expected = np.array([0, 0])
    assert np.allclose(x, expected, atol=1e-8)


def test_least_squares_large_matrix():
    np.random.seed(0)
    A = np.random.rand(100, 10)
    x_true = np.random.rand(10)
    b = A @ x_true + np.random.randn(100) * 0.01
    x_est = least_squares(A, b)
    # Must be the exact least-squares solution ...
    assert np.allclose(x_est, np.linalg.lstsq(A, b, rcond=None)[0], atol=1e-8)
    # ... which, with noise sigma = 0.01, recovers the generating vector.
    assert np.allclose(x_est, x_true, atol=1e-2)


def test_least_squares_single_variable():
    A = np.array([[1], [2], [3]])
    b = np.array([2, 4, 6])
    x = least_squares(A, b)
    expected = np.array([2.0])
    assert np.allclose(x, expected, atol=1e-8)


def test_least_squares_with_intercept_design_matrix():
    x = np.linspace(0, 10, 11)
    A = np.column_stack((np.ones_like(x), x))
    b = 2 + 0.5 * x
    coefficients = least_squares(A, b)
    expected = np.array([2.0, 0.5])
    assert np.allclose(coefficients, expected, atol=1e-10)


def test_least_squares_negative_values():
    A = np.array([[1, -1], [-1, 1], [1, 1]])
    b = np.array([0, 0, 2])
    x = least_squares(A, b)
    expected = np.linalg.lstsq(A, b, rcond=None)[0]
    assert np.allclose(x, expected, atol=1e-8)


def test_least_squares_fractional_solution():
    A = np.array([[0.5, 1.5], [1.0, 2.0], [1.5, 2.5]])
    b = np.array([1.0, 2.0, 3.0])
    x = least_squares(A, b)
    expected = np.linalg.lstsq(A, b, rcond=None)[0]
    assert np.allclose(x, expected, atol=1e-8)


def test_least_squares_high_precision():
    A = np.array([[1.0000001, 1.0000002], [1.0000003, 1.0000004]])
    b = np.array([2.0000003, 2.0000007])
    # The condition number is 2e14, so A^T A holds no digits of the solution.
    with pytest.raises(ValueError, match="lstsq"):
        least_squares(A, b)


def test_least_squares_inconsistent_system():
    A = np.array([[1, 2], [2, 4], [3, 6]])
    b = np.array([1, 2, 5])
    with pytest.raises(ValueError):
        least_squares(A, b)


def test_least_squares_zero_rows_allowed():
    # A zero row adds nothing to A^T A or A^T b, whatever the value of b_i.
    A = np.array([[1, 2], [0, 0], [3, 4]])
    for b_zero in (0.0, 7.0):
        b = np.array([5, b_zero, 11])
        x = least_squares(A, b)
        expected = np.linalg.lstsq(A, b, rcond=None)[0]
        assert np.allclose(x, expected, atol=1e-8)
    assert np.allclose(x, [1.0, 2.0], atol=1e-8)


def test_least_squares_zero_column_rejected():
    # An all-zero column makes the matrix rank deficient.
    A = np.array([[1, 0], [2, 0], [3, 0]])
    b = np.array([1, 2, 3])
    with pytest.raises(ValueError):
        least_squares(A, b)


def test_least_squares_exact_match():
    A = np.array([[1, 0], [0, 1]])
    b = np.array([3, 4])
    x = least_squares(A, b)
    expected = np.array([3, 4])
    assert np.allclose(x, expected, atol=1e-8)


def test_least_squares_multiple_answers():
    A = np.array([[1, 1], [2, 2]])
    b = np.array([2, 4])
    with pytest.raises(ValueError):
        least_squares(A, b)


def test_least_squares_proportional_columns_rejected():
    A = np.array([[1, 1.0001], [2, 2.0002], [3, 3.0003]])
    b = np.array([2.0001, 4.0002, 6.0003])
    with pytest.raises(ValueError, match="dependent"):
        least_squares(A, b)


@pytest.mark.filterwarnings("error")
def test_least_squares_nearly_dependent_columns_rejected():
    A = np.array([[1, 1], [1, 1 + 1e-8], [1, 1 - 1e-8]])
    with pytest.raises(ValueError, match="QR or SVD"):
        least_squares(A, A @ [1, 2])


def test_least_squares_accepted_solutions_are_accurate():
    # Whatever passes the condition test must have about three correct digits.
    t = np.linspace(0, 1, 50)
    for degree in range(1, 14):
        V = np.vander(t, degree + 1, increasing=True)
        try:
            x = least_squares(V, V.sum(axis=1))
        except ValueError:
            assert degree > 6
        else:
            assert np.allclose(x, 1, atol=1e-3)


@pytest.mark.parametrize("unit", [1e9, 1e-9, 1e-200])
def test_least_squares_does_not_depend_on_column_units(unit):
    A = np.array([[1, 1], [1, 2], [1, 3], [1, 4.0]]) * [1, unit]
    x = least_squares(A, A[:, 0] * 5 + A[:, 1] / unit * 2)
    assert np.allclose(x * [1, unit], [5, 2], rtol=1e-10)


def test_least_squares_lists_and_complex():
    assert np.allclose(least_squares([[1, 0], [1, 1], [1, 2]], [1, 3, 5]), [1, 2])
    A = np.array([[1, 1j], [1, 2], [0, 1]])
    b = np.array([1, 2j, 3])
    assert np.allclose(least_squares(A, b), np.linalg.lstsq(A, b, rcond=None)[0])


def test_least_squares_rejects_nan():
    with pytest.raises(ValueError, match="finite"):
        least_squares([[1, np.nan], [1, 2], [1, 3]], [1, 2, 3])
