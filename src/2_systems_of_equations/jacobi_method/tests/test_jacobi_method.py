# test_jacobi_method.py
import warnings

import pytest
import numpy as np
from ..implementation.jacobi_method import jacobi_method


def test_jacobi_identity():
    A = np.eye(3)
    b = np.array([1, 2, 3], dtype=float)
    x = jacobi_method(A, b)
    expected = b
    assert np.allclose(x, expected)


def test_jacobi_diagonal():
    A = np.diag([2, 3, 4])
    b = np.array([4, 9, 16], dtype=float)
    x = jacobi_method(A, b)
    expected = np.array([2, 3, 4], dtype=float)
    assert np.allclose(x, expected)


def test_jacobi_symmetric_positive_definite():
    A = np.array([[4, 1, 2], [1, 3, 1], [2, 1, 3]], dtype=float)
    b = np.array([4, 5, 6], dtype=float)
    x = jacobi_method(A, b)
    expected = np.linalg.solve(A, b)
    assert np.allclose(x, expected, atol=1e-8)


def test_jacobi_spd_but_not_guaranteed_to_converge():
    # SPD (eigenvalues 2.8, 0.1, 0.1) but not diagonally dominant: the Jacobi
    # iteration matrix has spectral radius 1.8 > 1, so Jacobi diverges even
    # though the system is perfectly solvable. SPD alone is not sufficient.
    A = np.full((3, 3), 0.9) + 0.1 * np.eye(3)
    assert np.all(np.linalg.eigvalsh(A) > 0)
    D = np.diag(np.diag(A))
    rho = max(abs(np.linalg.eigvals(np.eye(3) - np.linalg.solve(D, A))))
    assert rho > 1
    b = np.array([1.0, 2.0, 3.0])
    with pytest.raises(ValueError, match="did not converge"):
        jacobi_method(A, b, max_iterations=500)


def test_jacobi_non_diagonally_dominant():
    A = np.array([[1, 2], [3, 4]], dtype=float)
    b = np.array([5, 11], dtype=float)
    with pytest.raises(ValueError):
        jacobi_method(A, b, max_iterations=10)


def test_jacobi_convergence():
    A = np.array([[5, -2, 3], [-3, 9, 1], [2, -1, -7]], dtype=float)
    b = np.array([-1, 2, 3], dtype=float)
    x = jacobi_method(A, b)
    expected = np.linalg.solve(A, b)
    assert np.allclose(x, expected, atol=1e-6)


def test_jacobi_zero_diagonal():
    A = np.array([[0, 1], [1, 2]], dtype=float)
    b = np.array([1, 2], dtype=float)
    with pytest.raises(ValueError):
        jacobi_method(A, b)


def test_jacobi_large_system():
    np.random.seed(0)
    A = np.random.rand(10, 10) + 10 * np.eye(10)
    b = np.random.rand(10)
    x = jacobi_method(A, b)
    expected = np.linalg.solve(A, b)
    assert np.allclose(x, expected, atol=1e-8)


def test_jacobi_single_variable():
    A = np.array([[5]], dtype=float)
    b = np.array([10], dtype=float)
    x = jacobi_method(A, b)
    expected = np.array([2], dtype=float)
    assert np.allclose(x, expected)


def test_jacobi_multiple_iterations():
    A = np.array([[3, 1], [1, 2]], dtype=float)
    b = np.array([9, 8], dtype=float)
    x = jacobi_method(A, b, epsilon=1e-10, max_iterations=1000)
    expected = np.linalg.solve(A, b)
    assert np.allclose(x, expected, atol=1e-10)


def test_jacobi_no_initial_guess():
    A = np.array([[4, 1], [2, 3]], dtype=float)
    b = np.array([1, 2], dtype=float)
    x = jacobi_method(A, b)
    expected = np.linalg.solve(A, b)
    assert np.allclose(x, expected, atol=1e-8)


def test_jacobi_with_initial_guess():
    A = np.array([[4, 1], [2, 3]], dtype=float)
    b = np.array([1, 2], dtype=float)
    x0 = np.array([0, 0], dtype=float)
    x = jacobi_method(A, b, x0=x0)
    expected = np.linalg.solve(A, b)
    assert np.allclose(x, expected, atol=1e-8)


def test_jacobi_non_square():
    A = np.array([[1, 2, 3], [4, 5, 6]], dtype=float)
    b = np.array([7, 8], dtype=float)
    with pytest.raises(ValueError):
        jacobi_method(A, b)


def test_jacobi_no_solution():
    A = np.array([[1, 2], [2, 4]], dtype=float)
    b = np.array([3, 7], dtype=float)
    with pytest.raises(ValueError):
        jacobi_method(A, b, max_iterations=100)


def test_jacobi_zero_vector():
    A = np.array([[2, 1], [1, 3]], dtype=float)
    b = np.array([0, 0], dtype=float)
    x = jacobi_method(A, b)
    expected = np.array([0, 0], dtype=float)
    assert np.allclose(x, expected)


def test_jacobi_negative_values():
    A = np.array([[5, -2], [-1, 3]], dtype=float)
    b = np.array([7, 4], dtype=float)
    x = jacobi_method(A, b)
    expected = np.linalg.solve(A, b)
    assert np.allclose(x, expected, atol=1e-8)


def test_jacobi_fractional():
    A = np.array([[0.5, 0.2], [0.1, 0.3]], dtype=float)
    b = np.array([1.1, 0.7], dtype=float)
    x = jacobi_method(A, b)
    expected = np.linalg.solve(A, b)
    assert np.allclose(x, expected, atol=1e-8)


def test_jacobi_high_precision():
    A = np.array([[10, 1], [2, 10]], dtype=float)
    b = np.array([11, 12], dtype=float)
    x = jacobi_method(A, b, epsilon=1e-12, max_iterations=1000)
    expected = np.linalg.solve(A, b)
    assert np.allclose(x, expected, atol=1e-12)


def test_jacobi_non_convergent():
    A = np.array([[1, 2], [3, 4]], dtype=float)
    b = np.array([5, 6], dtype=float)
    with pytest.raises(ValueError):
        jacobi_method(A, b, epsilon=1e-10, max_iterations=50)


def test_jacobi_tolerance_bounds_the_error_when_convergence_is_slow():
    # Heat in a rod: steps become tiny long before the error does.
    n = 40
    A = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    b = np.eye(n)[0]
    x = jacobi_method(A, b, epsilon=1e-6, max_iterations=20000)
    assert np.abs(x - np.linalg.solve(A, b)).max() < 1.1e-6 * np.abs(x).max()


@pytest.mark.parametrize("scale", [1e-12, 1, 1e12])
def test_jacobi_accuracy_does_not_depend_on_units(scale):
    A = np.array([[5, -1], [7, 8]], dtype=float)
    b = scale * np.array([6.0, 20.0])
    assert np.allclose(jacobi_method(A, b), np.linalg.solve(A, b), rtol=2e-8, atol=0)


def test_jacobi_divergence_is_reported_without_overflow():
    A = np.array([[1, 3], [2, -1]], dtype=float)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with pytest.raises(ValueError, match="did not converge: the steps"):
            jacobi_method(A, np.array([7.0, 5.0]))


def test_jacobi_infinite_tolerance_does_one_sweep():
    A = np.array([[4, 1], [2, 3]], dtype=float)
    b = np.array([1, 2], dtype=float)
    x = jacobi_method(A, b, x0=np.array([1.0, 1.0]), epsilon=np.inf)
    assert np.allclose(x, [0, 0])


def test_jacobi_zero_right_hand_side_with_nonzero_start():
    A = np.array([[4, 1], [2, 3]], dtype=float)
    x = jacobi_method(A, np.zeros(2), x0=np.array([1.0, 1.0]))
    assert np.allclose(x, 0, atol=2e-8)


def test_jacobi_complex():
    A = np.array([[4, 1j], [1, 3]])
    b = np.array([1.0, 2.0])
    assert np.allclose(jacobi_method(A, b), np.linalg.solve(A, b))


def test_jacobi_column_vector_right_hand_side_is_refused():
    # It would broadcast to a matrix of iterates.
    with pytest.raises(ValueError, match="vectors"):
        jacobi_method(np.array([[4.0, 1], [2, 3]]), np.array([[1.0], [2.0]]))
