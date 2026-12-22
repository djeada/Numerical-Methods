# test_power_method.py
import pytest
import numpy as np
from ..implementation.power_method import power_method


def test_power_method_identity():
    A = np.eye(3)
    eigenvalue, eigenvector = power_method(A)
    assert np.isclose(eigenvalue, 1.0)
    # Every direction is an eigenvector; only the length is determined.
    assert np.isclose(np.linalg.norm(eigenvector), 1.0)


def test_power_method_diagonal():
    A = np.diag([1, 3, 2])
    eigenvalue, eigenvector = power_method(A)
    assert np.isclose(eigenvalue, 3.0)
    assert np.allclose(eigenvector, np.array([0, 1, 0]), atol=1e-3)


def test_power_method_symmetric():
    A = np.array([[2, 1], [1, 2]], dtype=float)
    eigenvalue, eigenvector = power_method(A)
    expected_eigenvalue = 3.0
    expected_eigenvector = np.array([1, 1]) / np.sqrt(2)
    assert np.isclose(eigenvalue, expected_eigenvalue)
    assert np.allclose(np.abs(eigenvector), np.abs(expected_eigenvector))


def test_power_method_non_symmetric():
    A = np.array([[0, 1], [-2, -3]], dtype=float)
    eigenvalue, eigenvector = power_method(A)
    expected_eigenvalues = np.linalg.eigvals(A)
    dominant_eigenvalue = max(expected_eigenvalues, key=lambda x: np.abs(x))
    assert np.isclose(eigenvalue, dominant_eigenvalue)
    expected_eigenvector = np.linalg.eig(A)[1][
        :, np.argmax(np.abs(expected_eigenvalues))
    ]
    assert np.allclose(np.abs(eigenvector), np.abs(expected_eigenvector))


def test_power_method_singular_matrix():
    A = np.array([[2, 4], [1, 2]], dtype=float)
    eigenvalue, eigenvector = power_method(A)
    expected_eigenvalues = np.linalg.eigvals(A)
    dominant_eigenvalue = max(expected_eigenvalues, key=lambda x: np.abs(x))
    assert np.isclose(eigenvalue, dominant_eigenvalue)
    expected_eigenvector = np.linalg.eig(A)[1][
        :, np.argmax(np.abs(expected_eigenvalues))
    ]
    assert np.allclose(np.abs(eigenvector), np.abs(expected_eigenvector))


def test_power_method_zero_matrix():
    A = np.zeros((3, 3))
    with pytest.raises(ValueError):
        power_method(A)


def test_power_method_rank_deficient():
    A = np.array([[1, 2, 3], [2, 4, 6], [3, 6, 9]], dtype=float)
    eigenvalue, eigenvector = power_method(A)
    assert np.isclose(eigenvalue, 14.0)
    expected_eigenvector = np.array([1, 2, 3]) / np.sqrt(14)
    assert np.allclose(np.abs(eigenvector), np.abs(expected_eigenvector))


def test_power_method_single_element():
    A = np.array([[5]], dtype=float)
    eigenvalue, eigenvector = power_method(A)
    assert np.isclose(eigenvalue, 5.0)
    assert np.isclose(eigenvector, 1.0)


def test_power_method_random_matrix():
    np.random.seed(0)
    A = np.random.rand(4, 4)
    eigenvalue, eigenvector = power_method(A)
    expected_eigenvalue = max(np.linalg.eigvals(A), key=lambda x: np.abs(x))
    assert np.isclose(eigenvalue, expected_eigenvalue, atol=1e-6)


def test_power_method_convergence():
    A = np.array([[4, 1], [2, 3]], dtype=float)
    eigenvalue, eigenvector = power_method(A, tol=1e-10, max_iterations=1000)
    expected_eigenvalue = 5.0
    expected_eigenvector = np.array([1, 1]) / np.sqrt(2)
    assert np.isclose(eigenvalue, expected_eigenvalue)
    assert np.allclose(np.abs(eigenvector), np.abs(expected_eigenvector))


def test_power_method_non_convergent():
    # Defective matrix (single Jordan block): convergence to the eigenvector is
    # sublinear, so the eigenvalue estimate does not settle within the default
    # tolerance and iteration budget.
    A = np.array([[1, 1], [0, 1]], dtype=float)
    with pytest.raises(ValueError, match="did not converge"):
        power_method(A)


def test_power_method_max_iterations_exhausted():
    # A well-conditioned problem still fails when given too few iterations.
    A = np.array([[4, 1], [2, 3]], dtype=float)
    x0 = np.array([1, 0], dtype=float)
    with pytest.raises(ValueError, match="did not converge"):
        power_method(A, x0=x0, tol=1e-14, max_iterations=2)


def test_power_method_initial_guess():
    A = np.array([[3, 2], [2, 3]], dtype=float)
    x0 = np.array([1, 0], dtype=float)
    eigenvalue, eigenvector = power_method(A, x0=x0)
    expected_eigenvalue = 5.0
    expected_eigenvector = np.array([1, 1]) / np.sqrt(2)
    assert np.isclose(eigenvalue, expected_eigenvalue)
    assert np.allclose(np.abs(eigenvector), np.abs(expected_eigenvector))


def test_power_method_negative_eigenvalue():
    A = np.array([[-2, 0], [0, -3]], dtype=float)
    eigenvalue, eigenvector = power_method(A)
    expected_eigenvalue = -3.0
    expected_eigenvector = np.array([0, 1])
    assert np.isclose(eigenvalue, expected_eigenvalue)
    assert np.allclose(eigenvector, expected_eigenvector, atol=1e-3)


def test_power_method_high_dimensions():
    np.random.seed(1)
    A = np.random.rand(10, 10)
    eigenvalue, eigenvector = power_method(A)
    expected_eigenvalue = max(np.linalg.eigvals(A), key=lambda x: np.abs(x))
    assert np.isclose(eigenvalue, expected_eigenvalue, atol=1e-6)


def test_power_method_complex_dominant_eigenvalues():
    # Rotation by 90 degrees: eigenvalues +-i. The Rayleigh quotient is always 0,
    # which must not be reported as converged.
    A = np.array([[0, -1], [1, 0]], dtype=float)
    with pytest.raises(ValueError, match="did not converge"):
        power_method(A)


def test_power_method_default_start_is_not_an_eigenvector():
    # (1, 1) is an eigenvector of this matrix for the smaller eigenvalue 1.
    A = np.array([[2, -1], [-1, 2]], dtype=float)
    eigenvalue, eigenvector = power_method(A)
    assert np.isclose(eigenvalue, 3.0)
    assert np.allclose(np.abs(eigenvector), 1 / np.sqrt(2))


def test_power_method_default_start_symmetric_chain():
    # The dominant eigenvector is antisymmetric, hence perpendicular to ones.
    A = 2 * np.eye(10) - np.eye(10, k=1) - np.eye(10, k=-1)
    assert np.isclose(power_method(A)[0], 4 * np.sin(5 * np.pi / 11) ** 2)


def test_power_method_is_deterministic():
    A = np.random.default_rng(3).random((5, 5))
    assert np.array_equal(power_method(A)[1], power_method(A)[1])


def test_power_method_close_eigenvalues_are_not_blended():
    # Ratio 0.9999: after 1000 steps the iterate is still a mixture.
    with pytest.raises(ValueError, match="did not converge"):
        power_method(np.diag([1, 0.9999]))
    x0 = np.array([1.0, 1.0])
    eigenvalue, _ = power_method(np.diag([1, 0.99]), max_iterations=5000, x0=x0)
    assert np.isclose(eigenvalue, 1.0, rtol=1e-8)


@pytest.mark.parametrize("scale", [1e-9, 1e9])
def test_power_method_relative_tolerance(scale):
    A = np.array([[2, 1], [1, 3]], dtype=float)
    eigenvalue, _ = power_method(scale * A)
    assert np.isclose(eigenvalue / scale, (5 + np.sqrt(5)) / 2, rtol=1e-12)


def test_power_method_opposite_dominant_eigenvalues():
    A = np.array([[0, 1], [1, 0]], dtype=float)  # eigenvalues 1 and -1
    with pytest.raises(ValueError, match="share the largest magnitude"):
        power_method(A)
    # The remedy suggested by the message: shift, then undo the shift.
    assert np.isclose(power_method(A + np.eye(2))[0] - 1, 1.0)


def test_power_method_keeps_small_components():
    A = np.array([[1, 0], [1e-11, 0.5]])
    _, eigenvector = power_method(A, tol=1e-15)
    assert np.isclose(eigenvector[1], 2e-11, rtol=1e-3, atol=0)


def test_power_method_rejects_zero_start():
    with pytest.raises(ValueError, match="starting vector"):
        power_method(np.eye(2), x0=np.zeros(2))
