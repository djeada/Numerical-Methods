# test_qr_method.py
import pytest
import numpy as np
from ..implementation.qr_method import (
    qr_decomposition,
    qr_algorithm,
    qr_algorithm_with_shifts,
)


def test_qr_decomposition_identity():
    A = np.eye(3)
    Q, R = qr_decomposition(A)
    assert np.allclose(Q @ R, A)
    assert np.allclose(Q, np.eye(3))
    assert np.allclose(R, np.eye(3))


def test_qr_decomposition_random():
    np.random.seed(0)
    A = np.random.rand(4, 4)
    Q, R = qr_decomposition(A)
    assert np.allclose(Q @ R, A, atol=1e-8)
    assert np.allclose(Q @ Q.T, np.eye(4), atol=1e-8)


def test_qr_algorithm_diagonal():
    A = np.diag([1, 2, 3])
    eigenvalues = qr_algorithm(A)
    expected = np.array([1, 2, 3])
    assert np.allclose(eigenvalues, expected, atol=1e-8)


def test_qr_algorithm_symmetric():
    A = np.array([[2, 1], [1, 2]], dtype=float)
    eigenvalues = qr_algorithm(A)
    expected = np.linalg.eigvalsh(A)
    assert np.allclose(np.sort(eigenvalues), np.sort(expected), atol=1e-8)


def test_qr_algorithm_non_symmetric():
    A = np.array([[0, 1], [-2, -3]], dtype=float)
    eigenvalues = qr_algorithm(A)
    expected = np.linalg.eigvals(A)
    assert np.allclose(np.sort(eigenvalues), np.sort(expected), atol=1e-6)


def test_qr_algorithm_with_shifts_diagonal():
    A = np.diag([4, 5, 6])
    eigenvalues = qr_algorithm_with_shifts(A)
    expected = np.array([4, 5, 6])
    assert np.allclose(eigenvalues, expected, atol=1e-8)


def test_qr_algorithm_with_shifts_symmetric():
    A = np.array([[3, 2], [2, 3]], dtype=float)
    eigenvalues = qr_algorithm_with_shifts(A)
    expected = np.linalg.eigvalsh(A)
    assert np.allclose(np.sort(eigenvalues), np.sort(expected), atol=1e-8)


def test_qr_algorithm_with_shifts_non_symmetric():
    A = np.array([[1, 2, 3], [0, 1, 4], [5, 6, 0]], dtype=float)
    eigenvalues = qr_algorithm_with_shifts(A)
    expected = np.linalg.eigvals(A)
    assert np.allclose(np.sort(eigenvalues), np.sort(expected), atol=1e-6)


def test_qr_algorithm_max_iterations():
    A = np.array([[1, 2, 3], [0, 1, 4], [5, 6, 0]], dtype=float)
    with pytest.raises(ValueError):  # Correct error type
        qr_algorithm(A, max_iterations=1)


def test_qr_algorithm_with_shifts_max_iterations():
    A = np.array([[1, 2, 3], [0, 1, 4], [5, 6, 0]], dtype=float)
    with pytest.raises(ValueError):  # Correct error type
        qr_algorithm_with_shifts(A, max_iterations=1)


def test_qr_algorithm_zero_matrix():
    A = np.zeros((3, 3))
    eigenvalues = qr_algorithm(A)
    expected = np.zeros(3)
    assert np.allclose(eigenvalues, expected, atol=1e-8)


def test_qr_algorithm_with_shifts_zero_matrix():
    A = np.zeros((4, 4))
    eigenvalues = qr_algorithm_with_shifts(A)
    expected = np.zeros(4)
    assert np.allclose(eigenvalues, expected, atol=1e-8)


def test_qr_algorithm_single_element():
    A = np.array([[5]], dtype=float)
    eigenvalues = qr_algorithm(A)
    expected = np.array([5])
    assert np.allclose(eigenvalues, expected, atol=1e-8)


def test_qr_algorithm_with_shifts_single_element():
    A = np.array([[7]], dtype=float)
    eigenvalues = qr_algorithm_with_shifts(A)
    expected = np.array([7])
    assert np.allclose(eigenvalues, expected, atol=1e-8)


def test_qr_algorithm_non_square():
    A = np.random.rand(3, 4)
    with pytest.raises(ValueError):
        qr_algorithm(A)


def test_qr_algorithm_with_shifts_non_square():
    A = np.random.rand(4, 5)
    with pytest.raises(ValueError):
        qr_algorithm_with_shifts(A)


@pytest.mark.parametrize("method", [qr_algorithm, qr_algorithm_with_shifts])
def test_qr_algorithm_complex_pair_not_at_top(method):
    # Real eigenvalue 3 dominates, so the complex pair ends up in the trailing 2x2 block
    A = np.array([[3, 0, 0], [0, 0, -1], [0, 1, 0]], dtype=float)
    eigenvalues = method(A)
    expected = np.linalg.eigvals(A)
    assert np.allclose(np.sort_complex(eigenvalues), np.sort_complex(expected))


@pytest.mark.parametrize("method", [qr_algorithm, qr_algorithm_with_shifts])
def test_qr_algorithm_two_complex_pairs(method):
    A = np.array(
        [[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -2], [0, 0, 2, 0]], dtype=float
    )
    eigenvalues = method(A)
    expected = np.linalg.eigvals(A)
    assert np.allclose(np.sort_complex(eigenvalues), np.sort_complex(expected))


def test_qr_algorithm_with_shifts_wilkinson_shift_choice():
    # Triangular blocks with eigenvalues 1.1 and 2.9: the shift is the one
    # closest to the corner entry, not the one of larger magnitude.
    from ..implementation.qr_method import _wilkinson_shift

    block = np.array([[2.9, 0.1], [0.0, 1.1]])
    assert np.isclose(_wilkinson_shift(block), 1.1)
    block = np.array([[1.1, 0.1], [0.0, 2.9]])
    assert np.isclose(_wilkinson_shift(block), 2.9)
    # complex pair: no real Wilkinson shift
    assert _wilkinson_shift(np.array([[0.0, -1.0], [1.0, 0.0]])) is None


@pytest.mark.parametrize("seed", range(25))
def test_qr_algorithm_with_shifts_random_nonsymmetric(seed):
    rng = np.random.default_rng(seed)
    n = int(rng.integers(6, 13))
    A = rng.standard_normal((n, n))
    eigenvalues = qr_algorithm_with_shifts(A)
    expected = np.linalg.eigvals(A)
    assert np.allclose(
        np.sort_complex(eigenvalues), np.sort_complex(expected), atol=1e-6
    )


@pytest.mark.parametrize("seed", range(10))
def test_qr_algorithm_with_shifts_random_symmetric(seed):
    rng = np.random.default_rng(100 + seed)
    n = int(rng.integers(6, 13))
    B = rng.standard_normal((n, n))
    A = B + B.T
    eigenvalues = qr_algorithm_with_shifts(A)
    assert np.allclose(eigenvalues, np.linalg.eigvalsh(A), atol=1e-6)


@pytest.mark.parametrize("method", [qr_algorithm, qr_algorithm_with_shifts])
@pytest.mark.parametrize("scale", [1e-9, 1e9])
def test_qr_algorithm_relative_deflation(method, scale):
    A = np.array([[4, 1, 1], [2, 3, 1], [1, 1, 1]], dtype=float)
    expected = np.sort(np.linalg.eigvals(A).real)
    assert np.allclose(method(scale * A) / scale, expected, rtol=1e-6)
    A = np.array([[2, 1], [1, 3]], dtype=float)
    expected = (5 + np.sqrt(5) * np.array([-1, 1])) / 2
    assert np.allclose(method(scale * A) / scale, expected, rtol=1e-12)


@pytest.mark.parametrize("n", range(2, 13))
def test_qr_algorithm_with_shifts_cyclic_permutation(n):
    A = np.roll(np.eye(n), 1, axis=0)  # eigenvalues: the n-th roots of unity
    eigenvalues = qr_algorithm_with_shifts(A)
    for root in np.exp(2j * np.pi * np.arange(n) / n):
        assert np.abs(eigenvalues - root).min() < 1e-6


def test_qr_algorithm_without_shifts_explains_equal_magnitudes():
    A = np.roll(np.eye(3), 1, axis=0)
    with pytest.raises(ValueError, match="use qr_algorithm_with_shifts"):
        qr_algorithm(A)


@pytest.mark.parametrize("method", [qr_algorithm, qr_algorithm_with_shifts])
def test_qr_algorithm_removals_do_not_count_as_iterations(method):
    assert np.allclose(method(np.diag([3, 1, 2]), max_iterations=0), [1, 2, 3])


@pytest.mark.parametrize("method", [qr_algorithm, qr_algorithm_with_shifts])
def test_qr_algorithm_rejects_complex_input(method):
    with pytest.raises(ValueError, match="real"):
        method(np.array([[1, 2j], [1, 1]]))


@pytest.mark.parametrize("method", [qr_algorithm, qr_algorithm_with_shifts])
def test_qr_algorithm_2x2_eigenvalues_of_very_different_size(method):
    assert np.allclose(
        method(np.array([[1e8, 1], [1, 2e-8]])), [1e-8, 1e8], rtol=1e-7, atol=0
    )
