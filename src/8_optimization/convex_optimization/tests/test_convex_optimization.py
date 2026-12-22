# test_convex_optimization.py
import pytest
import numpy as np
from ..implementation.convex_optimization import (
    quadratic_programming,
    is_convex_function,
)


def test_qp_unconstrained_quadratic():
    Q = np.array([[2.0, 0.0], [0.0, 2.0]])
    c = np.array([-4.0, -6.0])
    x = quadratic_programming(Q, c)
    expected = np.array([2.0, 3.0])
    assert np.allclose(x, expected, atol=1e-4)


def test_qp_identity_hessian():
    Q = np.eye(3)
    c = np.array([-1.0, -2.0, -3.0])
    x = quadratic_programming(Q, c)
    expected = np.array([1.0, 2.0, 3.0])
    assert np.allclose(x, expected, atol=1e-4)


def test_qp_with_inequality_constraints():
    Q = np.array([[2.0, 0.0], [0.0, 2.0]])
    c = np.array([-10.0, -10.0])
    A_ub = np.array([[1.0, 1.0]])
    b_ub = np.array([3.0])
    x0 = np.array([0.0, 0.0])
    x = quadratic_programming(Q, c, A_ub=A_ub, b_ub=b_ub, x0=x0, max_iterations=5000)
    assert x[0] + x[1] <= 3.0 + 1e-4
    # Closest feasible point to the unconstrained minimizer (5, 5) is (1.5, 1.5)
    assert np.allclose(x, [1.5, 1.5], atol=1e-4)


def test_qp_inequality_and_equality_constraints():
    # min ||x - (3, 1)||^2 s.t. x1 + x2 = 1, x1 <= 0.2  ->  x = (0.2, 0.8)
    Q = 2.0 * np.eye(2)
    c = np.array([-6.0, -2.0])
    x = quadratic_programming(
        Q,
        c,
        A_ub=np.array([[1.0, 0.0]]),
        b_ub=np.array([0.2]),
        A_eq=np.array([[1.0, 1.0]]),
        b_eq=np.array([1.0]),
        max_iterations=20000,
    )
    assert np.allclose(x, [0.2, 0.8], atol=1e-4)


def test_qp_two_non_orthogonal_inequalities():
    # min ||x - (3, 1)||^2 s.t. x1 + 2 x2 <= 1, x1 - 0.5 x2 <= 0.5 -> x = (0.6, 0.2)
    Q = 2.0 * np.eye(2)
    c = np.array([-6.0, -2.0])
    A_ub = np.array([[1.0, 2.0], [1.0, -0.5]])
    b_ub = np.array([1.0, 0.5])
    x = quadratic_programming(Q, c, A_ub=A_ub, b_ub=b_ub, max_iterations=20000)
    assert np.allclose(x, [0.6, 0.2], atol=1e-4)


def test_qp_zero_cost():
    Q = np.array([[4.0, 0.0], [0.0, 4.0]])
    c = np.array([0.0, 0.0])
    x = quadratic_programming(Q, c)
    expected = np.array([0.0, 0.0])
    assert np.allclose(x, expected, atol=1e-4)


def test_qp_non_psd_raises():
    Q = np.array([[-2.0, 0.0], [0.0, 1.0]])
    c = np.array([1.0, 1.0])
    with pytest.raises(ValueError, match="positive semidefinite"):
        quadratic_programming(Q, c)


def test_qp_single_variable():
    Q = np.array([[6.0]])
    c = np.array([-12.0])
    x = quadratic_programming(Q, c)
    expected = np.array([2.0])
    assert np.allclose(x, expected, atol=1e-4)


def test_is_convex_quadratic():
    f = lambda x: x @ x
    points = np.random.default_rng(0).uniform(-5, 5, size=(50, 2))
    assert is_convex_function(f, points) is True


def test_is_convex_non_convex():
    f = lambda x: np.sin(x[0]) + np.sin(x[1])
    points = np.random.default_rng(0).uniform(-5, 5, size=(50, 2))
    assert is_convex_function(f, points) is False


def test_is_convex_linear():
    f = lambda x: 3 * x[0] + 2 * x[1] - 1
    points = np.random.default_rng(0).uniform(-5, 5, size=(50, 2))
    assert is_convex_function(f, points) is True


def test_qp_with_equality_constraints():
    Q = np.array([[2.0, 0.0], [0.0, 2.0]])
    c = np.array([0.0, 0.0])
    A_eq = np.array([[1.0, 1.0]])
    b_eq = np.array([4.0])
    x0 = np.array([2.0, 2.0])
    x = quadratic_programming(Q, c, A_eq=A_eq, b_eq=b_eq, x0=x0)
    assert np.isclose(x[0] + x[1], 4.0, atol=1e-4)
    assert np.allclose(x, [2.0, 2.0], atol=1e-4)


def test_qp_zero_hessian_raises():
    with pytest.raises(ValueError, match="linear program"):
        quadratic_programming(
            np.zeros((2, 2)),
            np.array([1.0, -1.0]),
            A_ub=np.array([[1.0, 1.0]]),
            b_ub=np.array([1.0]),
        )


def test_qp_step_is_inverse_spectral_norm():
    # Badly scaled Q: the 1/||Q|| step must still converge without blowing up
    Q = np.diag([100.0, 1.0])
    c = np.array([-100.0, -1.0])
    x = quadratic_programming(Q, c, max_iterations=10000, tol=1e-10)
    assert np.allclose(x, [1.0, 1.0], atol=1e-6)


def test_qp_semidefinite_q_with_constraints():
    # Q = diag(2, 0): flat in x2; x2 + x1 <= 1 and x2 >= 0 bound the problem
    Q = np.diag([2.0, 0.0])
    c = np.array([-2.0, 1.0])
    A_ub = np.array([[1.0, 1.0], [0.0, -1.0]])
    b_ub = np.array([1.0, 0.0])
    x = quadratic_programming(Q, c, A_ub=A_ub, b_ub=b_ub, max_iterations=20000)
    assert np.allclose(x, [1.0, 0.0], atol=1e-4)


def test_qp_projection_does_not_stop_while_dykstra_stalls():
    # Projection of (2, -6): the iterate rests at the feasible point (0.3, -0.2)
    # for a whole sweep before the corrections move it on to (0, -0.5).
    A_ub = np.array([[-2.0, -2.0], [3.0, 1.0], [2.0, -2.0]])
    b_ub = np.array([1.0, 1.0, 1.0])
    x = quadratic_programming(np.eye(2), np.array([-2.0, 6.0]), A_ub=A_ub, b_ub=b_ub)
    assert np.allclose(x, [0.0, -0.5], atol=1e-6)


@pytest.mark.parametrize(
    "constraints",
    [
        dict(A_ub=[[1.0], [-1.0]], b_ub=[1.0, -3.0]),  # x <= 1 and x >= 3
        dict(A_ub=[[0.0]], b_ub=[-1.0]),  # 0 <= -1
        dict(A_ub=[[1.0]], b_ub=[1.0], A_eq=[[1.0]], b_eq=[3.0]),
    ],
)
def test_qp_infeasible_constraints_raise(constraints):
    constraints = {k: np.array(v) for k, v in constraints.items()}
    with pytest.raises(ValueError, match="infeasible"):
        quadratic_programming(np.eye(1), np.zeros(1), **constraints)


def test_qp_contradictory_and_redundant_equalities():
    A_eq = np.array([[1.0, 1.0], [2.0, 2.0]])
    with pytest.raises(ValueError, match="contradict"):
        quadratic_programming(np.eye(2), np.zeros(2), A_eq=A_eq, b_eq=np.array([3.0, 7.0]))
    x = quadratic_programming(np.eye(2), np.zeros(2), A_eq=A_eq, b_eq=np.array([3.0, 6.0]))
    assert np.allclose(x, [1.5, 1.5])


def test_qp_uses_symmetric_part_of_q():
    # x^T Q x = 2 x1^2 + x1 x2 + 2 x2^2, minimized with c = (-1, -1) at (0.4, 0.4)
    x = quadratic_programming(np.array([[2.0, 0.0], [1.0, 2.0]]), np.array([-1.0, -1.0]))
    assert np.allclose(x, [0.4, 0.4], atol=1e-6)
    # The symmetric part of this Q has the eigenvalue -1
    with pytest.raises(ValueError, match="positive semidefinite"):
        quadratic_programming(np.array([[2.0, 6.0], [0.0, 2.0]]), np.zeros(2))


@pytest.mark.parametrize("scale", [1e-12, 1.0, 1e12])
def test_qp_does_not_depend_on_units(scale):
    # Rank-one Q: its zero eigenvalue is computed as rounding noise times scale
    B = np.array([[0.1, 0.7, 0.3]])
    Q, c = scale * B.T @ B, -scale * B[0]
    x = quadratic_programming(Q, c, A_ub=scale * np.ones((1, 3)), b_ub=np.array([scale]))
    assert np.isclose(B[0] @ x, 1.0, atol=1e-6)  # where Q x + c = 0
    with pytest.raises(ValueError, match="positive semidefinite"):
        quadratic_programming(scale * np.diag([1.0, -1e-3]), np.zeros(2))


def test_qp_tiny_steps_are_not_mistaken_for_convergence():
    # The minimum is (0, 1), but the first step has length 1e-9
    with pytest.raises(ValueError, match="did not converge"):
        quadratic_programming(np.diag([1.0, 1e-9]), np.array([0.0, -1e-9]))


def test_qp_constraint_matrix_without_vector_raises():
    with pytest.raises(ValueError, match="pairs"):
        quadratic_programming(np.eye(2), np.zeros(2), A_ub=np.eye(2))


def test_qp_matches_slsqp_on_random_problems():
    minimize = pytest.importorskip("scipy.optimize").minimize
    rng = np.random.default_rng(3)
    for _ in range(25):
        n, m = rng.integers(2, 5), rng.integers(1, 5)
        B = rng.normal(size=(n, n))
        Q, c = B @ B.T + 0.5 * np.eye(n), 3 * rng.normal(size=n)
        A, b = rng.normal(size=(m, n)), rng.uniform(0.1, 1, m)  # x = 0 is feasible
        ref = minimize(
            lambda x: 0.5 * x @ Q @ x + c @ x,
            np.zeros(n),
            jac=lambda x: Q @ x + c,
            method="SLSQP",
            constraints={"type": "ineq", "fun": lambda x: b - A @ x, "jac": lambda x: -A},
            options={"ftol": 1e-14, "maxiter": 500},
        )
        x = quadratic_programming(Q, c, A_ub=A, b_ub=b, max_iterations=5000)
        assert np.allclose(x, ref.x, atol=1e-5)


def test_is_convex_does_not_depend_on_units():
    points = np.random.default_rng(0).uniform(-5, 5, size=(200, 2))
    linear = lambda x: 1e12 * (0.1 * x[0] + 0.3 * x[1] + 7)
    assert is_convex_function(linear, points, num_tests=5000) is True
    assert is_convex_function(lambda x: -1e-8 * x @ x, points) is False


def test_is_convex_rejects_unusable_input():
    with pytest.raises(ValueError, match="two domain points"):
        is_convex_function(lambda x: x @ x, np.array([[1.0, 1.0]]))
    with pytest.raises(ValueError, match="NaN"):
        is_convex_function(lambda x: np.nan, np.array([[1.0], [2.0]]))
