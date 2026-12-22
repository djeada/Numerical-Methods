# test_local_optimization.py
import pytest
import numpy as np
from ..implementation.local_optimization import (
    gradient_descent_optimize,
    newtons_method_optimize,
    bfgs,
    _wolfe_line_search,
)


# Gradient Descent Tests


def test_gd_quadratic():
    f = lambda x: np.dot(x, x)
    grad_f = lambda x: 2 * x
    x0 = np.array([5.0, -3.0])
    x = gradient_descent_optimize(f, grad_f, x0, learning_rate=0.1)
    assert np.allclose(x, np.zeros(2), atol=1e-5)


def test_gd_shifted_quadratic():
    f = lambda x: (x[0] - 3) ** 2 + (x[1] + 1) ** 2
    grad_f = lambda x: np.array([2 * (x[0] - 3), 2 * (x[1] + 1)])
    x0 = np.array([0.0, 0.0])
    x = gradient_descent_optimize(f, grad_f, x0, learning_rate=0.1)
    assert np.allclose(x, np.array([3.0, -1.0]), atol=1e-4)


def test_gd_constant_function():
    f = lambda x: 5.0
    grad_f = lambda x: np.zeros_like(x)
    x0 = np.array([1.0, 2.0])
    x = gradient_descent_optimize(f, grad_f, x0)
    assert np.allclose(x, x0, atol=1e-6)


def test_gd_non_convergent():
    f = lambda x: np.abs(x[0])
    grad_f = lambda x: np.array([np.sign(x[0])])
    x0 = np.array([1.0])
    with pytest.raises(ValueError):
        gradient_descent_optimize(f, grad_f, x0, learning_rate=0.1, max_iterations=10)


def test_gd_single_variable():
    f = lambda x: (x[0] - 2) ** 2
    grad_f = lambda x: np.array([2 * (x[0] - 2)])
    x0 = np.array([0.0])
    x = gradient_descent_optimize(f, grad_f, x0, learning_rate=0.1)
    assert np.allclose(x, np.array([2.0]), atol=1e-5)


# Newton's Method Tests


def test_newton_quadratic():
    f = lambda x: np.dot(x, x)
    grad_f = lambda x: 2 * x
    hess_f = lambda x: 2 * np.eye(len(x))
    x0 = np.array([10.0, -10.0])
    x = newtons_method_optimize(f, grad_f, hess_f, x0)
    assert np.allclose(x, np.zeros(2), atol=1e-8)


def test_newton_shifted_quadratic():
    f = lambda x: (x[0] - 1) ** 2 + (x[1] - 2) ** 2
    grad_f = lambda x: np.array([2 * (x[0] - 1), 2 * (x[1] - 2)])
    hess_f = lambda x: np.array([[2.0, 0.0], [0.0, 2.0]])
    x0 = np.array([0.0, 0.0])
    x = newtons_method_optimize(f, grad_f, hess_f, x0)
    assert np.allclose(x, np.array([1.0, 2.0]), atol=1e-8)


def test_newton_single_step_quadratic():
    # Newton should converge in one step for a pure quadratic
    f = lambda x: 0.5 * x[0] ** 2 + 0.5 * x[1] ** 2
    grad_f = lambda x: x.copy()
    hess_f = lambda x: np.eye(2)
    x0 = np.array([5.0, -3.0])
    x = newtons_method_optimize(f, grad_f, hess_f, x0, max_iterations=2)
    assert np.allclose(x, np.zeros(2), atol=1e-10)


def test_newton_non_convergent():
    f = lambda x: x[0] ** 4
    grad_f = lambda x: np.array([4 * x[0] ** 3])
    hess_f = lambda x: np.array([[12 * x[0] ** 2]])
    x0 = np.array([1.0])
    # Newton on x^4 only contracts by 2/3 per step, so 3 iterations
    # cannot reach the gradient tolerance
    with pytest.raises(ValueError):
        newtons_method_optimize(f, grad_f, hess_f, x0, max_iterations=3)


# BFGS Tests


def test_bfgs_quadratic():
    f = lambda x: np.dot(x, x)
    grad_f = lambda x: 2 * x
    x0 = np.array([5.0, -3.0])
    x = bfgs(f, grad_f, x0)
    assert np.allclose(x, np.zeros(2), atol=1e-4)


def test_bfgs_shifted_quadratic():
    f = lambda x: (x[0] - 3) ** 2 + (x[1] + 1) ** 2
    grad_f = lambda x: np.array([2 * (x[0] - 3), 2 * (x[1] + 1)])
    x0 = np.array([0.0, 0.0])
    x = bfgs(f, grad_f, x0)
    assert np.allclose(x, np.array([3.0, -1.0]), atol=1e-4)


def test_bfgs_rosenbrock():
    def f(x):
        return (1 - x[0]) ** 2 + 100 * (x[1] - x[0] ** 2) ** 2

    def grad_f(x):
        dx0 = -2 * (1 - x[0]) - 400 * x[0] * (x[1] - x[0] ** 2)
        dx1 = 200 * (x[1] - x[0] ** 2)
        return np.array([dx0, dx1])

    x0 = np.array([-1.0, 1.0])
    x = bfgs(f, grad_f, x0, max_iterations=5000)
    assert np.allclose(x, np.array([1.0, 1.0]), atol=1e-2)


def test_bfgs_high_dimensions():
    def f(x):
        return np.sum(x**2)

    def grad_f(x):
        return 2 * x

    x0 = np.ones(10) * 5.0
    x = bfgs(f, grad_f, x0)
    assert np.allclose(x, np.zeros(10), atol=1e-4)


def test_bfgs_single_variable():
    f = lambda x: (x[0] - 7) ** 2
    grad_f = lambda x: np.array([2 * (x[0] - 7)])
    x0 = np.array([0.0])
    x = bfgs(f, grad_f, x0)
    assert np.allclose(x, np.array([7.0]), atol=1e-4)


def _rosenbrock():
    def f(x):
        return (1 - x[0]) ** 2 + 100 * (x[1] - x[0] ** 2) ** 2

    def grad_f(x):
        dx0 = -2 * (1 - x[0]) - 400 * x[0] * (x[1] - x[0] ** 2)
        dx1 = 200 * (x[1] - x[0] ** 2)
        return np.array([dx0, dx1])

    return f, grad_f


def test_bfgs_rosenbrock_tight_and_fast():
    f, grad_f = _rosenbrock()
    iterates = []
    x = bfgs(
        f,
        grad_f,
        np.array([-1.2, 1.0]),
        tol=1e-8,
        max_iterations=200,
        callback=lambda xk: iterates.append(xk.copy()),
    )
    assert np.allclose(x, [1.0, 1.0], atol=1e-6)
    # Superlinear convergence: well under 100 iterations
    assert len(iterates) < 100


def test_bfgs_curvature_condition_holds_along_path():
    # With strong Wolfe steps, y^T s > 0 for every accepted step
    f, grad_f = _rosenbrock()
    path = []
    bfgs(
        f,
        grad_f,
        np.array([-1.2, 1.0]),
        tol=1e-8,
        callback=lambda xk: path.append(xk.copy()),
    )
    path = [np.array([-1.2, 1.0])] + path
    for a, b in zip(path[:-1], path[1:]):
        assert (grad_f(b) - grad_f(a)) @ (b - a) > 0


def test_wolfe_line_search_satisfies_strong_wolfe():
    f, grad_f = _rosenbrock()
    x = np.array([-1.2, 1.0])
    g = grad_f(x)
    d = -g
    c1, c2 = 1e-4, 0.9
    alpha, f_new, g_new = _wolfe_line_search(f, grad_f, x, d, f(x), g @ d, c1, c2)
    assert f_new <= f(x) + c1 * alpha * (g @ d)
    assert abs(g_new @ d) <= c2 * abs(g @ d)


def test_wolfe_line_search_needs_longer_step_than_one():
    # Steep descent along a gentle slope: alpha = 1 is far too short for the
    # curvature condition, so the bracketing phase must expand the step.
    f = lambda x: (x[0] - 100.0) ** 2
    grad_f = lambda x: np.array([2 * (x[0] - 100.0)])
    x = np.array([0.0])
    d = np.array([1.0])
    alpha, _, g_new = _wolfe_line_search(
        f, grad_f, x, d, f(x), grad_f(x) @ d, 1e-4, 0.1
    )
    assert alpha > 1.0
    assert abs(g_new @ d) <= 0.1 * abs(grad_f(x) @ d)


def test_bfgs_invalid_wolfe_constants():
    f = lambda x: x @ x
    grad_f = lambda x: 2 * x
    with pytest.raises(ValueError, match="Wolfe"):
        bfgs(f, grad_f, np.array([1.0]), c1=0.5, c2=0.1)


# Behaviour at and beyond the limits of the methods


@pytest.mark.filterwarnings("error")
def test_gd_reports_divergence():
    f, grad_f = lambda x: x @ x, lambda x: 2 * x
    with pytest.raises(ValueError, match="diverged.*learning_rate"):
        gradient_descent_optimize(f, grad_f, np.array([1.0, 2.0]), learning_rate=1.5)


def test_starting_points_may_be_lists():
    f, grad_f = lambda x: x @ x, lambda x: 2 * x
    assert np.allclose(gradient_descent_optimize(f, grad_f, [1, 2], 0.1), 0, atol=1e-6)
    assert np.allclose(newtons_method_optimize(f, grad_f, lambda x: 2 * np.eye(2), [1, 2]), 0)
    assert np.allclose(bfgs(f, grad_f, [1, 2]), 0, atol=1e-6)


@pytest.mark.parametrize("curvatures", [(2.0, -2.0), (-2.0, -2.0)])
def test_newton_rejects_saddles_and_maxima(curvatures):
    H = np.diag(curvatures)
    with pytest.raises(ValueError, match="saddle point or a maximum"):
        newtons_method_optimize(
            lambda x: 0.5 * x @ H @ x, lambda x: H @ x, lambda x: H, np.array([1.0, 2.0])
        )


def test_newton_accepts_degenerate_minimum():
    # x^4 has a vanishing Hessian at its minimum, which is no negative curvature
    x = newtons_method_optimize(
        lambda x: x[0] ** 4,
        lambda x: 4 * x**3,
        lambda x: np.array([[12 * x[0] ** 2]]),
        np.array([1.0]),
    )
    assert abs(x[0]) < 1e-2


@pytest.mark.filterwarnings("error")
def test_newton_reports_leaving_the_domain():
    # f = x ln x - x: the first step from 5 lands at 5 - 5 ln 5 < 0
    with pytest.raises(ValueError, match="diverged"):
        newtons_method_optimize(
            None, lambda x: np.log(x), lambda x: np.diag(1 / x), np.array([5.0])
        )


@pytest.mark.filterwarnings("error")
def test_bfgs_survives_trial_steps_outside_the_domain():
    x = bfgs(lambda x: x[0] - np.log(x[0]), lambda x: 1 - 1 / x, np.array([0.05]))
    assert np.allclose(x, 1.0, atol=1e-5)


@pytest.mark.filterwarnings("error")
def test_bfgs_first_step_far_from_unit_length():
    # The gradient is 5e16 at the start and the right step length about 1e-16
    x = bfgs(
        lambda x: np.exp(x[0] ** 2),
        lambda x: 2 * x * np.exp(x[0] ** 2),
        np.array([6.0]),
    )
    assert np.allclose(x, 0.0, atol=1e-6)
    # Here the gradient is 2e-5 and the right step length 5e9
    x = bfgs(
        lambda x: np.sum((x / 1e5 - 1) ** 2),
        lambda x: 2e-5 * (x / 1e5 - 1),
        np.zeros(2),
        tol=1e-12,
    )
    assert np.allclose(x, 1e5)


def test_bfgs_unbounded_objective_raises():
    with pytest.raises(ValueError, match="bounded below"):
        bfgs(lambda x: -x @ x, lambda x: -2 * x, np.array([1.0, 2.0]))


def test_bfgs_rejects_start_outside_the_domain():
    with pytest.raises(ValueError, match="finite at the starting point"):
        bfgs(lambda x: np.nan, lambda x: 2 * x, np.array([1.0]))
