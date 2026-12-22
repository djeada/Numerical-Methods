# test_partial_differential_equations.py
import pytest
import numpy as np
from ..implementation.partial_differential_equations import (
    heat_equation_explicit,
    heat_equation_implicit,
    wave_equation_explicit,
    laplace_equation_2d,
)


def test_heat_explicit_constant_initial():
    x = np.linspace(0, 1, 11)
    u0 = np.zeros(len(x))
    t, x_out, u = heat_equation_explicit(u0, x, t_end=0.1, dt=0.001, alpha=0.01)
    assert np.allclose(u[-1], 0.0, atol=1e-10)


def test_heat_explicit_sine_initial():
    x = np.linspace(0, 1, 51)
    u0 = np.sin(np.pi * x)
    alpha = 0.01
    dt = 0.0001
    t_end = 0.1
    t, x_out, u = heat_equation_explicit(u0, x, t_end=t_end, dt=dt, alpha=alpha)
    expected = np.exp(-alpha * np.pi**2 * t_end) * np.sin(np.pi * x)
    assert np.allclose(u[-1], expected, atol=0.05)


def test_heat_explicit_preserves_boundary():
    x = np.linspace(0, 1, 21)
    u0 = np.sin(np.pi * x)
    t, x_out, u = heat_equation_explicit(
        u0, x, t_end=0.01, dt=0.0001, alpha=0.01, bc_left=0.0, bc_right=0.0
    )
    assert np.allclose(u[:, 0], 0.0, atol=1e-10)
    assert np.allclose(u[:, -1], 0.0, atol=1e-10)


def test_heat_explicit_stability_violation():
    x = np.linspace(0, 1, 11)
    u0 = np.sin(np.pi * x)
    with pytest.raises(ValueError):
        heat_equation_explicit(u0, x, t_end=0.1, dt=0.1, alpha=1.0)


def test_heat_explicit_invalid_dt():
    x = np.linspace(0, 1, 11)
    u0 = np.zeros(len(x))
    with pytest.raises(ValueError):
        heat_equation_explicit(u0, x, t_end=0.1, dt=0.0, alpha=0.01)


def test_heat_explicit_invalid_t_end():
    x = np.linspace(0, 1, 11)
    u0 = np.zeros(len(x))
    with pytest.raises(ValueError):
        heat_equation_explicit(u0, x, t_end=-0.1, dt=0.001, alpha=0.01)


def test_heat_explicit_invalid_alpha():
    x = np.linspace(0, 1, 11)
    u0 = np.zeros(len(x))
    with pytest.raises(ValueError):
        heat_equation_explicit(u0, x, t_end=0.1, dt=0.001, alpha=-0.01)


def test_heat_explicit_grid_too_small():
    x = np.linspace(0, 1, 2)
    u0 = np.zeros(2)
    with pytest.raises(ValueError):
        heat_equation_explicit(u0, x, t_end=0.1, dt=0.001, alpha=0.01)


def test_heat_explicit_mismatched_u0():
    x = np.linspace(0, 1, 11)
    u0 = np.zeros(5)
    with pytest.raises(ValueError):
        heat_equation_explicit(u0, x, t_end=0.1, dt=0.001, alpha=0.01)


def test_heat_implicit_constant_initial():
    x = np.linspace(0, 1, 11)
    u0 = np.zeros(len(x))
    t, x_out, u = heat_equation_implicit(u0, x, t_end=0.1, dt=0.001, alpha=0.01)
    assert np.allclose(u[-1], 0.0, atol=1e-10)


def test_heat_implicit_sine_initial():
    x = np.linspace(0, 1, 51)
    u0 = np.sin(np.pi * x)
    alpha = 0.01
    dt = 0.001
    t_end = 0.1
    t, x_out, u = heat_equation_implicit(u0, x, t_end=t_end, dt=dt, alpha=alpha)
    expected = np.exp(-alpha * np.pi**2 * t_end) * np.sin(np.pi * x)
    assert np.allclose(u[-1], expected, atol=0.05)


def test_heat_implicit_preserves_boundary():
    x = np.linspace(0, 1, 21)
    u0 = np.sin(np.pi * x)
    t, x_out, u = heat_equation_implicit(
        u0, x, t_end=0.01, dt=0.001, alpha=0.01, bc_left=0.0, bc_right=0.0
    )
    assert np.allclose(u[:, 0], 0.0, atol=1e-10)
    assert np.allclose(u[:, -1], 0.0, atol=1e-10)


def test_heat_implicit_no_stability_limit():
    x = np.linspace(0, 1, 11)
    u0 = np.sin(np.pi * x)
    t, x_out, u = heat_equation_implicit(u0, x, t_end=0.1, dt=0.1, alpha=1.0)
    assert u.shape[0] > 1
    assert np.isfinite(u).all()


def test_heat_implicit_invalid_dt():
    x = np.linspace(0, 1, 11)
    u0 = np.zeros(len(x))
    with pytest.raises(ValueError):
        heat_equation_implicit(u0, x, t_end=0.1, dt=-0.001, alpha=0.01)


def test_wave_explicit_zero_initial():
    x = np.linspace(0, 1, 21)
    u0 = np.zeros(len(x))
    v0 = np.zeros(len(x))
    t, x_out, u = wave_equation_explicit(u0, v0, x, t_end=0.1, dt=0.001, c=1.0)
    assert np.allclose(u[-1], 0.0, atol=1e-10)


def test_wave_explicit_preserves_boundary():
    x = np.linspace(0, 1, 51)
    u0 = np.sin(np.pi * x)
    v0 = np.zeros(len(x))
    dx = x[1] - x[0]
    c = 1.0
    dt = 0.5 * dx / c
    t, x_out, u = wave_equation_explicit(
        u0, v0, x, t_end=0.1, dt=dt, c=c, bc_left=0.0, bc_right=0.0
    )
    assert np.allclose(u[:, 0], 0.0, atol=1e-10)
    assert np.allclose(u[:, -1], 0.0, atol=1e-10)


def test_wave_explicit_cfl_violation():
    x = np.linspace(0, 1, 11)
    u0 = np.sin(np.pi * x)
    v0 = np.zeros(len(x))
    with pytest.raises(ValueError):
        wave_equation_explicit(u0, v0, x, t_end=0.1, dt=0.5, c=1.0)


def test_wave_explicit_invalid_dt():
    x = np.linspace(0, 1, 11)
    u0 = np.zeros(len(x))
    v0 = np.zeros(len(x))
    with pytest.raises(ValueError):
        wave_equation_explicit(u0, v0, x, t_end=0.1, dt=0.0, c=1.0)


def test_wave_explicit_invalid_c():
    x = np.linspace(0, 1, 11)
    u0 = np.zeros(len(x))
    v0 = np.zeros(len(x))
    with pytest.raises(ValueError):
        wave_equation_explicit(u0, v0, x, t_end=0.1, dt=0.001, c=-1.0)


def test_wave_explicit_mismatched_v0():
    x = np.linspace(0, 1, 11)
    u0 = np.zeros(len(x))
    v0 = np.zeros(5)
    with pytest.raises(ValueError):
        wave_equation_explicit(u0, v0, x, t_end=0.1, dt=0.001, c=1.0)


def test_laplace_2d_constant_boundary():
    def bc(X, Y):
        u = np.zeros_like(X)
        u[0, :] = 1.0
        u[-1, :] = 1.0
        u[:, 0] = 1.0
        u[:, -1] = 1.0
        return u

    x, y, u = laplace_equation_2d(11, 11, (0, 1), (0, 1), bc)
    assert np.allclose(u[1:-1, 1:-1], 1.0, atol=1e-4)


def test_laplace_2d_zero_boundary():
    def bc(X, Y):
        return np.zeros_like(X)

    x, y, u = laplace_equation_2d(11, 11, (0, 1), (0, 1), bc)
    assert np.allclose(u, 0.0, atol=1e-10)


def test_laplace_2d_invalid_grid():
    def bc(X, Y):
        return np.zeros_like(X)

    with pytest.raises(ValueError):
        laplace_equation_2d(2, 2, (0, 1), (0, 1), bc)


def test_laplace_2d_invalid_tol():
    def bc(X, Y):
        return np.zeros_like(X)

    with pytest.raises(ValueError):
        laplace_equation_2d(5, 5, (0, 1), (0, 1), bc, tol=-1e-6)


def test_laplace_2d_invalid_max_iter():
    def bc(X, Y):
        return np.zeros_like(X)

    with pytest.raises(ValueError):
        laplace_equation_2d(5, 5, (0, 1), (0, 1), bc, max_iter=0)


def test_laplace_2d_top_boundary_only():
    def bc(X, Y):
        u = np.zeros_like(X)
        u[-1, :] = 100.0
        return u

    x, y, u = laplace_equation_2d(21, 21, (0, 1), (0, 1), bc, tol=1e-6)
    assert u[-1, 5] == pytest.approx(100.0, abs=1e-10)
    assert u[0, 5] == pytest.approx(0.0, abs=1e-10)
    assert u[10, 5] > 0.0
    assert u[10, 5] < 100.0


def test_laplace_2d_non_square_spacing_quadratic_solution():
    # u = x^2 - y^2 is harmonic and exactly represented by the 5-point stencil
    # only if dx != dy is handled by the stencil weights
    def bc(X, Y):
        return X**2 - Y**2

    def bc_boundary_only(X, Y):
        u = np.zeros_like(X)
        full = bc(X, Y)
        u[0, :], u[-1, :], u[:, 0], u[:, -1] = (
            full[0, :],
            full[-1, :],
            full[:, 0],
            full[:, -1],
        )
        return u

    x, y, u = laplace_equation_2d(
        21, 6, (0, 1), (0, 1), bc_boundary_only, tol=1e-10, max_iter=20000
    )
    X, Y = np.meshgrid(x, y, indexing="ij")
    assert np.allclose(u, bc(X, Y), atol=1e-6)


def test_wave_explicit_standing_wave_accuracy():
    x = np.linspace(0, 1, 101)
    u0 = np.sin(np.pi * x)
    v0 = np.zeros(len(x))
    c = 1.0
    dt = 0.005
    t, x_out, u = wave_equation_explicit(u0, v0, x, t_end=0.5, dt=dt, c=c)
    expected = np.cos(np.pi * c * t[-1]) * np.sin(np.pi * x)
    assert np.allclose(u[-1], expected, atol=1e-3)


def test_heat_implicit_matches_exact_decay():
    x = np.linspace(0, 1, 41)
    u0 = np.sin(np.pi * x)
    alpha = 0.1
    t, x_out, u = heat_equation_implicit(u0, x, t_end=0.5, dt=0.001, alpha=alpha)
    expected = np.exp(-alpha * np.pi**2 * t[-1]) * np.sin(np.pi * x)
    assert np.allclose(u[-1], expected, atol=2e-3)


def test_heat_explicit_ends_at_t_end_non_multiple():
    x = np.linspace(0, 1, 11)
    u0 = np.sin(np.pi * x)
    t, _, u = heat_equation_explicit(u0, x, t_end=0.1, dt=0.0035, alpha=0.1)
    assert t[-1] == 0.1
    assert np.all(np.diff(t) > 0)
    assert np.all(np.diff(t) <= 0.0035 + 1e-12)
    assert u.shape[0] == len(t)


def test_heat_implicit_ends_at_t_end_non_multiple():
    x = np.linspace(0, 1, 11)
    u0 = np.sin(np.pi * x)
    t, _, u = heat_equation_implicit(u0, x, t_end=0.1, dt=0.0035, alpha=0.1)
    assert t[-1] == 0.1
    assert np.all(np.diff(t) <= 0.0035 + 1e-12)
    assert u.shape[0] == len(t)


def test_wave_ends_at_t_end_non_multiple():
    x = np.linspace(0, 1, 21)
    u0 = np.sin(np.pi * x)
    v0 = np.zeros(len(x))
    t, _, u = wave_equation_explicit(u0, v0, x, t_end=0.1, dt=0.0035, c=1.0)
    assert t[-1] == 0.1
    assert np.all(np.diff(t) <= 0.0035 + 1e-12)
    assert u.shape[0] == len(t)


def test_exact_multiples_keep_nominal_grid():
    x = np.linspace(0, 1, 11)
    u0 = np.sin(np.pi * x)
    t, _, _ = heat_equation_implicit(u0, x, t_end=0.1, dt=0.01, alpha=0.1)
    assert len(t) == 11
    assert t[-1] == 0.1


def test_heat_explicit_non_multiple_accuracy():
    x = np.linspace(0, 1, 41)
    u0 = np.sin(np.pi * x)
    alpha, t_end = 0.1, 0.5
    t, _, u = heat_equation_explicit(u0, x, t_end=t_end, dt=0.0007, alpha=alpha)
    expected = np.exp(-alpha * np.pi**2 * t_end) * np.sin(np.pi * x)
    assert t[-1] == t_end
    assert np.max(np.abs(u[-1] - expected)) < 5e-4


def test_heat_implicit_non_multiple_accuracy():
    x = np.linspace(0, 1, 41)
    u0 = np.sin(np.pi * x)
    alpha, t_end = 0.1, 0.5
    t, _, u = heat_equation_implicit(u0, x, t_end=t_end, dt=0.0013, alpha=alpha)
    expected = np.exp(-alpha * np.pi**2 * t_end) * np.sin(np.pi * x)
    assert t[-1] == t_end
    assert np.max(np.abs(u[-1] - expected)) < 1e-3


def test_wave_non_multiple_accuracy():
    x = np.linspace(0, 1, 101)
    u0 = np.sin(np.pi * x)
    v0 = np.zeros(len(x))
    t_end = 0.5
    t, _, u = wave_equation_explicit(u0, v0, x, t_end=t_end, dt=0.0073, c=1.0)
    expected = np.cos(np.pi * t_end) * np.sin(np.pi * x)
    assert t[-1] == t_end
    assert np.max(np.abs(u[-1] - expected)) < 1e-3


def test_wave_initial_velocity_non_multiple():
    # u = sin(pi x) sin(pi t)/pi solves u_tt = u_xx with v0 = sin(pi x)
    x = np.linspace(0, 1, 101)
    u0 = np.zeros(len(x))
    v0 = np.sin(np.pi * x)
    t_end = 0.37
    t, _, u = wave_equation_explicit(u0, v0, x, t_end=t_end, dt=0.004, c=1.0)
    expected = np.sin(np.pi * t_end) / np.pi * np.sin(np.pi * x)
    assert t[-1] == t_end
    assert np.max(np.abs(u[-1] - expected)) < 1e-4


def _hot_side(size):
    return lambda X, Y: np.where((Y == 1) & (X > 0) & (X < 1), size, 0.0)


def test_laplace_2d_not_converged_is_an_error():
    # After 50 sweeps the centre is at 2.2 instead of 25.
    with pytest.raises(ValueError, match="50 sweeps"):
        laplace_equation_2d(31, 31, (0, 1), (0, 1), _hot_side(100.0), max_iter=50)


@pytest.mark.parametrize("size", [1e-8, 1.0, 1e10])
def test_laplace_2d_tolerance_follows_the_boundary_values(size):
    _, _, u = laplace_equation_2d(11, 11, (0, 1), (0, 1), _hot_side(size))
    assert u[5, 5] / size == pytest.approx(0.25, abs=1e-4)


def test_laplace_2d_constant_bc():
    _, _, u = laplace_equation_2d(5, 5, (0, 1), (0, 1), lambda X, Y: 3.0)
    assert np.allclose(u, 3.0)


def test_laplace_2d_non_finite_bc():
    with pytest.raises(ValueError, match="finite"):
        laplace_equation_2d(5, 5, (0, 1), (0, 1), lambda X, Y: np.where(X > 0.4, np.nan, X))


def test_uneven_grid_is_an_error():
    x = np.linspace(0, 1, 21) ** 2
    u0 = np.sin(np.pi * x)
    for solve in (heat_equation_explicit, heat_equation_implicit):
        with pytest.raises(ValueError, match="equally spaced"):
            solve(u0, x, 1e-5, 1e-6, 1.0)
    with pytest.raises(ValueError, match="equally spaced"):
        wave_equation_explicit(u0, 0 * x, x, 0.01, 0.001, 1.0)


def test_wave_descending_grid_respects_cfl():
    x = np.linspace(1, 0, 21)
    with pytest.raises(ValueError, match="CFL"):
        wave_equation_explicit(np.sin(np.pi * x), 0 * x, x, 1.0, 0.2, 1.0)


def test_stability_limits_tolerate_rounding():
    for cells in range(3, 60):
        x = np.linspace(0, 1, cells + 1)
        dt = 0.5 / cells**2
        heat_equation_explicit(0 * x, x, dt, dt, 1.0)
        wave_equation_explicit(0 * x, 0 * x, x, 1 / cells, 1 / cells, 1.0)


def test_heat_implicit_matches_dense_solve():
    x = np.linspace(0, 2, 12)
    u0 = x**2
    t, _, u = heat_equation_implicit(u0, x, 0.1, 0.03, 0.7, bc_left=1.0, bc_right=4.0)
    v = u0.copy()
    for step in np.diff(t):
        r = 0.7 * step / (x[1] - x[0]) ** 2
        A = np.eye(12)
        for j in range(1, 11):
            A[j, j - 1 : j + 2] = -r, 1 + 2 * r, -r
        v[0], v[-1] = 1.0, 4.0
        v = np.linalg.solve(A, v)
    assert np.allclose(u[-1], v, rtol=1e-12)


def test_heat_implicit_short_last_step_on_a_tiny_time_scale():
    # Steps far below 1e-15 must not be mistaken for each other.
    x = np.linspace(0, 1, 21)
    u0 = np.sin(np.pi * x)
    _, _, u = heat_equation_implicit(u0, x, 0.24, 0.1, 1.0)
    _, _, tiny = heat_equation_implicit(u0, x * 1e-8, 0.24e-16, 0.1e-16, 1.0)
    assert np.allclose(tiny, u, rtol=1e-9)
