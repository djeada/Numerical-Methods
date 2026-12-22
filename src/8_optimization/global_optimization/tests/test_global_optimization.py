# test_global_optimization.py
import pytest
import numpy as np
from ..implementation.global_optimization import (
    grid_search,
    simulated_annealing,
    genetic_algorithm,
)


def rastrigin(x):
    A = 10
    return A * len(x) + np.sum(x ** 2 - A * np.cos(2 * np.pi * x))


def sphere(x):
    return np.sum(x ** 2)


# Grid Search Tests


def test_grid_search_sphere_1d():
    best_x, best_f = grid_search(sphere, [(-5, 5)], n_points=101)
    assert np.abs(best_x[0]) < 0.1
    assert best_f < 0.01


def test_grid_search_sphere_2d():
    best_x, best_f = grid_search(sphere, [(-5, 5), (-5, 5)], n_points=51)
    assert np.linalg.norm(best_x) < 0.3
    assert best_f < 0.1


def test_grid_search_shifted_minimum():
    f = lambda x: (x[0] - 2) ** 2 + (x[1] + 1) ** 2
    best_x, best_f = grid_search(f, [(0, 4), (-3, 1)], n_points=81)
    assert np.abs(best_x[0] - 2) < 0.1
    assert np.abs(best_x[1] + 1) < 0.1


def test_grid_search_returns_best():
    f = lambda x: x[0] ** 2
    best_x, best_f = grid_search(f, [(-10, 10)], n_points=21)
    assert np.abs(best_x[0]) < 1.0


# Simulated Annealing Tests


def test_sa_sphere():
    best_x, best_f = simulated_annealing(
        sphere, [(-5, 5), (-5, 5)], T0=10, max_iterations=20000, seed=42
    )
    assert best_f < 0.5


def test_sa_rastrigin_1d():
    best_x, best_f = simulated_annealing(
        rastrigin, [(-5.12, 5.12)], T0=20, max_iterations=50000, seed=42
    )
    assert best_f < 2.0


def test_sa_with_initial_point():
    best_x, best_f = simulated_annealing(
        sphere, [(-5, 5), (-5, 5)], x0=np.array([4.0, 4.0]),
        T0=10, max_iterations=20000, seed=42
    )
    assert best_f < 1.0


def test_sa_respects_bounds():
    best_x, best_f = simulated_annealing(
        sphere, [(-1, 1), (-1, 1)], T0=5, max_iterations=5000, seed=42
    )
    assert np.all(best_x >= -1.0) and np.all(best_x <= 1.0)


# Genetic Algorithm Tests


def test_ga_sphere():
    best_x, best_f = genetic_algorithm(
        sphere, [(-5, 5), (-5, 5)], pop_size=50, n_generations=200, seed=42
    )
    assert best_f < 0.5


def test_ga_rastrigin_1d():
    best_x, best_f = genetic_algorithm(
        rastrigin, [(-5.12, 5.12)], pop_size=100, n_generations=300, seed=42
    )
    assert best_f < 2.0


def test_ga_respects_bounds():
    best_x, best_f = genetic_algorithm(
        sphere, [(-2, 2), (-2, 2)], pop_size=30, n_generations=100, seed=42
    )
    assert np.all(best_x >= -2.0) and np.all(best_x <= 2.0)


def test_ga_shifted_minimum():
    f = lambda x: (x[0] - 3) ** 2 + (x[1] + 2) ** 2
    best_x, best_f = genetic_algorithm(
        f, [(0, 6), (-5, 0)], pop_size=50, n_generations=200, seed=42
    )
    assert best_f < 1.0


# Defaults, scales and unusable input


def shifted_rastrigin(x):
    return rastrigin(x - np.array([1.7, -2.3]))


BOX = [(-5.12, 5.12)] * 2


def test_sa_default_start_is_random():
    # The centre of the box would solve every centred test function for free
    values = [simulated_annealing(rastrigin, BOX, max_iterations=0, seed=s)[1] for s in range(5)]
    assert min(values) > 1.0 and len(set(values)) == 5


@pytest.mark.parametrize("budget", [500, 5000])
def test_sa_default_cooling_spans_the_budget(budget):
    # From T0 to T0 / 1000 in exactly max_iterations proposals
    start = dict(x0=np.array([-4.0, 4.0]), T0=10, sigma=0.5, max_iterations=budget, seed=0)
    default = simulated_annealing(shifted_rastrigin, BOX, **start)
    explicit = simulated_annealing(
        shifted_rastrigin, BOX, cooling_rate=0.001 ** (1 / budget), **start
    )
    assert np.array_equal(default[0], explicit[0]) and default[1] == explicit[1]


@pytest.mark.parametrize("f_scale, x_scale", [(1024.0, 1.0), (1.0, 128.0), (2.0**-20, 2.0**-7)])
def test_sa_defaults_follow_the_units(f_scale, x_scale):
    x, fx = simulated_annealing(shifted_rastrigin, BOX, max_iterations=1000, seed=1)
    y, fy = simulated_annealing(
        lambda x: f_scale * shifted_rastrigin(x / x_scale),
        [(x_scale * lo, x_scale * hi) for lo, hi in BOX],
        max_iterations=1000,
        seed=1,
    )
    assert np.allclose(y, x_scale * x) and np.isclose(fy, f_scale * fx)


def test_sa_defaults_solve_shifted_rastrigin():
    wins = [
        simulated_annealing(shifted_rastrigin, BOX, max_iterations=2000, seed=s)[1] < 0.5
        for s in range(20)
    ]
    assert np.mean(wins) >= 0.7


def test_sa_input_checks():
    with pytest.raises(ValueError, match="inside the bounds"):
        simulated_annealing(sphere, [(-1, 1)], x0=np.array([3.0]), seed=0)
    with pytest.raises(ValueError, match="cooling_rate"):
        simulated_annealing(sphere, [(-1, 1)], cooling_rate=1.5, seed=0)
    x, _ = simulated_annealing(sphere, [(-5, 5)] * 2, x0=[1, 2], seed=0)
    assert np.all(np.abs(x) < 0.1)


@pytest.mark.parametrize("solve", [grid_search, simulated_annealing, genetic_algorithm])
def test_nan_is_never_the_best_value(solve):
    def f(x):
        return np.nan if x[0] < 0 else (x[0] - 1) ** 2

    kwargs = {"n_points": 41} if solve is grid_search else {"seed": 0}
    x, fx = solve(f, [(-5, 5)], **kwargs)
    assert abs(x[0] - 1) < 0.1 and fx < 0.01
    with pytest.raises(ValueError, match="not finite"):
        solve(lambda x: np.nan, [(-5, 5)], **kwargs)


@pytest.mark.parametrize("solve", [grid_search, simulated_annealing, genetic_algorithm])
def test_reversed_bounds_raise(solve):
    with pytest.raises(ValueError, match="lower, upper"):
        solve(sphere, [(5, -5)])


def test_too_few_points_or_individuals_raise():
    with pytest.raises(ValueError, match="n_points"):
        grid_search(sphere, [(-5, 5)], n_points=1)
    with pytest.raises(ValueError, match="pop_size"):
        genetic_algorithm(sphere, [(-5, 5)], pop_size=1)


def test_grid_search_does_not_store_the_grid():
    tracemalloc = pytest.importorskip("tracemalloc")
    tracemalloc.start()
    grid_search(lambda x: x[0], [(0, 1)] * 5, n_points=8)  # 32,768 points
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    assert peak < 200_000
