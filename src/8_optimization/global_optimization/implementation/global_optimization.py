# global_optimization.py
import itertools
import numpy as np
from typing import Callable, Optional, Tuple, List, Union


def _box(bounds: List[Tuple[float, float]]) -> Tuple[np.ndarray, np.ndarray]:
    """Split the bounds into arrays of lower and upper limits."""
    lowers, uppers = np.array(bounds, dtype=float).T
    if not np.all(lowers <= uppers) or not np.all(np.isfinite(uppers - lowers)):
        raise ValueError("Each bound must be a finite pair (lower, upper).")
    return lowers, uppers


def _value(f: Callable[[np.ndarray], float], x: np.ndarray) -> float:
    """f(x), with NaN replaced by infinity so that it never counts as the best."""
    value = float(f(x))
    return np.inf if np.isnan(value) else value


def grid_search(
    f: Callable[[np.ndarray], float],
    bounds: List[Tuple[float, float]],
    n_points: int = 50,
) -> Tuple[np.ndarray, float]:
    """
    Brute-force grid search for global optimization.

    Evaluates f at every point on a regular grid over the given bounds
    and returns the point with the smallest function value. In n dimensions
    that takes n_points**n evaluations.

    Args:
        f: Objective function mapping an n-dimensional vector to a scalar.
        bounds: List of (lower, upper) bounds for each dimension.
        n_points: Number of grid points per dimension, at least 2 so that both
            ends of every interval are included.

    Returns:
        Tuple of (best_x, best_f) where best_x is the approximate
        global minimizer and best_f is the corresponding function value.

    Raises:
        ValueError: If a bound is reversed or infinite, or n_points < 2.
        ValueError: If f is not finite at any grid point.
    """
    if n_points < 2:
        raise ValueError("n_points must be at least 2.")
    lowers, uppers = _box(bounds)
    axes = [np.linspace(lo, hi, n_points) for lo, hi in zip(lowers, uppers)]

    best_x, best_f = None, np.inf
    for point in itertools.product(*axes):  # one point at a time, to save memory
        x = np.array(point)
        fx = _value(f, x)
        if fx < best_f:
            best_x, best_f = x, fx

    if best_x is None:
        raise ValueError("f is not finite at any grid point.")
    return best_x, best_f


def _typical_change(
    f: Callable[[np.ndarray], float],
    lowers: np.ndarray,
    uppers: np.ndarray,
    sigma: np.ndarray,
    rng: np.random.Generator,
    n_pairs: int = 20,
) -> float:
    """Mean |f(y) - f(x)| between random points x of the box and proposals y."""
    changes = []
    for _ in range(n_pairs):
        x = rng.uniform(lowers, uppers)
        y = np.clip(x + sigma * rng.standard_normal(len(x)), lowers, uppers)
        fx, fy = _value(f, x), _value(f, y)
        if np.isfinite(fx) and np.isfinite(fy):
            changes.append(abs(fy - fx))
    return float(np.mean(changes)) if changes else 1.0


def simulated_annealing(
    f: Callable[[np.ndarray], float],
    bounds: List[Tuple[float, float]],
    x0: Optional[np.ndarray] = None,
    T0: Optional[float] = None,
    cooling_rate: Optional[float] = None,
    sigma: Optional[Union[float, np.ndarray]] = None,
    max_iterations: int = 10000,
    seed: Optional[int] = None,
) -> Tuple[np.ndarray, float]:
    """
    Simulated annealing for global optimization.

    Uses a probabilistic acceptance criterion to escape local minima
    by occasionally accepting moves that increase the objective value.

    The defaults adapt to the problem: the step to the size of the box, the
    starting temperature to the typical change of f in one step, and the
    cooling to max_iterations.

    Args:
        f: Objective function.
        bounds: List of (lower, upper) bounds for each dimension.
        x0: Initial point inside the bounds, optional. Defaults to a random
            point of the box.
        T0: Initial temperature, in the units of f. Defaults to the average
            change |f(y) - f(x)| over 20 random proposals, which costs 40
            evaluations in addition to max_iterations.
        cooling_rate: Multiplicative cooling factor in (0, 1], applied after
            every proposal. Defaults to the factor that brings the temperature
            down to T0 / 1000 after max_iterations.
        sigma: Standard deviation of the perturbation, one number or one per
            dimension. Defaults to 5% of the width of the box.
        max_iterations: Number of proposals.
        seed: Random seed for reproducibility. Without it every call gives a
            different result.

    Returns:
        Tuple of (best_x, best_f), the best point visited, which is usually not
        the last one.

    Raises:
        ValueError: If a bound is reversed or infinite, x0 lies outside the
            bounds, or cooling_rate is not in (0, 1].
        ValueError: If f is not finite at any point visited.
    """
    rng = np.random.default_rng(seed)
    lowers, uppers = _box(bounds)
    n = len(lowers)

    x = rng.uniform(lowers, uppers) if x0 is None else np.array(x0, dtype=float)
    if x.shape != (n,) or np.any(x < lowers) or np.any(x > uppers):
        raise ValueError("x0 must be a point inside the bounds.")
    if sigma is None:
        sigma = 0.05 * (uppers - lowers)
    if T0 is None:
        T0 = _typical_change(f, lowers, uppers, sigma, rng)
    if cooling_rate is None:
        cooling_rate = 0.001 ** (1.0 / max(max_iterations, 1))
    if not 0.0 < cooling_rate <= 1.0:
        raise ValueError("cooling_rate must lie in (0, 1].")

    fx = _value(f, x)
    best_x = x.copy()
    best_f = fx
    T = T0

    for _ in range(max_iterations):
        candidate = x + sigma * rng.standard_normal(n)
        candidate = np.clip(candidate, lowers, uppers)
        fc = _value(f, candidate)

        # The floor on T avoids 0/0 once the temperature has underflowed
        if fc <= fx or rng.random() < np.exp(-(fc - fx) / max(T, 1e-300)):
            x = candidate
            fx = fc

        if fx < best_f:
            best_f = fx
            best_x = x.copy()

        T *= cooling_rate

    if not np.isfinite(best_f):
        raise ValueError("f is not finite at any point visited; restrict the bounds.")
    return best_x, best_f


def genetic_algorithm(
    f: Callable[[np.ndarray], float],
    bounds: List[Tuple[float, float]],
    pop_size: int = 50,
    n_generations: int = 200,
    mutation_rate: float = 0.1,
    crossover_rate: float = 0.7,
    seed: Optional[int] = None,
) -> Tuple[np.ndarray, float]:
    """
    Genetic algorithm for global optimization.

    Evolves a population of candidate solutions using selection,
    crossover, and mutation operators inspired by biological evolution.

    Args:
        f: Objective function.
        bounds: List of (lower, upper) bounds for each dimension.
        pop_size: Population size, at least 2.
        n_generations: Number of generations.
        mutation_rate: Probability of mutating each gene.
        crossover_rate: Probability of crossover between two parents.
        seed: Random seed for reproducibility. Without it every call gives a
            different result.

    Returns:
        Tuple of (best_x, best_f), the best individual of any generation.

    Raises:
        ValueError: If a bound is reversed or infinite, or pop_size < 2.
        ValueError: If f is not finite at any individual.
    """
    if pop_size < 2:
        raise ValueError("pop_size must be at least 2.")
    rng = np.random.default_rng(seed)
    lowers, uppers = _box(bounds)
    n = len(lowers)
    widths = uppers - lowers

    population = rng.uniform(lowers, uppers, size=(pop_size, n))
    fitness = np.array([_value(f, ind) for ind in population])

    best_idx = np.argmin(fitness)
    best_x = population[best_idx].copy()
    best_f = float(fitness[best_idx])

    for _ in range(n_generations):
        # Tournament selection
        new_population = np.empty_like(population)
        for i in range(pop_size):
            a, b = rng.choice(pop_size, size=2, replace=False)
            winner = a if fitness[a] < fitness[b] else b
            new_population[i] = population[winner]

        # Crossover
        for i in range(0, pop_size - 1, 2):
            if rng.random() < crossover_rate:
                alpha = rng.uniform(0, 1, size=n)
                child1 = alpha * new_population[i] + (1 - alpha) * new_population[i + 1]
                child2 = (1 - alpha) * new_population[i] + alpha * new_population[i + 1]
                new_population[i] = child1
                new_population[i + 1] = child2

        # Mutation
        for i in range(pop_size):
            mask = rng.random(n) < mutation_rate
            steps = 0.1 * widths[mask] * rng.standard_normal(np.count_nonzero(mask))
            new_population[i, mask] += steps

        population = np.clip(new_population, lowers, uppers)
        fitness = np.array([_value(f, ind) for ind in population])

        gen_best_idx = np.argmin(fitness)
        if fitness[gen_best_idx] < best_f:
            best_f = float(fitness[gen_best_idx])
            best_x = population[gen_best_idx].copy()

    if not np.isfinite(best_f):
        raise ValueError("f is not finite at any individual; restrict the bounds.")
    return best_x, best_f
