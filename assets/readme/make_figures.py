"""Draw the README gallery with the repository's own implementations.

Run: python assets/readme/make_figures.py   (takes a few seconds)
It also prints every number quoted in the README.
"""

import importlib.util
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from numviz import BLUES, C, use_style

use_style()
plt.rcParams.update({"axes.titlesize": 14, "font.size": 12})


def load(path):
    """Import one implementation file; every method folder uses the same package name."""
    spec = importlib.util.spec_from_file_location(Path(path).stem, ROOT / "src" / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def finish(fig, name):
    fig.savefig(HERE / name, dpi=130)
    plt.close(fig)


def square(title):
    fig, ax = plt.subplots(figsize=(5, 5), layout="constrained")
    ax.set_title(title)
    return fig, ax


def newton_basins(n=360):
    newton = load("1_root_and_extrema_finding/newton_raphson/implementation/newton_raphson.py")
    roots = np.exp(2j * np.pi * np.arange(3) / 3)
    side = np.linspace(-1.6, 1.6, n)
    image = np.ones((n, n, 3))
    colors = [np.array(to_rgb(c)) for c in (C.blue, C.orange, C.aqua)]
    for i, y in enumerate(side):
        for j, x in enumerate(side):
            calls = 0

            def df(z):
                nonlocal calls
                calls += 1
                return 3 * z * z

            try:
                z = newton.newton_raphson(lambda z: z**3 - 1, df, complex(x, y), max_iterations=60)
            except ValueError:
                continue
            fade = min(1.0, 0.25 + 1.6 / calls**0.5)
            image[i, j] = 1 - fade * (1 - colors[np.argmin(abs(roots - z))])
    fig, ax = square("Newton's method on z³ = 1")
    ax.imshow(image, origin="lower", extent=(-1.6, 1.6, -1.6, 1.6), interpolation="bilinear")
    ax.plot(roots.real, roots.imag, "o", color="white", mec=C.ink, ms=9)
    ax.set(xlabel="Re(start)", ylabel="Im(start)")
    ax.grid(False)
    finish(fig, "newton_basins.png")


def orbits():
    euler = load("7_ordinary_differential_equations/euler/implementation/euler.py")
    rk = load("7_ordinary_differential_equations/runge_kutta/implementation/runge_kutta.py")

    def spring(t, u):
        return np.array([u[1], -u[0]])

    h, start = 0.1, np.array([1.0, 0.0])
    _, e = euler.euler_method(spring, 0, start, 20, h)
    _, r = rk.runge_kutta_4(spring, 0, start, 20, h)
    fig, ax = square("A frictionless spring, h = 0.1")
    ax.plot(e[:, 0], e[:, 1], color=C.orange, label="Euler")
    ax.plot(r[:, 0], r[:, 1], color=C.blue, label="Runge-Kutta 4")
    ax.plot(*start, "o", color=C.ink)
    ax.set(xlabel="position", ylabel="velocity", xlim=(-3.1, 3.1), ylim=(-3.1, 3.7), aspect="equal")
    ax.legend(loc="upper right", ncols=2)
    finish(fig, "orbits.png")
    print("spring amplitude at t = 20:  Euler", np.hypot(*e[-1]), " RK4", np.hypot(*r[-1]))


def runge():
    lagrange = load("6_regression/lagrange_polynomial/implementation/lagrange_polynomial.py")
    spline = load("6_regression/cubic_spline/implementation/cubic_spline.py")

    def f(x):
        return 1 / (1 + 25 * x**2)

    nodes = np.linspace(-1, 1, 11)
    x = np.linspace(-1, 1, 801)
    poly = np.array([lagrange.lagrange_polynomial(nodes, f(nodes), p) for p in x])
    s = spline.cubic_spline(nodes, f(nodes))
    smooth = np.array([float(s(p)) for p in x])
    fig, ax = square("Same 11 points, two curves")
    ax.plot(x, poly, color=C.orange, label="degree-10 polynomial")
    ax.plot(x, smooth, color=C.blue, label="cubic spline")
    ax.plot(nodes, f(nodes), "o", color=C.ink, ms=6, label="data")
    ax.set(xlabel="x", ylabel="y", ylim=(-0.5, 2.5))
    ax.legend(loc="upper center")
    finish(fig, "runge.png")
    print("largest error:  polynomial", abs(poly - f(x)).max(), " spline", abs(smooth - f(x)).max())


def rosenbrock():
    local = load("8_optimization/local_optimization/implementation/local_optimization.py")

    def f(p):
        return (1 - p[0]) ** 2 + 100 * (p[1] - p[0] ** 2) ** 2

    def grad(p):
        a = p[1] - p[0] ** 2
        return np.array([-2 * (1 - p[0]) - 400 * p[0] * a, 200 * a])

    start = np.array([-1.2, 1.0])
    descent = []

    def traced(p):
        descent.append(p.copy())
        return grad(p)

    local.gradient_descent_optimize(f, traced, start, learning_rate=0.001, max_iterations=200000)
    quasi = [start]
    local.bfgs(f, grad, start, callback=lambda p: quasi.append(p.copy()))
    first, quasi = np.array(descent[:1000]), np.array(quasi)
    X, Y = np.meshgrid(np.linspace(-1.6, 1.5, 300), np.linspace(-0.6, 1.9, 300))
    fig, ax = square("Down the Rosenbrock valley")
    ax.contourf(X, Y, np.log10(f((X, Y)) + 1e-2), 14, cmap=BLUES.reversed(), alpha=0.55)
    ax.plot(first[:, 0], first[:, 1], color=C.orange, lw=2.5, label="gradient descent, 1000 steps")
    ax.plot(quasi[:, 0], quasi[:, 1], "o-", color=C.ink, ms=4, lw=1.3, label=f"BFGS, all {len(quasi) - 1} steps")
    ax.plot(1, 1, "*", color="white", mec=C.ink, ms=17)
    ax.set(xlabel="x", ylabel="y")
    ax.grid(False)
    ax.legend(loc="lower left", frameon=True, framealpha=0.95, edgecolor="none")
    finish(fig, "rosenbrock.png")
    print("Rosenbrock steps to convergence:  gradient descent", len(descent) - 1, " BFGS", len(quasi) - 1)


def differences():
    ahead = load("3_derivatives/forward_difference/implementation/forward_difference.py")
    both = load("3_derivatives/central_difference/implementation/central_difference.py")
    steps = np.logspace(-14, 0, 220)
    fig, ax = square("Smaller steps, worse answers")
    for method, color, label in (
        (ahead.forward_difference, C.orange, "forward difference"),
        (both.central_difference, C.blue, "central difference"),
    ):
        error = np.array([abs(method(np.sin, 1.0, h) - np.cos(1)) for h in steps])
        ax.loglog(steps, np.maximum(error, 1e-14), ".", ms=5, color=color, label=label)
        print(label, "best error", error.min(), "at h =", steps[error.argmin()])
    ax.set(xlabel="step h", ylabel="error in the derivative of sin x at 1", ylim=(1e-13, 30))
    ax.legend(loc="upper center")
    finish(fig, "differences.png")


def elliptic():
    curve = load("9_cryptography/elliptic_curves/implementation/elliptic_curves.py")
    a, b, p = 2, 3, 97
    points = np.array([(x, y) for x in range(p) for y in range(p) if curve.is_on_curve((x, y), a, b, p)])
    fig, ax = square("y² = x³ + 2x + 3, modulo 97")
    ax.axhline(p / 2, ls="--", lw=1.3, color=C.gray)
    ax.plot(points[:, 0], points[:, 1], "o", ms=6, color=C.blue)
    ax.set(xlabel="x", ylabel="y", xlim=(-3, 100), ylim=(-3, 100), aspect="equal")
    finish(fig, "elliptic.png")
    print("points on the curve, without infinity:", len(points))


if __name__ == "__main__":
    for draw in (orbits, runge, rosenbrock, differences, elliptic, newton_basins):
        draw()
