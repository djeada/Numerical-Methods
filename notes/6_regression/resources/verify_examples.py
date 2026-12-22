"""Recompute every number quoted in the interpolation and regression notes.

Run: python notes/6_regression/resources/verify_examples.py
"""

import importlib.util
from math import factorial
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import trapezoid
from scipy.interpolate import CubicSpline, PchipInterpolator, RBFInterpolator

SRC = Path(__file__).resolve().parents[3] / "src" / "6_regression"


def repo(method, module):
    """Load ``src/6_regression/<method>/implementation/<module>.py``."""
    path = SRC / method / "implementation" / f"{module}.py"
    spec = importlib.util.spec_from_file_location(module, path)
    loaded = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(loaded)
    return loaded


def close(actual, quoted, digits):
    """Assert that ``quoted`` is ``actual`` rounded to ``digits`` decimals."""
    assert_allclose(actual, quoted, rtol=0, atol=0.5001 * 10.0**-digits)


def refused(call, reason):
    """Assert that ``call`` raises a ValueError that mentions ``reason``."""
    try:
        call()
    except ValueError as error:
        assert reason in str(error), error
    else:
        raise AssertionError(f"no ValueError about {reason!r}")


def near(actual, quoted, rtol=0.05):
    """Assert a rounded claim such as "about 30 times"."""
    assert_allclose(actual, quoted, rtol=rtol)


# --- small tools shared with the plot scripts ---------------------------------


def divided_differences(x, y):
    a = np.array(y, dtype=float)
    for j in range(1, len(x)):
        a[j:] = (a[j:] - a[j - 1 : -1]) / (x[j:] - x[:-j])
    return a


def newton_eval(x, a, q):
    value = np.full_like(np.asarray(q, dtype=float), a[-1])
    for k in range(len(a) - 2, -1, -1):
        value = a[k] + (q - x[k]) * value
    return value


def leja_order(x):
    rest = list(x)
    order = [max(rest, key=abs)]
    rest.remove(order[0])
    while rest:
        far = max(rest, key=lambda t: np.prod(np.abs(t - np.array(order))))
        order.append(far)
        rest.remove(far)
    return np.array(order)


def runge(x):
    return 1 / (1 + 25 * np.asarray(x) ** 2)


def chebyshev(n):
    return np.cos((2 * np.arange(n + 1) + 1) * np.pi / (2 * n + 2))


def barycentric(x, y):
    """The interpolating polynomial, as a function of the query points.

    SciPy's BarycentricInterpolator multiplies the weights in random order, so
    its last digits differ from run to run. These are reproducible.
    """
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    gaps = x[:, None] - x
    np.fill_diagonal(gaps, 1)
    weights = 1 / np.prod(gaps, axis=1)

    def p(q):
        distance = np.asarray(q, dtype=float)[..., None] - x
        at_node = distance == 0
        terms = weights / np.where(at_node, 1, distance)
        value = terms @ y / terms.sum(axis=-1)
        return np.where(at_node.any(axis=-1), y[at_node.argmax(axis=-1)], value)

    return p


def lebesgue(nodes, x):
    L = [barycentric(nodes, row)(x) for row in np.eye(len(nodes))]
    return np.abs(L).sum(axis=0)


def wavy(x):
    return np.exp(x) * np.sin(3 * x)


def gauss_matrix(x, eps):
    return np.exp(-((eps * (x[:, None] - x)) ** 2))


def bells_unchecked(x, y, eps):
    """The Gaussian interpolant without the safety checks of the repository class."""
    weights = np.linalg.solve(gauss_matrix(x, eps), y)
    return lambda q: np.exp(-((eps * (q[:, None] - x)) ** 2)) @ weights


def leave_one_out(x, y, eps):
    """Prediction error at each node when that node is left out."""
    A = gauss_matrix(x, eps)
    return np.linalg.solve(A, y) / np.diag(np.linalg.inv(A))


def hills(x, y):
    return np.sin(3 * x) * np.cos(2 * y) + x


def scattered_sites(n):
    return np.random.default_rng(1).uniform(size=(800, 2))[:n]


def tps(sites, z, q, smoothing=0.0):
    return RBFInterpolator(sites, z, kernel="thin_plate_spline", degree=1, smoothing=smoothing)(q)


def outlier_data():
    """Ten points near 1 + 0.5 x; the last reading has gone wrong."""
    x = np.arange(10.0)
    y = 1 + 0.5 * x + np.random.default_rng(4).normal(0, 0.3, 10)
    y[-1] = 14.0
    return x, y


def huber_fit(X, y, delta=0.5, steps=100):
    """Iteratively reweighted least squares for the Huber loss."""
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    for _ in range(steps):
        root = np.sqrt(np.minimum(1, delta / np.maximum(np.abs(y - X @ beta), 1e-12)))
        beta = np.linalg.lstsq(root[:, None] * X, root * y, rcond=None)[0]
    return beta


def interpolants(x, y):
    """The four one-dimensional interpolants compared in interpolation.md."""
    Gaussian = repo("gaussian_interpolation", "gaussian_rbf").GaussianRBFInterpolator
    return {
        "linear": lambda q: np.interp(q, x, y),
        "polynomial": barycentric(x, y),
        "spline": CubicSpline(x, y, bc_type="natural"),
        "gaussian": Gaussian(x, y, 0.8 / (x[1] - x[0])),
    }


NOISE = 0.25


def wave(x):
    return np.sin(2 * np.pi * x)


def noisy_sample(n=30, seed=4):
    """Training data of regression.md: a sine wave plus noise, and 1000 new points."""
    rng = np.random.default_rng(seed)
    x = np.sort(rng.uniform(0, 1, n))
    y = wave(x) + rng.normal(0, NOISE, n)
    x_new = rng.uniform(0, 1, 1000)
    return x, y, x_new, wave(x_new) + rng.normal(0, NOISE, 1000)


def rmse(a, b):
    return np.sqrt(np.mean((np.asarray(a) - b) ** 2))


def polynomial_errors(degree):
    """Training, cross-validated and new-data RMSE for the regression.md sample."""
    comparison = repo("regression_methods_comparison", "regression_methods_comparison")
    x, y, x_new, y_new = noisy_sample()
    model = {"m": comparison.polynomial_fit_predict(degree)}
    fit = np.polynomial.Polynomial.fit(x, y, degree)
    cv = comparison.cross_validate_methods(x, y, model, n_folds=10)["m"]["rmse"]
    return rmse(fit(x), y), cv, rmse(fit(x_new), y_new)


def bias_variance(degree, repeats=2000):
    """Squared bias and variance, averaged over 30 fixed equally spaced points."""
    x = np.linspace(0, 1, 30)
    Q = np.linalg.qr(np.vander(2 * x - 1, degree + 1))[0]
    y = wave(x) + np.random.default_rng(0).normal(0, NOISE, (repeats, 30))
    fits = y @ Q @ Q.T
    return np.mean((fits.mean(axis=0) - wave(x)) ** 2), np.mean(fits.var(axis=0))


def ridge_polynomial(x, y, degree, lam):
    """Ridge fit in the Legendre basis on [-1, 1]; the constant is not penalized."""
    basis = lambda t: np.polynomial.legendre.legvander(2 * np.asarray(t) - 1, degree)
    X = basis(x)
    penalty = lam * np.eye(degree + 1)
    penalty[0, 0] = 0
    beta = np.linalg.solve(X.T @ X + penalty, X.T @ y)
    return lambda t: basis(t) @ beta


# --- one check per note -------------------------------------------------------


def check_linear_interpolation():
    linear = repo("linear_interpolation", "linear_interpolation").linear_interpolation
    nodes = np.array([2.0, 3.0])
    close(np.log(nodes), [0.693147, 1.098612], 6)
    estimate = linear(nodes, np.log(nodes), 2.5)
    close([estimate, np.log(2.5), np.log(2.5) - estimate], [0.895880, 0.916291, 0.020411], 6)
    assert np.log(2.5) - estimate < 1 / 32 == 0.03125
    close(1 / 2.5**2 / 8, 0.02, 10)
    assert abs(0.02 / (np.log(2.5) - estimate) - 1) < 0.021

    q = np.linspace(0, np.pi, 400001)
    errors = []
    for n, h, error, bound in [
        (2, 1.5708, 0.2105, None),
        (4, 0.7854, 0.070378, 0.077106),
        (8, 0.3927, 0.018846, 0.019277),
        (16, 0.1963, 0.004792, 0.004819),
        (32, 0.0982, 0.001203, 0.001205),
    ]:
        x = np.linspace(0, np.pi, n + 1)
        errors.append(np.max(np.abs(np.interp(q, x, np.sin(x)) - np.sin(q))))
        close(np.pi / n, h, 4)
        close(errors[-1], error, 6 if bound else 4)
        if bound:
            close((np.pi / n) ** 2 / 8, bound, 6)
    close(np.divide(errors[1:-1], errors[2:]), [3.73, 3.93, 3.98], 2)

    q = np.linspace(1, 10, 900001)
    for x in (np.linspace(1, 10, 451), np.geomspace(1, 10, 118)):
        assert np.max(np.abs(np.interp(q, x, np.log(x)) - np.log(q))) < 5e-5
    close(np.log(10) / np.log(1.02), 116.3, 1)

    q = np.linspace(0, 1, 640001)
    x = np.linspace(0, 1, 65)
    close(np.max(np.sqrt(q) - np.interp(q, x, np.sqrt(x))), 0.031, 3)
    close(np.sqrt(1 / 64) / 4, 0.03125, 10)

    outside = -np.log(2) + 2 * np.log(3)
    close([outside, np.log(4)], [1.504077, 1.386294], 6)
    close((outside - np.log(4)) / (np.log(2.5) - estimate), 5.8, 1)


def check_lagrange_polynomial_interpolation():
    lagrange = repo("lagrange_polynomial", "lagrange_polynomial").lagrange_polynomial
    x, y = np.array([0.0, 1, 2]), np.array([1.0, 3, 2])
    assert_allclose([lagrange(x, row, 1.5) for row in np.eye(3)], [-0.125, 0.75, 0.375])
    assert_allclose(lagrange(x, y, 1.5), 2.875)
    q = np.linspace(-1, 3, 9)
    assert_allclose([lagrange(x, y, t) for t in q], 1 + 3.5 * q - 1.5 * q**2, atol=1e-12)
    close(1 + 3.5**2 / 6, 3.04, 2)

    x3 = np.array([2.0, 3, 4])
    p = lagrange(x3, np.log(x3), 2.5)
    close([p, np.log(2.5) - p], [0.910603, 0.005688], 6)
    close([0.375 / 3 / 4**3, 0.375 / 3 / 2**3], [0.00195, 0.01563], 5)

    grid = np.linspace(-1, 1, 20001)

    def error(nodes):
        return np.max(np.abs(barycentric(nodes, runge(nodes))(grid) - runge(grid)))

    for n, equal, cheb, digits in [(4, 0.438, 0.402, (3, 3)), (10, 1.916, 0.109, (3, 3)),
                                   (20, 59.8, 0.0153, (1, 4)), (40, 1.05e5, 2.9e-4, (-3, 5))]:
        close(error(np.linspace(-1, 1, n + 1)), equal, digits[0])
        close(error(chebyshev(n)), cheb, digits[1])
    close(runge(0.95), 0.04, 2)
    for nodes, quoted, digits in [(np.linspace(-1, 1, 11), 0.0085, 4), (chebyshev(10), 0.00098, 5)]:
        close(np.max(np.abs(np.prod(grid[:, None] - nodes, axis=1))), quoted, digits)
    close([lebesgue(np.linspace(-1, 1, 11), grid).max(), lebesgue(chebyshev(10), grid).max()], [29.9, 2.49], 1)
    close(lebesgue(chebyshev(10), grid).max(), 2.49, 2)
    close(lebesgue(np.linspace(-1, 1, 21), grid).max(), 10987, 0)
    close(lebesgue(chebyshev(20), grid).max(), 2.90, 2)
    bump = np.zeros(21)
    bump[10] = 0.01
    close(np.abs(barycentric(np.linspace(-1, 1, 21), bump)(grid)).max(), 18, 0)

    w = np.array([1 / np.prod(x[j] - np.delete(x, j)) for j in range(3)])
    assert_allclose(w, [0.5, -1, 0.5])
    assert_allclose(w / (1.5 - x), [1 / 3, -2, -1])
    assert_allclose(np.dot(w / (1.5 - x), y) / np.sum(w / (1.5 - x)), 2.875)
    assert np.linalg.cond(np.vander(np.arange(2000.0, 2006.0))) > 1e25


def gauss_backward_terms(y, m, t):
    """Terms of Gauss's backward formula, central index m, offset t."""
    terms = [y[m]]
    for k in range(1, len(y)):
        product = np.prod([t - j for j in range(-(k // 2), (k - 1) // 2 + 1)])
        terms.append(product * np.diff(y, k)[m - (k + 1) // 2] / factorial(k))
    return terms


def check_newton_polynomial():
    newton = repo("newton_polynomial", "newton_polynomial").newton_polynomial
    x, y = np.array([0.0, 1, 2, 4]), np.array([1.0, 3, 2, 5])
    a = divided_differences(x, y)
    close(a, [1, 2, -1.5, 0.5833], 4)
    close(divided_differences(x[1:], y[1:]), [3, -1, 0.8333], 4)
    terms = a * np.r_[1, np.cumprod(1.5 - x[:3])]
    assert_allclose(terms, [1, 3, -1.125, -0.21875])
    assert_allclose([newton(x, y, 1.5), newton(x[:3], y[:3], 1.5)], [2.65625, 2.875])
    assert_allclose(newton(x[:3], y[:3], 4.0), -9)

    z = np.array([2.0, 3, 4, 1, 5, 6, 7, 8])
    a = divided_differences(z, np.log(z))
    for k, value, error, term in [
        (1, 0.693147, 0.223144, 0.202733),
        (2, 0.895880, 0.020411, 0.014723),
        (3, 0.910603, 0.005688, 0.010619),
        (4, 0.921221, -0.004931, -0.002734),
        (5, 0.918487, -0.002196, -0.001021),
    ]:
        p = newton_eval(z[:k], a[:k], 2.5)
        close([p, np.log(2.5) - p, a[k] * np.prod(2.5 - z[:k])], [value, error, term], 6)
        assert 0.45 < error / term < 2.2
    ratio = (np.log(2.5) - newton_eval(z[:7], a[:7], 2.5)) / (a[7] * np.prod(2.5 - z[:7]))
    assert 2.7 < ratio < 3

    grid = np.linspace(-1, 1, 2001)

    def error(nodes):
        return np.max(np.abs(newton_eval(nodes, divided_differences(nodes, np.exp(nodes)), grid) - np.exp(grid)))

    n61, n81 = np.sort(chebyshev(60)), np.sort(chebyshev(80))
    assert 5e-5 < error(n61) < 2e-4 and 5e4 < error(n81) < 9e4
    near(np.abs(divided_differences(n61, np.exp(n61))).max(), 2.8e5)
    assert max(error(leja_order(n61)), error(leja_order(n81))) < 5e-15

    y = np.array([2, 3.5, 5, 5.8, 6])
    terms = gauss_backward_terms(y, 2, -0.5)
    assert_allclose(terms, [5, -0.75, 0.0875, -0.04375, 0.01875])
    outward = np.array([2.0, 1, 3, 0, 4])
    assert_allclose(newton(outward, y[outward.astype(int)], 1.5), 4.3125)
    gauss = repo("gaussian_interpolation", "gaussian_interpolation").gaussian_interpolation
    assert_allclose(gauss(np.arange(5.0), y, 1.5), 4.3125)


def bending(x, m):
    h = np.diff(x)
    return np.sum(h / 3 * (m[:-1] ** 2 + m[:-1] * m[1:] + m[1:] ** 2))


def check_cubic_spline_interpolation():
    cubic_spline = repo("cubic_spline", "cubic_spline").cubic_spline
    x, y = np.array([0.0, 1, 2, 4, 5]), np.array([0.0, 2, 1, 3, 2])
    h, d = np.diff(x), np.diff(y) / np.diff(x)
    assert_allclose(d, [2, -1, 1, -1])
    A = np.array([[4.0, 1, 0], [1, 6, 2], [0, 2, 6]])
    assert_allclose(A, np.diag(2 * (h[:-1] + h[1:])) + np.diag(h[1:-1], 1) + np.diag(h[1:-1], -1))
    assert_allclose(6 * np.diff(d), [-18, 12, -12])
    assert_allclose([12 + 18 / 4, 6 - 4 / 5.75, -12 - 2 / 5.75 * 16.5], [16.5, 5.304348, -17.739130], atol=1e-6)
    M = np.linalg.solve(A, 6 * np.diff(d))
    close(M, [-5.508197, 4.032787, -3.344262], 6)
    natural = CubicSpline(x, y, bc_type="natural")
    assert_allclose(natural(x, 2)[1:-1], M)
    by_hand = (M[1] + M[2]) / 12 + (1 - 4 * M[1] / 6) / 2 + (3 - 4 * M[2] / 6) / 2
    close([by_hand, natural(3), cubic_spline(x, y)(3.0)], 1.827869, 6)

    close(bending(x, natural(x, 2)), 31.3, 1)
    second = np.polynomial.Polynomial.fit(x, y, 4).deriv(2)
    square = (second * second).integ()
    close(square(5) - square(0), 99.8, 1)

    q = np.linspace(0, 1, 50001)

    def error(f, n, bc, mask=slice(None)):
        t = np.linspace(0, 1, n + 1)
        return np.max(np.abs(CubicSpline(t, f(t), bc_type=bc)(q) - f(q))[mask])

    slopes = ((1, 1.0), (1, np.e))
    close([error(np.exp, 16, "natural") * 1e4, error(np.exp, 16, slopes) * 1e7], [5.2, 1.1], 1)
    near(error(np.exp, 16, "natural") / error(np.exp, 16, slopes), 4900)
    close(error(np.exp, 16, "natural", (q > 0.25) & (q < 0.75)) * 1e6, 2.6, 1)
    near(error(np.exp, 32, "natural") / error(np.exp, 64, "natural"), 4)
    near(error(np.exp, 32, slopes) / error(np.exp, 64, slopes), 16)
    wave = lambda t: np.sin(2 * np.pi * t)
    near(error(wave, 32, "natural") / error(wave, 64, "natural"), 16)
    assert_allclose(cubic_spline(np.array([0.0, 1, 2]), np.array([0.0, 1, 4]))(0.5), 0.3125)

    steps, q = np.repeat([0.0, 1.0], 4), np.linspace(0, 7, 70001)
    ringing = CubicSpline(np.arange(8), steps, bc_type="natural")(q)
    close([ringing.min(), ringing.max()], [-0.108, 1.108], 3)
    mono = PchipInterpolator(np.arange(8), steps)(q)
    assert mono.min() >= 0 and mono.max() <= 1
    unit = CubicSpline(np.arange(41), np.arange(41) == 20, bc_type="natural")
    close(unit(np.arange(23, 26), 2) / unit(np.arange(22, 25), 2), -0.268, 3)
    peak = np.max(np.abs(unit(np.linspace(29.5, 30.5, 1001))))
    assert 1e-6 < peak < 5e-6


def check_gaussian_interpolation():
    Gaussian = repo("gaussian_interpolation", "gaussian_rbf").GaussianRBFInterpolator
    x, y = np.array([0.0, 1, 2]), np.array([0.0, 0.5, 0])
    a, b = np.exp(-1), np.exp(-4)
    close([a, b, a / (1 + b), 2 * a * a / (1 + b)], [0.367879, 0.018316, 0.361263, 0.265802], 6)
    s = Gaussian(x, y, 1.0)
    close(s.weights, [-0.246025, 0.681015, -0.246025], 6)
    close([np.exp(-0.25), np.exp(-2.25), s(0.5)], [0.778801, 0.105399, 0.312840], 6)
    close(s(5.0), -0.00003, 5)
    close(Gaussian(x, np.ones(3), 1.0)(0.5), 1.0419, 4)
    close(Gaussian(x, y, 0.1)(0.5), 0.3741, 4)
    close(0.5 * (1 - 0.5**2), 0.375, 10)

    # Positive-definiteness proof: the Gaussian as a mix of waves.
    k = np.linspace(-60, 60, 200001)
    for eps, r in ((1.0, 0.7), (3.0, 0.4)):
        g = np.exp(-(k**2) / (4 * eps**2)) / (2 * eps * np.sqrt(np.pi))
        assert_allclose(trapezoid(g * np.cos(k * r), k), np.exp(-((eps * r) ** 2)), rtol=1e-8)

    q = np.linspace(-1, 1, 2001)
    nodes = np.linspace(-1, 1, 11)
    for eps, error in ((5, 0.026), (1, 0.81)):
        close(np.max(np.abs(Gaussian(nodes, runge(nodes), eps)(q) - runge(q))), error, 3 if eps == 5 else 2)

    nodes = np.linspace(-1, 1, 15)
    for eps, error, cond, weight in [
        (10, 1.0e-1, 1.7, 1.4), (5, 5.3e-2, 52, 1.0), (3, 1.5e-2, 6.2e4, 19),
        (2, 1.1e-3, 7.0e8, 5.5e3), (1.5, 2.9e-5, 1.6e12, 2.9e5),
    ]:
        s = Gaussian(nodes, wavy(nodes), eps)
        near(np.max(np.abs(s(q) - wavy(q))), error, 0.04)
        near(np.linalg.cond(gauss_matrix(nodes, eps)), cond, 0.03)
        near(np.abs(s.weights).max(), weight, 0.04)
    assert np.linalg.cond(gauss_matrix(nodes, 1.0)) > 1e16
    Gaussian(nodes, wavy(nodes), 0.7)
    refused(lambda: Gaussian(nodes, wavy(nodes), 0.3), "increase epsilon")
    refused(lambda: Gaussian([0, 1e-9, 1], [0, 1, 2]), "too close")
    e3 = leave_one_out(nodes, wavy(nodes), 3.0)
    for j in (0, 6, 14):
        rest = np.delete(nodes, j)
        assert_allclose(e3[j], wavy(nodes[j]) - Gaussian(rest, wavy(rest), 3.0)(nodes[j]), rtol=1e-6)
    A = gauss_matrix(nodes, 3.0)
    lam = np.linalg.solve(A + 0.01 * np.eye(15), wavy(nodes))
    assert_allclose(wavy(nodes) - A @ lam, 0.01 * lam, atol=1e-12)


def plate_energy(sites, w):
    """Integrate the squared second derivatives of the radial part over the plane."""
    rho = np.r_[np.linspace(1e-4, 3, 4000), np.geomspace(3, 1e4, 3000)[1:]]
    angle = (np.arange(360) + 0.5) * np.pi / 180
    X = sites.mean(axis=0)[0] + rho[:, None] * np.cos(angle)
    Y = sites.mean(axis=0)[1] + rho[:, None] * np.sin(angle)
    xx = xy = yy = 0
    for weight, (u, v) in zip(w, sites):
        r2 = (X - u) ** 2 + (Y - v) ** 2
        xx = xx + weight * (np.log(r2) + 1 + 2 * (X - u) ** 2 / r2)
        yy = yy + weight * (np.log(r2) + 1 + 2 * (Y - v) ** 2 / r2)
        xy = xy + weight * 2 * (X - u) * (Y - v) / r2
    ring = (xx**2 + 2 * xy**2 + yy**2).mean(axis=1) * 2 * np.pi * rho
    return trapezoid(ring, rho)


def check_thin_plate_spline_interpolation():
    plate = repo("thin_plate_spline_interpolation", "thin_plate_spline_interpolation").thin_plate_spline_interpolation
    corners = np.array([[0.0, 0], [1, 0], [0, 1], [1, 1]])
    z = np.array([1.0, 0, 0, 1])
    P = np.column_stack((np.ones(4), corners))
    K = np.log(2) * np.fliplr(np.eye(4))
    system = np.block([[K, P], [P.T, np.zeros((3, 3))]])
    solution = np.linalg.solve(system, np.r_[z, 0, 0, 0])
    w = np.array([1, -1, -1, 1]) / (2 * np.log(2))
    close(w[0], 0.721348, 6)
    assert_allclose(solution, np.r_[w, 0.5, 0, 0], atol=1e-12)
    for point, value in (((0.5, 0.5), 0.5), ((0.25, 0.25), 0.665939), ((2, 2), 1.195)):
        close(plate(*corners.T, z, point), value, 3 if point == (2, 2) else 6)
        close(tps(corners, z, [point])[0], value, 3 if point == (2, 2) else 6)
    saddle = lambda x, y: 1 - x - y + 2 * x * y
    assert_allclose(saddle(*corners.T), z)
    assert_allclose([saddle(0.25, 0.25), saddle(2, 2)], [0.625, 5])
    close(8 * np.pi * w @ K @ w, 36.26, 2)
    assert_allclose(plate_energy(corners, w), 8 * np.pi * w @ K @ w, rtol=1e-3)
    assert_allclose(np.linalg.solve(system, [0, 1, 1, 2, 0, 0, 0]), [0, 0, 0, 0, 0, 1, 1], atol=1e-12)

    grid = np.linspace(0, 1, 61)
    q = np.array([(u, v) for v in grid for u in grid])
    truth = hills(*q.T)
    rms = lambda e: np.sqrt(np.mean(e**2))
    errors = {}
    for n, r, m, digits in ((25, 0.118, 0.667, 3), (100, 0.026, 0.210, 3), (400, 0.0030, 0.067, 4)):
        p = scattered_sites(n)
        errors[n] = tps(p, hills(*p.T), q) - truth
        close(rms(errors[n]), r, digits)
        close(np.max(np.abs(errors[n])), m, 3)
        assert np.all(np.abs(q[np.argmax(np.abs(errors[n]))] - 0.5) > 0.4)  # in a corner
    close([rms(errors[25]) / rms(errors[100]), rms(errors[100]) / rms(errors[400])], [4.6, 8.6], 1)
    along = np.linspace(0, 10, 8)
    across = 1e-12 * np.array([1, -1, 1, 1, -1, -1, 1, -1])
    refused(lambda: plate(along, along / 2 + across, along, (2, 7)), "collinear")
    p = scattered_sites(50)
    for k, r in ((1, 0.050), (1000, 0.175)):
        close(rms(tps(p * [k, 1], hills(*p.T), q * [k, 1]) - truth), r, 3)
    p = scattered_sites(100)
    noisy = hills(*p.T) + np.random.default_rng(0).normal(0, 0.15, 100)
    close(rms(tps(p, noisy, q) - truth), 0.154, 3)
    close(rms(tps(p, noisy, q, 0.1) - truth), 0.066, 3)
    close(rms(tps(p, noisy, p, 0.1) - noisy), 0.125, 3)


def check_least_squares():
    solve = repo("least_squares", "least_squares").least_squares
    x, y = np.arange(4.0), np.array([1.0, 2, 2, 4])
    X = np.column_stack((np.ones(4), x))
    assert_allclose(X.T @ X, [[4, 6], [6, 14]])
    assert_allclose(X.T @ y, [9, 18])
    beta = solve(X, y)
    r = y - X @ beta
    assert_allclose(beta, [0.9, 0.9])
    assert_allclose(X @ beta, [0.9, 1.8, 2.7, 3.6])
    assert_allclose(r, [0.1, 0.2, -0.7, 0.4], atol=1e-12)
    assert_allclose(X.T @ r, 0, atol=1e-12)
    assert_allclose([r @ r, np.sum((y - 1.7 - 0.35 * x) ** 2)], [0.70, 2.21], atol=5e-3)
    close(np.sqrt(r @ r / 2 * np.linalg.inv(X.T @ X)[1, 1]), 0.26, 2)
    assert_allclose(np.linalg.inv(X.T @ X)[1, 1], 4 / 20)

    X3, y3 = X[:3], np.array([1.0, 3, 2])
    fit = X3 @ solve(X3, y3)
    assert_allclose(solve(X3, y3), [1.5, 0.5])
    assert_allclose([fit, y3 - fit], [[1.5, 2, 2.5], [-0.5, 1, -0.5]], atol=1e-12)

    Q = np.column_stack((np.full(4, 0.5), (x - 1.5) / np.sqrt(5)))
    R = np.array([[2, 3], [0, np.sqrt(5)]])
    assert_allclose(Q @ R, X, atol=1e-12)
    assert_allclose(Q.T @ y, [4.5, 4.5 / np.sqrt(5)])

    t = np.linspace(0, 1, 50)
    kappa = [np.linalg.cond(np.vander(t, d + 1, increasing=True)) for d in range(1, 14)]
    growth = (kappa[-1] / kappa[0]) ** (1 / 12)
    assert 5 < growth < 6.5
    V = np.vander(t, 11, increasing=True)
    Qv, Rv = np.linalg.qr(V)
    normal = np.linalg.solve(V.T @ V, V.T @ V.sum(axis=1)) - 1
    qr = np.linalg.solve(Rv, Qv.T @ V.sum(axis=1)) - 1
    assert 1e-3 < np.abs(normal).max() < 5e-2 and 1e-10 < np.abs(qr).max() < 1e-8

    typo = np.array([1.0, 2, 2, 14])
    assert_allclose(solve(X, typo), [-1.1, 3.9])
    assert_allclose(solve(X, y + [0, 10, 0, 0])[1] - 0.9, -1)
    root = np.sqrt([1, 1, 1, 0.01])
    close(solve(root[:, None] * X, root * typo), [1.09, 0.61], 2)

    x, y = outlier_data()
    X = np.column_stack((np.ones(10), x))
    close(solve(X[:-1], y[:-1])[1], 0.46, 2)
    close(solve(X, y)[1], 0.94, 2)
    close(huber_fit(X, y)[1], 0.50, 2)

    A = np.array([[1, 1], [1, 1 + 1e-8], [1, 1 - 1e-8]])
    y = A @ [1.0, 2]
    assert_allclose(A.T @ A, np.full((2, 2), 3.0), rtol=1e-15)
    assert_allclose(np.linalg.lstsq(A, y, rcond=None)[0], [1, 2], atol=1e-6)
    assert_allclose(np.linalg.pinv(A.T @ A) @ (A.T @ y), [1.5, 1.5], atol=1e-6)
    refused(lambda: solve(A, y), "QR or SVD")
    close(np.linalg.cond(A) / 1e8, 2.4, 1)


def check_interpolation():
    s = interpolants(np.array([0.0, 1, 2]), np.array([1.0, 3, 2]))
    for name, value in (("linear", 2.5), ("spline", 2.7813), ("gaussian", 2.8599), ("polynomial", 2.8750)):
        close(s[name](1.5), value, 4)
    close([s["polynomial"](2.5), s["gaussian"](2.5)], [0.375, 1.065], 3)
    assert abs(s["polynomial"](1.5) - s["gaussian"](1.5)) < 0.02

    q, x = np.linspace(-1, 1, 4001), np.linspace(-1, 1, 21)
    for f, quoted in (
        (wavy, dict(linear=2.8e-2, spline=9.6e-3, gaussian=3.4e-2, polynomial=1e-12)),
        (runge, dict(linear=4.2e-2, spline=3.2e-3, gaussian=1.5e-3, polynomial=60)),
    ):
        for name, s in interpolants(x, f(x)).items():
            error = np.max(np.abs(s(q) - f(q)))
            if quoted[name] < 1e-10:  # pure rounding error, differs between runs
                assert 1e-13 < error < 5e-12
            else:
                near(error, quoted[name], 0.02)

    x = np.linspace(-1, 1, 11)
    change = {k: np.abs(s(q)) for k, s in interpolants(x, np.where(np.arange(11) == 5, 0.1, 0)).items()}
    far = np.abs(q) > 0.4
    assert np.all(change["linear"][np.abs(q) >= 0.2 + 1e-9] < 1e-12)
    close([change["spline"][far].max(), change["gaussian"][far].max()], [0.004, 0.009], 3)
    close(change["polynomial"].max(), 0.61, 2)
    assert abs(q[np.argmax(change["polynomial"])]) > 0.9


def check_regression():
    for degree, train, cv, new in [(1, 0.450, 0.473, 0.515), (3, 0.211, 0.239, 0.257),
                                   (5, 0.204, 0.255, 0.258), (12, 0.188, None, 5.851)]:
        errors = polynomial_errors(degree)
        close([errors[0], errors[2]], [train, new], 3)
        close(errors[1], cv or 10.9, 3 if cv else 1)
    assert np.argmin([polynomial_errors(d)[1] for d in range(14)]) == 3

    x, y, x_new, y_new = noisy_sample()
    close(x.min(), 0.081, 3)
    close(np.polynomial.Polynomial.fit(x, y, 12)(0.0), -50, 0)
    cubic = np.polynomial.Polynomial.fit(x, y, 3)
    close(cubic(1.5), 18.6, 1)
    fitted = repo("polynomial_regression", "polynomial_regression").polynomial_regression(x, y, 3)
    assert_allclose(fitted, cubic.convert().coef, rtol=1e-8)
    years = np.arange(2000, 2021)
    fit = repo("polynomial_regression", "polynomial_regression").polynomial_regression
    refused(lambda: fit(years, years, 3), "scale x")

    close(NOISE**2 * 4 / 30, 0.0083, 4)
    close(bias_variance(3)[1], 0.0082, 4)
    close([bias_variance(1)[0], bias_variance(3)[0]], [0.22, 0.0056], 2)
    close(bias_variance(3)[0], 0.0056, 4)
    assert bias_variance(5)[0] < 1e-4

    for lam, train, new in ((0, 0.188, 5.851), (0.3, 0.198, 0.263), (10, None, 0.521)):
        model = ridge_polynomial(x, y, 12, lam)
        close(rmse(model(x_new), y_new), new, 3)
        if train:
            close(rmse(model(x), y), train, 3)

    x = np.arange(11.0)
    line = np.polynomial.Polynomial.fit(x, x**2, 1).convert()
    assert_allclose(line.coef, [-15, 10])
    r = x**2 - line(x)
    assert_allclose(r, [15, 6, -1, -6, -9, -10, -9, -6, -1, 6, 15], atol=1e-10)
    metrics = repo("regression_methods_comparison", "regression_methods_comparison").compute_metrics
    close(metrics(x**2, line(x))["r_squared"], 0.93, 2)


# --- end of checks ---
if __name__ == "__main__":
    for name, check in list(globals().items()):
        if name.startswith("check_"):
            check()
            print(f"{name[6:]}: ok")
