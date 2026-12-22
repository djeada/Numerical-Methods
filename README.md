# Numerical Methods

Most equations have no neat solution, so a computer has to approximate one. This repository explains how, in notes you can follow with a pencil and Python code short enough to read in full.

Every picture below was drawn by that code.

<table>
<tr>
<td width="33%" valign="top"><a href="notes/1_root_and_extrema_finding/newtons_method.md"><img src="assets/readme/newton_basins.png" alt="Starting points in the complex plane colored by the cube root of one that Newton's method reaches"></a><br>Each starting point is colored by the root Newton's method finds from there. Near the borders, a tiny nudge changes the answer.</td>
<td width="33%" valign="top"><a href="notes/7_ordinary_differential_equations/ordinary_differential_equations.md"><img src="assets/readme/orbits.png" alt="Euler's method spirals outward while Runge-Kutta stays on the circle"></a><br>A spring without friction should trace a circle forever. By time 20, Euler's method has it swinging 2.7 times as far as it should.</td>
<td width="33%" valign="top"><a href="notes/6_regression/interpolation.md"><img src="assets/readme/runge.png" alt="A degree-10 polynomial oscillates wildly between points that a cubic spline joins smoothly"></a><br>Both curves pass through every point. The polynomial misses the true function by up to 1.9 in between, the spline by 0.02.</td>
</tr>
<tr>
<td valign="top"><a href="notes/8_optimization/local_optimization.md"><img src="assets/readme/rosenbrock.png" alt="Paths of gradient descent and BFGS along a curved valley"></a><br>BFGS reaches the star in 34 steps. Gradient descent, with a fixed step of 0.001, needs 32,076.</td>
<td valign="top"><a href="notes/3_differentiation/differentiation.md"><img src="assets/readme/differences.png" alt="Error of two difference formulas falling and then rising as the step shrinks"></a><br>A smaller step gives a better derivative, until rounding error takes over and the answer gets worse again.</td>
<td valign="top"><a href="notes/9_cryptography/elliptic_curves.md"><img src="assets/readme/elliptic.png" alt="Scattered points of an elliptic curve modulo 97, symmetric about a horizontal line"></a><br>A smooth curve, taken modulo 97, becomes 99 scattered points. The mirror symmetry survives, and so does the arithmetic behind key exchange.</td>
</tr>
</table>

## How it is organized

Each method comes in three parts:

- **The note** builds the idea from a picture, derives the formula, works an example by hand and shows where the method breaks.
- **The code** is a plain NumPy implementation with tests.
- **The notebook** runs experiments with that code and checks it against an exact answer or SciPy.

You need calculus and a little linear algebra. If you are not sure where to begin, read [the forward difference](notes/3_differentiation/forward_difference.md). It is short, and it introduces the question behind everything else here: how wrong is the answer, and why?

## Contents

### Roots and minima

Start with [the comparison of root finders](notes/1_root_and_extrema_finding/root_finding.md).

| Method | The idea | |
| --- | --- | --- |
| **Bisection** | Halve an interval that must contain the root | [note](notes/1_root_and_extrema_finding/bisection_method.md)&nbsp;·&nbsp;[code](src/1_root_and_extrema_finding/bisection_search/implementation/bisection_search.py)&nbsp;·&nbsp;[notebook](src/1_root_and_extrema_finding/bisection_search/examples/example.ipynb) |
| **Newton's method** | Follow the tangent line to zero | [note](notes/1_root_and_extrema_finding/newtons_method.md)&nbsp;·&nbsp;[code](src/1_root_and_extrema_finding/newton_raphson/implementation/newton_raphson.py)&nbsp;·&nbsp;[notebook](src/1_root_and_extrema_finding/newton_raphson/examples/example.ipynb) |
| **Secant method** | Newton without the derivative | [note](notes/1_root_and_extrema_finding/secant_method.md)&nbsp;·&nbsp;[code](src/1_root_and_extrema_finding/secant_method/implementation/secant_method.py)&nbsp;·&nbsp;[notebook](src/1_root_and_extrema_finding/secant_method/examples/example.ipynb) |
| **Relaxation** | Repeat x = g(x) until it settles | [note](notes/1_root_and_extrema_finding/relaxation_method.md)&nbsp;·&nbsp;[code](src/1_root_and_extrema_finding/relaxation_method/implementation/relaxation_method.py)&nbsp;·&nbsp;[notebook](src/1_root_and_extrema_finding/relaxation_method/examples/example.ipynb) |
| **Golden ratio search** | Shrink a bracket around a minimum, one evaluation at a time | [note](notes/1_root_and_extrema_finding/golden_ratio_search.md)&nbsp;·&nbsp;[code](src/1_root_and_extrema_finding/golden_ratio_search/implementation/golden_ratio_search.py)&nbsp;·&nbsp;[notebook](src/1_root_and_extrema_finding/golden_ratio_search/examples/example.ipynb) |
| **Gradient descent** | Walk downhill, and choose the stride with care | [note](notes/1_root_and_extrema_finding/gradient_descent.md)&nbsp;·&nbsp;[code](src/1_root_and_extrema_finding/gradient_descent/implementation/gradient_descent.py)&nbsp;·&nbsp;[notebook](src/1_root_and_extrema_finding/gradient_descent/examples/example.ipynb) |

### Linear systems

Start with [what a system looks like and when it can be solved](notes/2_systems_of_equations/systems_of_equations.md).

| Method | The idea | |
| --- | --- | --- |
| **Gaussian elimination** | Clear the unknowns one column at a time | [note](notes/2_systems_of_equations/gaussian_elimination.md)&nbsp;·&nbsp;[code](src/2_systems_of_equations/gaussian_elimination/implementation/gaussian_elimination.py)&nbsp;·&nbsp;[notebook](src/2_systems_of_equations/gaussian_elimination/examples/example.ipynb) |
| **LU decomposition** | Factor once, then solve for many right-hand sides | [note](notes/2_systems_of_equations/lu_decomposition.md)&nbsp;·&nbsp;[code](src/2_systems_of_equations/lu_decomposition/implementation/lu_decomposition.py)&nbsp;·&nbsp;[notebook](src/2_systems_of_equations/lu_decomposition/examples/example.ipynb) |
| **Matrix inverse** | How to compute it, and why you rarely should | [note](notes/2_systems_of_equations/inverse_matrix.md)&nbsp;·&nbsp;[code](src/2_systems_of_equations/matrix_inverse/implementation/inverse_matrix.py)&nbsp;·&nbsp;[notebook](src/2_systems_of_equations/matrix_inverse/examples/example.ipynb) |
| **Jacobi** | Solve every equation using the previous guess | [note](notes/2_systems_of_equations/jacobi_method.md)&nbsp;·&nbsp;[code](src/2_systems_of_equations/jacobi_method/implementation/jacobi_method.py)&nbsp;·&nbsp;[notebook](src/2_systems_of_equations/jacobi_method/examples/example.ipynb) |
| **Gauss-Seidel** | The same, but use new values immediately | [note](notes/2_systems_of_equations/gauss_seidel.md)&nbsp;·&nbsp;[code](src/2_systems_of_equations/gauss_seidel/implementation/gauss_seidel.py)&nbsp;·&nbsp;[notebook](src/2_systems_of_equations/gauss_seidel/examples/example.ipynb) |

### Derivatives

Start with [the comparison of difference formulas](notes/3_differentiation/differentiation.md).

| Method | The idea | |
| --- | --- | --- |
| **Taylor series** | Rebuild a function from its derivatives at one point | [note](notes/3_differentiation/taylor_series.md)&nbsp;·&nbsp;[code](src/3_derivatives/taylor_series/implementation/taylor_series.py)&nbsp;·&nbsp;[notebook](src/3_derivatives/taylor_series/examples/example.ipynb) |
| **Forward difference** | The slope to a point just ahead | [note](notes/3_differentiation/forward_difference.md)&nbsp;·&nbsp;[code](src/3_derivatives/forward_difference/implementation/forward_difference.py)&nbsp;·&nbsp;[notebook](src/3_derivatives/forward_difference/examples/example.ipynb) |
| **Backward difference** | The slope from a point just behind | [note](notes/3_differentiation/backward_difference.md)&nbsp;·&nbsp;[code](src/3_derivatives/backward_difference/implementation/backward_difference.py)&nbsp;·&nbsp;[notebook](src/3_derivatives/backward_difference/examples/example.ipynb) |
| **Central difference** | Look both ways and the largest error cancels | [note](notes/3_differentiation/central_difference.md)&nbsp;·&nbsp;[code](src/3_derivatives/central_difference/implementation/central_difference.py)&nbsp;·&nbsp;[notebook](src/3_derivatives/central_difference/examples/example.ipynb) |

### Integrals

Start with [one integral solved by every rule](notes/4_integration/integration_introduction.md).

| Method | The idea | |
| --- | --- | --- |
| **Midpoint rule** | Rectangles, measured at the center | [note](notes/4_integration/midpoint_rule.md)&nbsp;·&nbsp;[code](src/4_integration/midpoint_rule/implementation/midpoint_rule.py)&nbsp;·&nbsp;[notebook](src/4_integration/midpoint_rule/examples/example.ipynb) |
| **Trapezoidal rule** | Join the samples with straight lines | [note](notes/4_integration/trapezoidal_rule.md)&nbsp;·&nbsp;[code](src/4_integration/trapezoid_rule/implementation/trapezoid_rule.py)&nbsp;·&nbsp;[notebook](src/4_integration/trapezoid_rule/examples/example.ipynb) |
| **Simpson's rule** | Join them with parabolas | [note](notes/4_integration/simpsons_rule.md)&nbsp;·&nbsp;[code](src/4_integration/simpson/implementation/simpson_rule.py)&nbsp;·&nbsp;[notebook](src/4_integration/simpson/examples/example.ipynb) |
| **Monte Carlo** | Average random samples; it pays off in many dimensions | [note](notes/4_integration/monte_carlo.md)&nbsp;·&nbsp;[code](src/4_integration/monte_carlo_integral/implementation/monte_carlo_integral.py)&nbsp;·&nbsp;[notebook](src/4_integration/monte_carlo_integral/examples/example.ipynb) |

### Matrices

Start with [the map of eigenvalue methods](notes/5_matrices/matrix_methods.md).

| Method | The idea | |
| --- | --- | --- |
| **Eigenvalues and eigenvectors** | The directions a matrix only stretches | [note](notes/5_matrices/eigenvalues_and_eigenvectors.md)&nbsp;·&nbsp;[code](src/5_matrices/eigenvalues_and_eigenvectors/implementation/eigenvalues_and_eigenvectors.py)&nbsp;·&nbsp;[notebook](src/5_matrices/eigenvalues_and_eigenvectors/examples/example.ipynb) |
| **Power method** | Multiply repeatedly until the largest one dominates | [note](notes/5_matrices/power_method.md)&nbsp;·&nbsp;[code](src/5_matrices/power_method/implementation/power_method.py)&nbsp;·&nbsp;[notebook](src/5_matrices/power_method/examples/example.ipynb) |
| **Inverse power method** | The same trick aimed at the smallest one | [note](notes/5_matrices/power_method.md)&nbsp;·&nbsp;[code](src/5_matrices/inverse_power_method/implementation/inverse_power_method.py)&nbsp;·&nbsp;[notebook](src/5_matrices/inverse_power_method/examples/example.ipynb) |
| **QR method** | All the eigenvalues at once | [note](notes/5_matrices/qr_method.md)&nbsp;·&nbsp;[code](src/5_matrices/qr_method/implementation/qr_method.py)&nbsp;·&nbsp;[notebook](src/5_matrices/qr_method/examples/example.ipynb) |
| **Eigenvalue decomposition** | Turn matrix powers into powers of numbers | [note](notes/5_matrices/eigen_value_decomposition.md)&nbsp;·&nbsp;[code](src/5_matrices/eigen_value_decomposition/implementation/eigen_value_decomposition.py)&nbsp;·&nbsp;[notebook](src/5_matrices/eigen_value_decomposition/examples/example.ipynb) |
| **Singular value decomposition** | Rotate, stretch, rotate: it works for any matrix | [note](notes/5_matrices/singular_value_decomposition.md)&nbsp;·&nbsp;[code](src/5_matrices/singular_value_decomposition/implementation/singular_value_decomposition.py)&nbsp;·&nbsp;[notebook](src/5_matrices/singular_value_decomposition/examples/example.ipynb) |

### Interpolation and regression

Start with [passing through the points](notes/6_regression/interpolation.md); for noisy data, see [fitting a trend](notes/6_regression/regression.md).

| Method | The idea | |
| --- | --- | --- |
| **Linear interpolation** | Connect the dots | [note](notes/6_regression/linear_interpolation.md)&nbsp;·&nbsp;[code](src/6_regression/linear_interpolation/implementation/linear_interpolation.py)&nbsp;·&nbsp;[notebook](src/6_regression/linear_interpolation/examples/example.ipynb) |
| **Lagrange polynomial** | One polynomial through every point | [note](notes/6_regression/lagrange_polynomial_interpolation.md)&nbsp;·&nbsp;[code](src/6_regression/lagrange_polynomial/implementation/lagrange_polynomial.py)&nbsp;·&nbsp;[notebook](src/6_regression/lagrange_polynomial/examples/example.ipynb) |
| **Newton polynomial** | The same polynomial, built so that points can be added | [note](notes/6_regression/newton_polynomial.md)&nbsp;·&nbsp;[code](src/6_regression/newton_polynomial/implementation/newton_polynomial.py)&nbsp;·&nbsp;[notebook](src/6_regression/newton_polynomial/examples/example.ipynb) |
| **Cubic spline** | Many short cubics joined smoothly | [note](notes/6_regression/cubic_spline_interpolation.md)&nbsp;·&nbsp;[code](src/6_regression/cubic_spline/implementation/cubic_spline.py)&nbsp;·&nbsp;[notebook](src/6_regression/cubic_spline/examples/example.ipynb) |
| **Gaussian interpolation** | A sum of bumps, one per data point | [note](notes/6_regression/gaussian_interpolation.md)&nbsp;·&nbsp;[code](src/6_regression/gaussian_interpolation/implementation)&nbsp;·&nbsp;[notebook](src/6_regression/gaussian_interpolation/examples/example.ipynb) |
| **Thin plate spline** | The least-bent surface through scattered points | [note](notes/6_regression/thin_plate_spline_interpolation.md)&nbsp;·&nbsp;[code](src/6_regression/thin_plate_spline_interpolation/implementation/thin_plate_spline_interpolation.py)&nbsp;·&nbsp;[notebook](src/6_regression/thin_plate_spline_interpolation/examples/example.ipynb) |
| **Least squares** | The best fit when no exact one exists | [note](notes/6_regression/least_squares.md)&nbsp;·&nbsp;[code](src/6_regression/least_squares/implementation/least_squares.py)&nbsp;·&nbsp;[notebook](src/6_regression/least_squares/examples/example.ipynb) |
| **Polynomial regression** | Fit a curve without chasing the noise | [note](notes/6_regression/regression.md)&nbsp;·&nbsp;[code](src/6_regression/polynomial_regression/implementation/polynomial_regression.py)&nbsp;·&nbsp;[notebook](src/6_regression/polynomial_regression/examples/example.ipynb) |
| **Comparing regressions** | Judge models on data they have not seen | [note](notes/6_regression/regression.md)&nbsp;·&nbsp;[code](src/6_regression/regression_methods_comparison/implementation/regression_methods_comparison.py)&nbsp;·&nbsp;[notebook](src/6_regression/regression_methods_comparison/examples/example.ipynb) |

### Differential equations

Start with [what a solver does and how it goes wrong](notes/7_ordinary_differential_equations/ordinary_differential_equations.md).

| Method | The idea | |
| --- | --- | --- |
| **Euler's method** | Follow the current slope for one step | [note](notes/7_ordinary_differential_equations/eulers_method.md)&nbsp;·&nbsp;[code](src/7_ordinary_differential_equations/euler/implementation/euler.py)&nbsp;·&nbsp;[notebook](src/7_ordinary_differential_equations/euler/examples/example.ipynb) |
| **Heun's method** | Average the slopes at both ends of the step | [note](notes/7_ordinary_differential_equations/heuns_method.md)&nbsp;·&nbsp;[code](src/7_ordinary_differential_equations/heun/implementation/heun.py)&nbsp;·&nbsp;[notebook](src/7_ordinary_differential_equations/heun/examples/example.ipynb) |
| **Runge-Kutta 4** | Four slopes per step, for far smaller errors | [note](notes/7_ordinary_differential_equations/runge_kutta.md)&nbsp;·&nbsp;[code](src/7_ordinary_differential_equations/runge_kutta/implementation/runge_kutta.py)&nbsp;·&nbsp;[notebook](src/7_ordinary_differential_equations/runge_kutta/examples/example.ipynb) |
| **Picard's method** | Integrate a guess to get a better guess | [note](notes/7_ordinary_differential_equations/picards_method.md)&nbsp;·&nbsp;[code](src/7_ordinary_differential_equations/picard/implementation/picard.py)&nbsp;·&nbsp;[notebook](src/7_ordinary_differential_equations/picard/examples/example.ipynb) |
| **Partial differential equations** | Heat, waves and steady states on a grid | [note](notes/7_ordinary_differential_equations/partial_differential_equations.md)&nbsp;·&nbsp;[code](src/7_ordinary_differential_equations/partial_differential_equations/implementation/partial_differential_equations.py)&nbsp;·&nbsp;[notebook](src/7_ordinary_differential_equations/partial_differential_equations/examples/example.ipynb) |

### Optimization

Start with [the kinds of problem and which method fits](notes/8_optimization/optimization.md).

| Method | The idea | |
| --- | --- | --- |
| **Local optimization** | Gradient descent, Newton and BFGS on the same valley | [note](notes/8_optimization/local_optimization.md)&nbsp;·&nbsp;[code](src/8_optimization/local_optimization/implementation/local_optimization.py)&nbsp;·&nbsp;[notebook](src/8_optimization/local_optimization/examples/example.ipynb) |
| **Convex optimization** | Problems where every local minimum is global | [note](notes/8_optimization/convex_optimization.md)&nbsp;·&nbsp;[code](src/8_optimization/convex_optimization/implementation/convex_optimization.py)&nbsp;·&nbsp;[notebook](src/8_optimization/convex_optimization/examples/example.ipynb) |
| **Constrained optimization** | The best point you are allowed to reach | [note](notes/8_optimization/constrained_optimization.md)&nbsp;·&nbsp;[code](src/8_optimization/constrained_optimization/implementation/constrained_optimization.py)&nbsp;·&nbsp;[notebook](src/8_optimization/constrained_optimization/examples/example.ipynb) |
| **Global optimization** | Searching among many local minima | [note](notes/8_optimization/global_optimization.md)&nbsp;·&nbsp;[code](src/8_optimization/global_optimization/implementation/global_optimization.py)&nbsp;·&nbsp;[notebook](src/8_optimization/global_optimization/examples/example.ipynb) |

Notes that go deeper: [line search](notes/8_optimization/line_search.md), [Newton and quasi-Newton methods](notes/8_optimization/newton_and_quasi_newton.md), [Lagrange multipliers and KKT](notes/8_optimization/lagrange_multipliers_and_kkt.md), [linear programming](notes/8_optimization/linear_programming.md), [quadratic programming](notes/8_optimization/quadratic_programming.md), [simulated annealing](notes/8_optimization/simulated_annealing.md) and [genetic algorithms](notes/8_optimization/genetic_algorithms.md).

### Cryptography

The same tools in modular arithmetic. These are for learning, not for protecting real data.

| Method | The idea | |
| --- | --- | --- |
| **Checksums** | Catch damaged data, and see what slips through | [note](notes/9_cryptography/checksum.md)&nbsp;·&nbsp;[code](src/9_cryptography/checksum/implementation/checksum.py)&nbsp;·&nbsp;[notebook](src/9_cryptography/checksum/examples/example.ipynb) |
| **Elliptic curves** | Agree on a secret in public by adding points | [note](notes/9_cryptography/elliptic_curves.md)&nbsp;·&nbsp;[code](src/9_cryptography/elliptic_curves/implementation/elliptic_curves.py)&nbsp;·&nbsp;[notebook](src/9_cryptography/elliptic_curves/examples/example.ipynb) |
| **Lagrange evaluation** | Split a secret so that any few holders can restore it | [note](notes/9_cryptography/lagrange_evaluation.md)&nbsp;·&nbsp;[code](src/9_cryptography/lagrange_evaluation/implementation/lagrange_evaluation.py)&nbsp;·&nbsp;[notebook](src/9_cryptography/lagrange_evaluation/examples/example.ipynb) |

## Running the code

You need Python 3.10 or newer.

```bash
git clone https://github.com/djeada/Numerical-Methods.git
cd Numerical-Methods
python -m venv env
source env/bin/activate
pip install -r requirements.txt notebook
jupyter notebook
```

Then open any `example.ipynb` under `src/`. To call a method from your own script, start in its folder:

```bash
cd src/1_root_and_extrema_finding/newton_raphson
```

```python
from implementation.newton_raphson import newton_raphson

newton_raphson(lambda x: x**2 - 2, lambda x: 2 * x, x0=1.0)  # 1.4142135623730951
```

The implementations favor clarity over speed. For real work, use NumPy and SciPy; the notebooks show how the results compare.

## Checking it

```bash
cd src && python -m pytest                                      # test the implementations
python notes/3_differentiation/resources/verify_examples.py     # recompute the numbers in a chapter's notes
python tools/check_docs.py                                      # check links, figures and notebook output
```

Run the last two from the repository root. Each chapter has its own `verify_examples.py`, and the script behind each generated figure sits in the same `resources` folder.

If you find a mistake or an explanation that does not land, please [open an issue](https://github.com/djeada/Numerical-Methods/issues). Pull requests are welcome too. If you change an implementation, add a test; if you change a number in a note, update its check.

## Further reading

- Burden, Richard L.; Faires, J. Douglas, [*Numerical Analysis, 9th Edition*](https://amzn.to/4jcJ6Ku)
- Epperson, James F., [*An Introduction to Numerical Methods and Analysis*](https://amzn.to/4hZUdWl)
- Press, William H.; Teukolsky, Saul A.; Vetterling, William T.; Flannery, Brian P., [*Numerical Recipes: The Art of Scientific Computing, 3rd Edition*](https://amzn.to/4liZQ4w)
- Heath, Michael T., [*Scientific Computing: An Introductory Survey*](https://amzn.to/41YDYE5)
- Giordano, Nicholas J.; Nakanishi, Hisao, [*Computational Physics*](https://amzn.to/4cmFQtN)
- Chapra, Steven C., [*Applied Numerical Methods with MATLAB for Engineers and Scientists*](https://amzn.to/42h0Z49)
- LeVeque, Randall J., [*Finite Difference Methods for Ordinary and Partial Differential Equations*](https://amzn.to/3RyCpqm)

Free online:

- [MIT OpenCourseWare: Linear Algebra](https://ocw.mit.edu/courses/mathematics/18-06-linear-algebra-spring-2010/)
- [Wikiversity: Cubic Spline Interpolation](https://en.wikiversity.org/wiki/Cubic_Spline_Interpolation)
- [Statnotes: Statistical Concepts by Dr. Garson](https://faculty.chass.ncsu.edu/garson/PA765/statnote.htm)
- [Numerical Methods Lectures, SDSU](https://jmahaffy.sdsu.edu/courses/s18/math541/Lectures.html)
- [Numerical Analysis: U of A Engineering Courses](https://engcourses-uofa.ca/books/numericalanalysis)
- [Numerical Methods by John Foster, UT Austin](https://johnfoster.pge.utexas.edu/numerical-methods-book)
- [Numerical Methods Course Material, NYU](https://math.nyu.edu/~stadler/num1/material/)
- [Fundamentals of Numerical Computation by Tobin A. Driscoll and Richard J. Braun](https://fncbook.com/)

## License

[MIT](LICENSE)
