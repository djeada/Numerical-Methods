# Newton's Method

Solving a straight-line equation is easy. Solving a curved one is not. Newton's method, also called Newton-Raphson, replaces the curve by its tangent line at the current guess, solves that easy equation, and uses the answer as the next guess. Close to a root a smooth curve is almost its own tangent, so the guesses improve astonishingly fast: once the method is on track, the number of correct digits roughly doubles with every step.

The price is that you need the derivative, and a starting point that is good enough. This note derives the update, explains the doubling, and then looks at what happens when the start is not good enough.

## From a tangent to a formula

Let $x_n$ be the current guess for a root of $f$. The tangent line there is

$$
T(x)=f(x_n)+f'(x_n)(x-x_n).
$$

It has the same height and slope as $f$ at $x_n$, so it is the best straight stand-in for $f$ nearby. Set $T(x)=0$ and call the solution $x_{n+1}$:

$$
x_{n+1}=x_n-\frac{f(x_n)}{f'(x_n)}.
$$

The formula reads naturally. The value $f(x_n)$ says how high we are above zero, the slope says how quickly height is lost per unit of $x$, and their quotient is the distance to walk.

## Worked example: the square root of 2

The positive root of $f(x)=x^2-2$ is $\sqrt2$, and $f'(x)=2x$. Start at $x_0=1$.

$$
x_1=1-\frac{1-2}{2}=1.5,\qquad
x_2=1.5-\frac{2.25-2}{3}=1.416667,\qquad
x_3=1.416667-\frac{0.006944}{2.833333}=1.414216.
$$

![Two Newton steps for x squared minus 2; in the second, zoomed panel the curve and its tangent nearly coincide](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/newton_tangents.svg)

The left panel shows the first step. The curve bends away from its tangent, so the step overshoots the root a little. The right panel is a close-up of the second step. At this scale the curve is nearly straight, the tangent is an excellent substitute, and the miss is barely visible. This is the reason for the acceleration: each step brings us to a place where the straight-line model is better than before.

| $n$ | $x_n$ | error $e_n=x_n-\sqrt2$ | $e_n/e_{n-1}^2$ |
| --: | :-- | --: | --: |
| 0 | $\underline{1}.000000000000$ | $-4.1\times10^{-1}$ | |
| 1 | $\underline{1}.500000000000$ | $8.6\times10^{-2}$ | $0.5000$ |
| 2 | $\underline{1.41}6666666667$ | $2.5\times10^{-3}$ | $0.3333$ |
| 3 | $\underline{1.41421}5686275$ | $2.1\times10^{-6}$ | $0.3529$ |
| 4 | $\underline{1.41421356237}5$ | $1.6\times10^{-12}$ | $0.3535$ |

The correct digits are underlined: one, one, three, six, twelve. A fifth step gives $\sqrt2$ to the last bit of double precision. The final column hints at the law behind this. The error is not proportional to the previous error but to its *square*, with a factor settling near $0.354$.

## Why the error is squared

Let $r$ be the root and $e_n=x_n-r$ the error. Expand $f$ around $x_n$ and evaluate the expansion at $r$, where we know the value is zero. Taylor's theorem gives a point $\xi_n$ between $r$ and $x_n$ with

$$
0=f(r)=f(x_n)-f'(x_n)e_n+\frac{f''(\xi_n)}{2}e_n^2.
$$

Divide by $f'(x_n)$ and move the first two terms to the other side:

```math
e_n-\frac{f(x_n)}{f'(x_n)}=\frac{f''(\xi_n)}{2f'(x_n)}\,e_n^2.
```

The left side is $x_n-r-f(x_n)/f'(x_n)$, which is precisely $x_{n+1}-r$. So

```math
e_{n+1}=\frac{f''(\xi_n)}{2f'(x_n)}\,e_n^2.
```

This is **quadratic convergence**. If the factor is near $1$, an error of $10^{-3}$ becomes $10^{-6}$ and then $10^{-12}$. Close to the root the factor approaches $f''(r)/(2f'(r))$. For $x^2-2$ that is $2/(4\sqrt2)=0.3536$, the number the table was heading for.

The derivation also lists what can go wrong. It needs a continuous second derivative, a slope $f'(r)\neq0$, and an $e_n$ small enough that the factor times $\lvert e_n\rvert$ is below one. If that product is larger than one, squaring makes things worse. The next two sections break these conditions one at a time.

## When the slope vanishes at the root

If $f'(r)=0$, the root is a multiple root. Suppose $f(x)\approx A(x-r)^m$ near $r$, with $m\ge2$. Then $f/f'\approx e_n/m$, and the update becomes

$$
e_{n+1}\approx e_n-\frac{e_n}{m}=\Bigl(1-\frac1m\Bigr)e_n.
$$

The error now shrinks only by a constant factor, which is $\frac12$ for a double root. Take $f(x)=x(x-1)^2$ and start at $x_0=2$, a distance of $1$ from the double root. The errors run $1,\ 0.6,\ 0.347,\ 0.194,\ 0.104,\ 0.054,\dots$, no faster than bisection.

![Error curves: a slow straight line for a double root, and two steeply falling curves for the corrected step and for a simple root](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/newton_convergence.svg)

The red line is this slow case. The formula for $e_{n+1}$ also suggests the cure. If the multiplicity $m$ is known, take a step $m$ times as long, so that the factor $1-m/m$ is zero. With the doubled step the errors become $1,\ 0.2,\ 0.0154,\ 0.00012,\ 6.7\times10^{-9}$, the green curve, and quadratic convergence is back. In practice $m$ is rarely known, and unexpectedly slow Newton iterations are themselves a sign of a multiple root.

## When the start is too far away

![Left: tangents trap the iteration between 0 and 1. Right: iterates for arctan jump from side to side with growing distance](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/newton_failures.svg)

**A cycle.** For $f(x)=x^3-2x+2$ start at $x_0=0$. There $f=2$ and $f'=-2$, so $x_1=1$. At $1$ we find $f=1$ and $f'=1$, so $x_2=0$. The method shuttles between $0$ and $1$ forever, while the only real root sits at $-1.7693$. This is not a freak of one unlucky number. Starting at $0.1$ gives $1.0142,\ 0.0797,\ 1.0091,\ 0.0522,\dots$ and the iteration is drawn into the same cycle.

**Divergence.** The function $\arctan x$ is smooth and increasing, with a single root at $0$, and could hardly look more harmless. But it flattens out, and a flat tangent sends the next guess far away. From $x_0=1.35$ the method converges. From $x_0=1.45$ it produces $-1.55,\ 1.85,\ -2.89,\ 8.68,\ -102.4,\dots$. The dividing line is $\lvert x_0\rvert=1.3917$, where one step leads exactly to $-x_0$.

With several roots, the question is not only whether the method converges but where. The next figure takes starting points from the complex plane, runs Newton's method from each, and colours the point by the root it reaches. The roots are the white dots.

![Coloured regions of the complex plane showing which root each starting point reaches, with fractal borders and red regions of failure](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/newton_basins.png)

Close to a root the colour is solid: that is the region where the convergence proof applies. The borders between the regions are another matter. They are fractals, and near them a tiny change in the start selects a different root. The red patches in the right panel are starting points that never reach a root, because they fall into the cycle we just met.

The usual remedies are to start from a few steps of [bisection](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/bisection_method.md), to reject any step that leaves a known bracket, or to shorten a step that fails to reduce $\lvert f\rvert$.

## Systems of equations

The tangent idea carries over to several unknowns. Let $F(x)=0$ be $n$ equations in $n$ unknowns and let $J(x)$ be the Jacobian, the matrix of partial derivatives $\partial F_i/\partial x_j$. The linear model is $F(x_k+p)\approx F(x_k)+J(x_k)p$. Setting it to zero gives a linear system for the step $p$:

```math
J(x_k)\,p=-F(x_k),\qquad x_{k+1}=x_k+p.
```

As an example, intersect the circle $x^2+y^2=5$ with the line $x-y=1$, starting at $(1.5,0.5)$. There $F=(-2.5,\thinspace0)$, and the first step solves

```math
\begin{bmatrix}3&1\\1&-1\end{bmatrix}
\begin{bmatrix}p_x\\p_y\end{bmatrix}
=\begin{bmatrix}2.5\\0\end{bmatrix}.
```

The second row says $p_x=p_y$, and the first then gives $4p_x=2.5$, so both are $0.625$. The iterates are $(2.125,1.125)$, $(2.004808,1.004808)$, $(2.000008,1.000008)$, closing in on $(2,1)$. The errors $0.125,\ 0.0048,\ 0.0000077$ show the same squaring as in one dimension.

Solve the linear system; do not form $J^{-1}$. The [systems of equations chapter](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/systems_of_equations.md) explains why, and what a nearly singular matrix does to the answer.

## In code

```python
fx = f(x)
if fx == 0:
    return x
dfx = df(x)
with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
    step = fx / dfx if dfx != 0.0 else np.inf
if not np.isfinite(step):
    raise ValueError(f"Derivative is zero at iteration {iteration}, x = {x}.")
x_new = x - step
if np.abs(x_new - x) < tol + 4 * EPS * np.abs(x_new):
    return x_new
x = x_new
```

`newton_raphson` rejects a derivative only if it is exactly zero or so small that the step overflows. A fixed threshold would be wrong, because a function such as $10^{-20}(x-2)$ has a tiny slope and a perfectly good root. If $f(x)$ is exactly zero the code returns $x$ without looking at the slope, so a start at the multiple root of $x^3$ is no problem. An iterate that leaves the domain of $f$, as in $\ln x=0$ from $x_0=3$, raises an error too.

The loop stops when the *step* is shorter than `tol`, or down to a few units of rounding: near $x=10^{10}$ neighbouring floating-point numbers are $2\times10^{-6}$ apart, and no smaller step exists. In the quadratic regime this is a conservative test: the last step measures the error of the old point $x_n$, and the point that is returned is far better. Near a multiple root the step is only a fraction of the remaining error, and the comfort is gone. The residual is not checked, so evaluate $f$ at the result if it matters. A cycle or a slow crawl ends in a `ValueError` after `max_iterations`.

`newton_raphson_system` does the same for vectors with `np.linalg.solve`, and raises an error if the Jacobian is singular.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/1_root_and_extrema_finding/newton_raphson/implementation/newton_raphson.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/1_root_and_extrema_finding/newton_raphson/examples/example.ipynb)

## When to use it

Use Newton's method when the derivative is available at reasonable cost and you have a good starting point, or when a system has to be solved, where bracketing is not possible at all. It is at its best when the same kind of equation is solved again and again with slowly changing data, because the previous solution is an ideal start.

If the derivative is unavailable, the [secant method](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/secant_method.md) gives most of the speed without it. If you have a bracket and no confidence in the starting point, begin with bisection. And if you apply Newton's method to $f'(x)=0$ in order to minimize $f$, check the result: the method is equally happy to find a maximum or a saddle.
