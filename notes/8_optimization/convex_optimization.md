# Convex Optimization

A local solver can only tell you that there is nothing better nearby. For most functions that is a weak statement. For a convex function it is the whole truth: nothing better nearby means nothing better anywhere. Convexity is therefore worth looking for before choosing an algorithm. This note explains what it means, why it gives that guarantee, and what it says about how fast gradient descent converges.

## Bowls and tangents

A set is **convex** if the straight segment between any two of its points stays inside it. Discs, boxes, half-planes and their intersections are convex; a ring is not.

A function is convex if the chord between any two points of its graph never dips below the graph. In symbols, for all $x,y$ and every $\theta\in[0,1]$,

$$
f\big((1-\theta)x+\theta y\big)\le(1-\theta)f(x)+\theta f(y).
$$

![A convex function lies below its chords and above its tangents](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/convex_chord_and_tangent.svg)

The left panel shows the definition: the gray bar is the gap between the two sides of the inequality. The right panel shows an equivalent property that is often more useful. Every tangent line lies entirely below the graph. We can derive it from the chord inequality. Rearrange so that a difference quotient appears:

$$
\frac{f(x+\theta(y-x))-f(x)}{\theta}\le f(y)-f(x).
$$

This holds for every $\theta\in(0,1]$. Let $\theta\to0$. The left side becomes the directional derivative $\nabla f(x)^\top(y-x)$, so

$$
f(y)\ge f(x)+\nabla f(x)^\top(y-x)\qquad\text{for all }x,y .
$$

This is remarkable. The gradient at one point, a purely local quantity, gives a lower bound on $f$ everywhere. In particular, if $\nabla f(x)=0$ then $f(y)\ge f(x)$ for all $y$: **a stationary point is a global minimum**.

For a function with second derivatives there is a third test: $f$ is convex on a convex open set exactly when its Hessian is positive semidefinite at every point. In one dimension that says $f''\ge0$, so the slope never decreases.

### A classical inequality for free

The function $-\ln t$ has second derivative $1/t^2>0$, so it is convex. Apply the chord inequality with $\theta=\tfrac12$ to positive numbers $a$ and $b$, and take exponentials:

$$
-\ln\frac{a+b}{2}\le-\frac{\ln a+\ln b}{2}\quad\Longrightarrow\quad\sqrt{ab}\le\frac{a+b}{2}.
$$

With $a=2$, $b=8$ this says $4\le5$. The inequality between geometric and arithmetic means is a statement about a chord.

## Constraints: the set must be convex too

Now minimize a convex $f$ over a convex set $C$. Suppose $x^\ast$ is a local minimum but some feasible $y$ is better, $f(y)<f(x^\ast)$. Walk from $x^\ast$ toward $y$. The segment stays in $C$ because $C$ is convex, and along it

```math
f\big((1-\theta)x^*+\theta y\big)\le(1-\theta)f(x^*)+\theta f(y)<f(x^*)
```

for every $\theta>0$, however small. So there are better points arbitrarily close to $x^\ast$, which contradicts local minimality. The proof uses both kinds of convexity, and both are needed.

![A convex set gives one constrained minimum, a set with a hole gives a false one](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/convex_sets_matter.svg)

On the right, the objective is the squared distance to $(0.2,0)$, a perfectly convex bowl, but the inside of an ellipse is forbidden. The red point $(-1,0)$ is a genuine local minimum with value $1.44$: all allowed neighbours are worse. The true minimum, $0.64$, is on the other side of the hole.

The left panel shows what optimality looks like for a convex set. The gradient is not zero at the solution. Instead, no feasible direction points downhill:

```math
\nabla f(x^*)^\top(y-x^*)\ge0\qquad\text{for all }y\in C .
```

Geometrically, $-\nabla f(x^\ast)$ points straight out of the set, and the whole set lies behind the dashed line. The tangent inequality shows that this condition is also sufficient. When the set is described by equations and inequalities, the condition turns into the [KKT conditions](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/lagrange_multipliers_and_kkt.md).

## How curved is the bowl?

Convexity alone does not say how quickly a method converges, because a bowl can be almost flat. Two constants describe its shape. The function is **$\mu$-strongly convex** if it curves at least as much as a parabola with second derivative $\mu>0$, and **$L$-smooth** if it curves at most as much as one with second derivative $L$. For twice differentiable $f$ this means that all Hessian eigenvalues lie in $[\mu,L]$. Then $f$ is trapped between two parabolas that touch it at $x$:

```math
\tfrac{\mu}{2}\|y-x\|^2\;\le\;f(y)-f(x)-\nabla f(x)^\top(y-x)\;\le\;\tfrac{L}{2}\|y-x\|^2 .
```

A strongly convex function has at most one minimizer, since at a minimizer the lower parabola already rises in every direction.

### The convergence rate of gradient descent

The two bounds give the speed of gradient descent in three short steps. Write $g=\nabla f(x)$ and take the step $x_+=x-g/L$.

**The step gains at least a certain amount.** Put $y=x_+$ in the upper bound:

```math
f(x_+)\le f(x)-\frac{\|g\|^2}{L}+\frac{L}{2}\frac{\|g\|^2}{L^2}=f(x)-\frac{\|g\|^2}{2L}.
```

**The gradient is large when the value is far from optimal.** Minimize both sides of the lower bound over $y$. The right side is smallest at $y=x-g/\mu$, which gives

```math
f^*\ge f(x)-\frac{\|g\|^2}{2\mu}\quad\Longrightarrow\quad\|g\|^2\ge2\mu\,\big(f(x)-f^*\big).
```

**Combine them.** Insert the second result in the first and subtract $f^\ast$:

```math
f(x_+)-f^*\le\left(1-\frac{\mu}{L}\right)\big(f(x)-f^*\big).
```

Everything depends on the **condition number** $\kappa=L/\mu$. Reducing the gap by a fixed factor takes a number of steps proportional to $\kappa$.

![A function trapped between parabolas, and slower convergence for larger condition numbers](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/convex_strong_and_smooth.svg)

The right panel tests the bound on quadratics with $\kappa=4$, $20$ and $100$. The dotted lines are the guarantees and the solid lines the actual gaps. The guarantee holds with room to spare: for a quadratic the slowest error component shrinks by $1-1/\kappa$ per step, so the gap, which is quadratic in the error, shrinks by the square of that.

## Worked example

Minimize $f(x,y)=x^2+4y^2+2x-8y$. The Hessian is $\mathrm{diag}(2,8)$, so $f$ is strongly convex with $\mu=2$, $L=8$ and $\kappa=4$. Setting the gradient $(2x+2,\ 8y-8)$ to zero gives $(-1,1)$, with $f^\ast=-5$. By convexity this is the global minimum, and no further check is needed.

Now run gradient descent with step $1/L=\tfrac18$ from $(3,3)$. The bound promises that the gap shrinks to at most $\tfrac34$ of itself per step:

| $k$ | $(x_k,y_k)$ | gap $f(x_k,y_k)-f^\ast$ | guaranteed gap |
| --: | --- | --: | --: |
| $0$ | $(3,\ 3)$ | $32$ | $32$ |
| $1$ | $(2,\ 1)$ | $9$ | $24$ |
| $2$ | $(1.25,\ 1)$ | $5.0625$ | $18$ |
| $3$ | $(0.6875,\ 1)$ | $2.8477$ | $13.5$ |

The step $1/8$ is exactly right for the steep $y$ direction, which is solved at once. The shallow $x$ direction then converges by the factor $1-\tfrac{2}{8}=0.75$ in distance, or $0.5625$ in the gap.

## Recognizing convexity

Proving convexity from the definition is rarely necessary. Most practical cases follow from a few facts:

- Linear functions, norms, $e^x$ and $-\ln x$ are convex. A quadratic $x^\top Qx$ is convex when $Q$ is positive semidefinite.
- Sums with nonnegative weights stay convex, and so does the pointwise maximum of convex functions.
- Replacing $x$ by $Ax+b$ preserves convexity. So $\Vert Ax-b\Vert^2$, the least squares objective, is convex for every $A$.

The repository offers a numerical test, `is_convex_function`, which draws pairs from the points you supply and checks the chord inequality:

```python
i, j = rng.choice(k, size=2, replace=False)
x, y = domain_points[i], domain_points[j]
theta = rng.uniform(0, 1)
lhs = f(theta * x + (1 - theta) * y)
rhs = theta * fx + (1 - theta) * fy  # fx = f(x), fy = f(y)
if lhs > rhs + tol * max(abs(fx), abs(fy)):
    return False
```

Treat `False` as a proof, since one violated chord settles the matter (apart from rounding), and `True` as an absence of evidence. The function $1-10^{-11}x^2$ is concave, yet on $[-5,5]$ it passes, because its violations are at most $2.5\times10^{-10}$ and the default tolerance, needed to forgive rounding, is $10^{-9}$ of the function values. A dent that no sampled chord happens to see will pass as well.

## What convexity does not promise

A convex function need not have a minimum. On the whole line $e^x$ approaches zero without reaching it, and $x$ is unbounded below. A continuous strongly convex function on all of $\mathbb R^n$ always has one, and so does any continuous function on a nonempty, closed and bounded set.

Nor does convexity make a problem easy numerically. With $\kappa=10^6$, gradient descent is hopelessly slow although no false minimum exists. That is a matter of scaling, and calls for rescaled variables or a method that uses curvature, such as [Newton or BFGS](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/newton_and_quasi_newton.md).

The repository's convex solver handles one important family, quadratic objectives with linear constraints; see [quadratic programming](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/quadratic_programming.md).

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/convex_optimization/implementation/convex_optimization.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/convex_optimization/examples/example.ipynb)

For a full treatment, see Boyd and Vandenberghe, [Convex Optimization](https://web.stanford.edu/~boyd/cvxbook/), which is freely available.
