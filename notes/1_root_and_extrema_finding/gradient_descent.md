# Gradient Descent

Imagine standing on a hillside in thick fog, wanting to reach the valley. You cannot see the valley, but you can feel the slope under your feet. So you step in the direction that goes down most steeply, feel again, and repeat.

Gradient descent does this for a function of any number of variables. It needs only the gradient, so a step stays cheap even with millions of unknowns, where storing a matrix of second derivatives would be hopeless. The direction is easy. The hard part, and the subject of most of this note, is how long the step should be.

## The direction

Let $f:\mathbb R^n\to\mathbb R$ be differentiable, with gradient $\nabla f(x)$, the vector of its partial derivatives. For a short step in the direction of a unit vector $d$, Taylor's theorem says that $f$ changes by about $\nabla f(x)^\top d$ per unit of length. The Cauchy-Schwarz inequality bounds this from below:

$$
\nabla f(x)^\top d\ge-\lVert\nabla f(x)\rVert,
$$

with equality exactly when $d$ points opposite to the gradient. No direction goes down faster than $-\nabla f(x)$, which leads to the update

```math
x_{k+1}=x_k-\alpha\,\nabla f(x_k).
```

The number $\alpha>0$ is the **step size**, or learning rate. The distance moved is $\alpha\lVert\nabla f(x_k)\rVert$, so steps become shorter by themselves as the ground levels out.

## Worked example in one dimension

Take $f(x)=x^2$ with $f'(x)=2x$, start at $x_0=5$ and choose $\alpha=0.1$:

$$
x_1=5-0.1\cdot10=4,\qquad x_2=4-0.1\cdot8=3.2,\qquad x_3=3.2-0.1\cdot6.4=2.56.
$$

Each value is $0.8$ times the previous one. That is no coincidence, since the update simplifies to

```math
x_{k+1}=x_k-2\alpha x_k=(1-2\alpha)\,x_k .
```

The entire behaviour is in the factor $1-2\alpha$. The iteration converges if it is smaller than one in size, that is for $0<\alpha<1$.

| $\alpha$ | factor | $x_1$ | $x_2$ | $x_3$ | $x_4$ | behaviour |
| --: | --: | --: | --: | --: | --: | :-- |
| $0.1$ | $0.8$ | $4$ | $3.2$ | $2.56$ | $2.048$ | slow, from one side |
| $0.45$ | $0.1$ | $0.5$ | $0.05$ | $0.005$ | $0.0005$ | fast |
| $0.9$ | $-0.8$ | $-4$ | $3.2$ | $-2.56$ | $2.048$ | overshoots each time |
| $1$ | $-1$ | $-5$ | $5$ | $-5$ | $5$ | swings forever |
| $1.05$ | $-1.1$ | $-5.5$ | $6.05$ | $-6.655$ | $7.3205$ | diverges |

![Iterates on the parabola for four step sizes: creeping, nearly direct, bouncing inward, and bouncing outward](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/gradient_step_sizes.svg)

Compare the first and third panels. They approach at the same speed, one creeping down a single side, the other leaping across the valley. In the fourth the leap is so long that it lands higher than it started. A step size that is slightly too large does not work slightly worse. It does not work.

## How long may a step be?

For a general function, assume the gradient does not change too abruptly: there is a constant $L$ with

```math
\lVert\nabla f(x)-\nabla f(y)\rVert\le L\,\lVert x-y\rVert .
```

If $f$ has second derivatives, $L$ is the largest curvature. So on a step $p$ the slope can grow by at most $L$ per unit of distance. Adding up this growth along the step shows that $f$ lies below a parabola of curvature $L$:

$$
f(x+p)\le f(x)+\nabla f(x)^\top p+\frac L2\lVert p\rVert^2 .
$$

Insert the step $p=-\alpha\nabla f(x)$ and collect terms:

$$
f(x_{k+1})\le f(x_k)-\alpha\Bigl(1-\frac{L\alpha}{2}\Bigr)\lVert\nabla f(x_k)\rVert^2 .
$$

The bracket is positive exactly when

$$
0<\alpha<\frac2L,
$$

and then every step reduces $f$ until the gradient is zero. The guaranteed decrease is largest at $\alpha=1/L$, the usual cautious choice. For $x^2$ the curvature is $L=2$, and the limit $2/L=1$ agrees with the table. If $f$ is also convex and has a minimizer, a fixed step $\alpha\le1/L$ converges to one.

The assumption matters. For $f(x)=x^4$ the curvature grows without bound, so no single $\alpha$ is safe for every start. From $x_0=5$ with $\alpha=0.1$ the first step goes to $5-0.1\cdot500=-45$, and the second to $36405$.

## Narrow valleys

In several dimensions there is more than one curvature, and a single $\alpha$ has to suit them all. The simplest example is

```math
f(x,y)=\tfrac12\bigl(x^2+10y^2\bigr),\qquad\nabla f=(x,\;10y).
```

Its curvature is $\mu=1$ along $x$ and $L=10$ along $y$. The two coordinates evolve independently, with factors $1-\alpha$ and $1-10\alpha$. The steep direction forces $\alpha<0.2$, and with such a step the shallow direction makes slow progress.

The best compromise makes the two factors equal in size, $1-\alpha\mu=-(1-\alpha L)$. This gives

$$
\alpha=\frac{2}{L+\mu},\qquad\text{factor}=\frac{L-\mu}{L+\mu}=\frac{\kappa-1}{\kappa+1},\qquad\kappa=\frac L\mu .
$$

The ratio $\kappa$ is the **condition number**, a measure of how elongated the valley is. In our example $\alpha=2/11$, and the factors are $\frac9{11}$ and $-\frac9{11}$. From $(10,1)$ the iterates are

| $k$ | $x$ | $y$ | $f$ |
| --: | --: | --: | --: |
| 0 | $10.0000$ | $1.0000$ | $55.0000$ |
| 1 | $8.1818$ | $-0.8182$ | $36.8182$ |
| 2 | $6.6942$ | $0.6694$ | $24.6469$ |
| 3 | $5.4771$ | $-0.5477$ | $16.4992$ |
| 4 | $4.4813$ | $0.4481$ | $11.0449$ |

The $y$ coordinate changes sign at every step.

![Paths in an elongated valley for three step sizes: a slow crawl, a zigzag, and an oscillation that grows out of the valley](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/gradient_zigzag.svg)

The top panel uses $\alpha=1/L$. The first step lands on the valley floor, and the rest is a slow walk along it. The middle panel uses the best fixed step, which zigzags but gets further. In the bottom panel $\alpha=0.205$ is just past the limit $2/L=0.2$. The path still approaches the solution in $x$, while the growing oscillation in $y$ ruins it.

Directions of steepest descent are perpendicular to the contour lines. In a round bowl that direction points at the minimum. In a long valley it points mostly at the opposite wall.

![Gradient norm against iterations for condition numbers 2, 10 and 100, with far slower decay for larger values](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/gradient_conditioning.svg)

For large $\kappa$ the factor is about $1-2/\kappa$, so the number of iterations grows in proportion to $\kappa$. The repository code, started at $(10,1)$ with its default tolerance, needs 83 steps for $\kappa=10$, 922 for $\kappa=100$ and 10362 for $\kappa=1000$, each time with the best fixed step. With $\alpha=1/L$ the counts are 153, 1604 and 16111.

A change of variables can remove the problem. With $v=\sqrt{10}\thinspace y$ the function becomes $\frac12(x^2+v^2)$, a round bowl with $\kappa=1$, which is solved in a single step. This is why data are standardized before a model is fitted by gradient descent, and it is the idea behind *preconditioning*.

## Where it stops

The method halts when the gradient is nearly zero. That happens at minima, but also at saddle points, and which one you reach depends on the start. Consider

$$
f(x,y)=\frac{x^2}{2}+\frac{y^4}{4}-\frac{y^2}{2},
$$

with minima at $(0,\pm1)$ and a saddle at the origin.

![Contour plot with one path ending at the saddle point and another, started slightly higher, turning off to a minimum](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/gradient_saddle.svg)

Starting exactly on the axis at $(1,0)$, the gradient has no $y$ component. The path runs into the saddle and stops there, 132 steps later, with the stopping test satisfied. Starting at $(1,0.05)$, it first heads for the saddle as well, then turns away and finds the minimum. In practice rounding or noise usually provides such a nudge, but the approach to a saddle can look like convergence for a long time. In the same way, a function with several valleys leads you to the bottom of the one you started in.

On a very flat floor a small gradient does not mean a small error either. For $x^4$ the gradient $4x^3$ is below $10^{-6}$ as soon as $\lvert x\rvert<0.0063$.

## In code

```python
for _ in range(max_iterations):
    grad = np.asarray(grad_f(x))
    if np.linalg.norm(grad) < tol:
        return x
    x = x - learning_rate * grad
    previous, value = value, f(x)
    rises = rises + 1 if value > previous else 0
    if rises == MAX_RISES or not (np.all(np.isfinite(x)) and np.isfinite(value)):
        raise ValueError("Gradient descent diverges. Use a smaller learning_rate.")
```

The update itself needs only the gradient. `gradient_descent` evaluates $f$ too, once per step, to notice when things go wrong. We proved that $f$ falls at every step if $\alpha<2/L$, so a long series of increases means that $\alpha$ is too large. A single increase may be an overshoot that is soon repaired, or noise in $f$. The code gives up after ten in a row, or as soon as a number overflows. For $x^2$ with $\alpha=1.05$ that happens after ten steps, and for the narrow valley with $\alpha=0.205$ after 17. The swinging case $\alpha=1$ is not caught this way, since $f$ stays the same; it ends with an error after `max_iterations`.

The tolerance is compared with the length of the gradient, so it depends on the units of $f$. For $x^2$ from $5$ with $\alpha=0.1$ and the default `tol=1e-6` it takes 73 steps, as the factor predicts: $\ln(10^{-7})/\ln0.8=72.2$.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/1_root_and_extrema_finding/gradient_descent/implementation/gradient_descent.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/1_root_and_extrema_finding/gradient_descent/examples/example.ipynb)

## When to use it

Gradient descent is the right tool when there are many variables, the gradient is cheap, and moderate accuracy is enough. Training statistical models is the standard case, usually with gradients estimated from random samples of the data.

To choose $\alpha$, start small and increase it while $f$ keeps falling, or let a [line search](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/line_search.md) pick the length of every step. When the problem is small or badly conditioned, [Newton and quasi-Newton methods](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/newton_and_quasi_newton.md) use curvature to straighten out the zigzag and need far fewer steps. In one variable without a derivative, use [golden ratio search](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/golden_ratio_search.md).
