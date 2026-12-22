# Constrained Optimization

Real decisions come with limits: a budget, a maximum stress, probabilities that must add up to one. A constrained problem has the form

$$
\min_x f(x)\quad\text{subject to}\quad g_i(x)\le0,\quad h_j(x)=0 .
$$

At its solution the gradient of $f$ is usually not zero, because a constraint is standing in the way. The conditions that replace $\nabla f=0$ are derived in [Lagrange multipliers and KKT conditions](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/lagrange_multipliers_and_kkt.md). This note is about computing the solution. There are two broad strategies. One converts the problem into a sequence of unconstrained ones, by charging a price for breaking or approaching the constraints. The other attacks the optimality conditions directly as a system of equations.

## One problem, solved exactly first

We will use the same small problem for the first strategy:

```math
\min\;x^2+2y^2\quad\text{subject to}\quad x+y=3 .
```

With a multiplier $\nu$, the conditions are $2x+\nu=0$, $4y+\nu=0$ and $x+y=3$. The first two give $x=2y$, so $x=2$, $y=1$, $\nu=-4$, and the minimum value is $6$. Every number below can be compared with this.

## Penalties: make violations expensive

Drop the constraint, and add a charge for violating it:

$$
P_\mu(x,y)=x^2+2y^2+\frac\mu2(x+y-3)^2 .
$$

The larger $\mu$, the more it hurts to be off the line. This is an unconstrained problem that [any local method](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/local_optimization.md) can handle, and here we can even solve it by hand. Let $r=x+y-3$ be the violation. Setting the gradient to zero gives $2x=-\mu r$ and $4y=-\mu r$, so again $x=2y$ and $r=3y-3$. Then $4y=-\mu(3y-3)$, and

$$
y=\frac{3\mu}{4+3\mu},\qquad x=2y .
$$

| $\mu$ | $x$ | $y$ | violation $r$ | $\mu r$ | condition number |
| --: | --: | --: | --: | --: | --: |
| $1$ | $0.8571$ | $0.4286$ | $-1.7143$ | $-1.7143$ | $2.1$ |
| $10$ | $1.7647$ | $0.8824$ | $-0.3529$ | $-3.5294$ | $7.8$ |
| $100$ | $1.9737$ | $0.9868$ | $-0.0395$ | $-3.9474$ | $67.8$ |
| $1000$ | $1.9973$ | $0.9987$ | $-0.0040$ | $-3.9947$ | $667.8$ |

Two things stand out. The violation shrinks like $1/\mu$ but never vanishes: at the minimum of $P_\mu$, the pull of the objective must be balanced by a penalty force, and there is no force without some violation. And the product $\mu r$ converges to the multiplier, $-4$. That follows by comparing $\nabla f+\mu r\nabla h=0$ with $\nabla f+\nu\nabla h=0$. The penalty term finds out by itself how hard the constraint has to push.

![Penalty solutions approach from outside the feasible set and barrier solutions from inside](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/constrained_penalty_and_barrier.svg)

The orange path shows the penalty solutions. They start near the unconstrained minimum at the origin and approach the line from the forbidden side.

The last column shows the cost. The Hessian of $P_\mu$ is $\mathrm{diag}(2,4)$ plus $\mu$ times a matrix that acts only across the line. Its condition number grows in proportion to $\mu$, so more accurate penalty problems are also harder ones: a steep, narrow valley, exactly the shape gradient descent dislikes. For this reason one solves a sequence with increasing $\mu$, starting each from the previous answer.

## Augmented Lagrangian: learn the multiplier

If $\mu r$ estimates the multiplier, why not use the estimate? Add a multiplier term to the penalty function,

```math
f(x)+\nu\,h(x)+\frac\mu2h(x)^2,
```

minimize it for the current $\nu$, and then update $\nu\leftarrow\nu+\mu\thinspace h(x)$. Once $\nu$ is right, the multiplier term supplies the entire force and no violation is needed. In our example the minimizer is $y=(3\mu-\nu)/(4+3\mu)$, $x=2y$. With $\mu=10$ kept fixed:

| update | $x$ | $y$ | violation | new $\nu$ |
| --: | --: | --: | --: | --: |
| $1$ | $1.764706$ | $0.882353$ | $-0.352941$ | $-3.529412$ |
| $2$ | $1.972318$ | $0.986159$ | $-0.041522$ | $-3.944637$ |
| $3$ | $1.996743$ | $0.998372$ | $-0.004885$ | $-3.993487$ |
| $4$ | $1.999617$ | $0.999808$ | $-0.000575$ | $-3.999234$ |

Each update reduces the error by the factor $4/(4+3\mu)=0.118$. Four easy problems with condition number $7.8$ beat the penalty method at $\mu=1000$.

![Pure penalty trades accuracy for conditioning while the augmented Lagrangian does not](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/constrained_penalty_accuracy.svg)

On the left, accuracy and conditioning are tied together: every digit gained in the solution is paid for with a digit in the condition number. On the right, the augmented Lagrangian gains nearly one digit per update without touching $\mu$.

## Barriers: never touch the wall

For an inequality there is a third idea. Change the constraint to $x+y\ge3$, which has the same solution. Stay strictly inside, and add a term that grows without limit at the boundary:

$$
B_t(x,y)=x^2+2y^2-t\ln(x+y-3),\qquad t>0 .
$$

With $s=x+y-3$ for the slack, stationarity reads $2x=4y=t/s$, so once more $x=2y$ and $s=3y-3$. This leads to $12y^2-12y=t$, and hence

$$
y=\tfrac12+\tfrac12\sqrt{1+t/3} .
$$

For $t=3$ this gives $(2.414,1.207)$, for $t=0.1$ it gives $(2.0165,1.0083)$, and as $t\to0$ the solution tends to $(2,1)$. This is the aqua path in the figure, approaching from the allowed side. Again a multiplier appears: $t/s$ takes the values $4.83$ and $4.03$, on its way to $\lambda=4$.

Interior-point methods follow this *central path*. They reduce $t$ steadily and take only a Newton step or two for each value. They need a strictly feasible interior, so the idea does not apply to equality constraints, which are handled separately. Penalties work for both kinds, but their iterates are infeasible, which is unacceptable if $f$ is undefined outside the constraints.

## Newton on the optimality conditions

The second strategy does not go through a sequence of modified problems. For equality constraints, the conditions

```math
F(x,\nu)=\begin{bmatrix}\nabla f(x)+J(x)^\top\nu\\h(x)\end{bmatrix}=0
```

are as many equations as unknowns, where the rows of $J$ are the constraint gradients. Newton's method linearizes $F$ and solves for a step $(p,\Delta\nu)$:

```math
\begin{bmatrix}\nabla^2_{xx}\mathcal L&J^\top\\J&0\end{bmatrix}\begin{bmatrix}p\\\Delta\nu\end{bmatrix}=-\begin{bmatrix}\nabla f+J^\top\nu\\h\end{bmatrix},\qquad\nabla^2_{xx}\mathcal L=\nabla^2f+\sum_j\nu_j\nabla^2h_j .
```

The upper row asks for balanced forces, and the lower row makes the step land on the linearized constraint. The upper left block must be the Hessian of the *Lagrangian*. Using $\nabla^2f$ alone ignores the curvature of the constraint, and the fast convergence is lost.

### A step by hand

Minimize $x+y$ on the circle $x^2+y^2=2$. The solution is $(-1,-1)$ with $\nu=\tfrac12$. Start at $(-1.5,-0.5)$, where $h=0.5$ and $J=(-3,-1)$. The routine first chooses the $\nu$ that makes $\Vert\nabla f+J^\top\nu\Vert$ smallest, which is $\nu=(3+1)/(9+1)=0.4$. The Lagrangian Hessian is $2\nu I=0.8I$, and the system is

```math
\begin{bmatrix}0.8&0&-3\\0&0.8&-1\\-3&-1&0\end{bmatrix}\begin{bmatrix}p_1\\p_2\\\Delta\nu\end{bmatrix}=\begin{bmatrix}0.2\\-0.6\\-0.5\end{bmatrix}.
```

Its solution is $p=(0.4,-0.7)$ and $\Delta\nu=0.04$. The iteration continues as follows:

| $k$ | $x_k$ | $y_k$ | $\nu_k$ | distance to $(-1,-1)$ |
| --: | --: | --: | --: | --: |
| $0$ | $-1.5$ | $-0.5$ | $0.4$ | $0.7071$ |
| $1$ | $-1.1$ | $-1.2$ | $0.44$ | $0.2236$ |
| $2$ | $-1.01655$ | $-1.00566$ | $0.48792$ | $0.0175$ |
| $3$ | $-0.99994$ | $-1.00021$ | $0.49983$ | $2.2\times10^{-4}$ |
| $4$ | $-1.00000$ | $-1.00000$ | $0.50000$ | $6.6\times10^{-8}$ |

The errors are roughly squared from step to step, as expected of Newton's method. Notice that $x_1$ is off the circle, with $h=0.65$, further than before. The step satisfies the *linearized* constraint only.

### It finds stationary points, not minima

The conditions $F=0$ hold at the maximum $(1,1)$ as well, and Newton does not care. Start at $(1.5,0.5)$ and the iteration converges to $(1,1)$ just as quickly, with $\nu=-\tfrac12$.

![Newton iterates near the circle, and the starting points that lead to the minimum or the maximum](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/constrained_newton_kkt.png)

On the right, every starting point is coloured by where it ends. The square splits almost evenly along the diagonal: half of the starts reach the maximum. The gray ones, near $x=-y$, fail to converge.

What separates the two ends is the curvature of the Lagrangian along the constraint. Its Hessian is $2\nu I$, so the curvature in the tangent direction is $+1$ at $(-1,-1)$ and $-1$ at $(1,1)$. The repository's routine makes this test before it returns, and for the second start it raises an error that names the point and the curvature. Passing the test makes the point a local minimum at best; to look for a better one, compare the objective from several starts. The reasoning behind the test is in the [KKT note](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/lagrange_multipliers_and_kkt.md).

## In code

`lagrange_multiplier_minimize` implements this Newton iteration with a safeguard: it halves the step until the residual $\Vert F\Vert$ decreases. Without the error handling, one step is:

```python
delta = np.linalg.solve(KKT, -residual)
dx, dlam = delta[:n], delta[n:]
alpha = 1.0
while True:
    x_new = x + alpha * dx
    lam_new = lam + alpha * dlam
    new_norm = np.linalg.norm(kkt_residual(x_new, lam_new))
    if new_norm <= (1.0 - 1e-4 * alpha) * norm:
        break
    alpha *= 0.5
```

You may supply the Hessian of the Lagrangian through `hess_lagrangian`; otherwise the code estimates it with central differences of the gradients. The function `grad_h` returns a $p\times n$ matrix, one row for each constraint. The safeguard can get stuck: $\Vert F\Vert$ may have a local minimum that is not zero, at a point where the matrix is singular, and then no shorter step helps. The routine recognizes this and raises an error with the point where it stalled. Try another start, as the notebook shows. The system is also singular if the constraint gradients are dependent, for example when a constraint is given twice, and nearly dependent gradients make it ill-conditioned.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/constrained_optimization/implementation/constrained_optimization.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/constrained_optimization/examples/example.ipynb)

## Choosing an approach

Look for structure first. If everything is linear, use [linear programming](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/linear_programming.md); if the objective is quadratic and the constraints linear, [quadratic programming](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/quadratic_programming.md). Both have dedicated solvers that are faster and more reliable than anything general. Sometimes a constraint can simply be eliminated: on $x+y=3$, substitute $y=3-x$.

For smooth equality constraints and a reasonable starting point, Newton on the KKT system is the fastest option. With nonlinear inequalities, use an established interior-point or sequential quadratic programming code. The quadratic penalty is what you can write in two minutes with an unconstrained solver at hand, and the augmented Lagrangian takes five and is much better.

Whatever the method, report feasibility along with the objective. A slightly infeasible point can have a *lower* value than the true optimum, as every orange point above does, so a surprisingly good result deserves a look at its constraint violation.
