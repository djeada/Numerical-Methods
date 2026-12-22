# Quadratic Programming

A quadratic program minimizes a quadratic function subject to linear constraints:

```math
\min_x\;q(x)=\tfrac12x^\top Qx+c^\top x\quad\text{subject to}\quad A_{\text{ub}}x\le b_{\text{ub}},\quad A_{\text{eq}}x=b_{\text{eq}} .
```

It is the simplest problem in which curvature and constraints meet, and it appears everywhere: least squares with bounds, portfolio selection, support vector machines, and as the inner step of solvers for general nonlinear problems. This note solves one small problem in two ways. An **active-set** method guesses which constraints hold with equality and corrects the guess. A **projected gradient** method ignores the constraints, steps downhill, and then moves back to the nearest allowed point. The second is what the repository implements.

We assume that $Q$ is symmetric and positive semidefinite, so the problem is [convex](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/convex_optimization.md) and any local solution is global.

## The easy cases

Without constraints, set the gradient $Qx+c$ to zero and solve $Qx=-c$.

With equality constraints only, use a [Lagrange multiplier](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/lagrange_multipliers_and_kkt.md) $\nu$ for each equation. Stationarity is $Qx+c+A^\top\nu=0$, and together with $Ax=b$ this is again a linear system:

```math
\begin{bmatrix}Q&A^\top\\A&0\end{bmatrix}\begin{bmatrix}x\\\nu\end{bmatrix}=\begin{bmatrix}-c\\b\end{bmatrix}.
```

It has a unique solution when the rows of $A$ are independent and $Q$ is positive definite along the directions the constraints leave free. So equality constraints cost one linear solve. The whole difficulty of quadratic programming lies in the inequalities, because we do not know in advance which of them matter.

## The example

```math
\min\;x_1^2+4x_2^2-8x_1-16x_2\quad\text{subject to}\quad x_1+x_2\le3,\quad x_1\ge0,\quad x_2\ge0 .
```

Here $Q=\mathrm{diag}(2,8)$ and $c=(-8,-16)$. Completing squares, $q=(x_1-4)^2+4(x_2-2)^2-32$, so the unconstrained minimum is at $(4,2)$, outside the triangle of allowed points.

![An active-set method and projected gradient on the same quadratic program](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/qp_two_methods.svg)

## Active set: guess, solve, correct

If we knew which inequalities are active, meaning satisfied with equality at the solution, we could treat them as equations, drop the rest and solve one linear system. An active-set method maintains such a guess, the *working set*, and improves it. The right panel follows the calculation, starting at $(0,0)$ with working set $\lbrace x_1=0,\ x_2=0\rbrace$.

**Step 1.** The point cannot move, so inspect the multipliers. The gradient is $(-8,-16)$. Writing the constraints as $-x_1\le0$ and $-x_2\le0$, stationarity requires $-8-\lambda_1=0$ and $-16-\lambda_2=0$, so $\lambda_1=-8$ and $\lambda_2=-16$. A negative multiplier says that leaving the constraint would lower the objective. Drop the worst, $x_2=0$.

**Step 2.** Minimize along $x_1=0$. Only $4x_2^2-16x_2$ remains, with minimum at $x_2=2$. The point $(0,2)$ is feasible, so go there. The gradient is now $(-8,0)$ and the remaining multiplier is still $-8$. Drop $x_1=0$ too.

**Step 3.** With an empty working set the target is the unconstrained minimum $(4,2)$. Moving from $(0,2)$ in direction $(4,0)$, the constraint $x_1+x_2\le3$ stops us after a fraction $\tfrac14$ of the step, at $(1,2)$. Add that constraint to the working set.

**Step 4.** Minimize subject to $x_1+x_2=3$. The equations are

$$
2x_1-8+\lambda=0,\qquad8x_2-16+\lambda=0,\qquad x_1+x_2=3 .
$$

Subtracting the first two gives $x_2=1+x_1/4$. Then $\tfrac54x_1=2$, so $x=(1.6,1.4)$ and $\lambda=8-3.2=4.8$. The point is feasible and the multiplier is positive. Nothing can be improved, and we are done, with $q=-24.8$.

The answer is exact, up to rounding, after a finite number of linear solves. In the worst case the number of working sets to visit grows exponentially, but in practice it is modest, and a good initial guess, for instance from a similar problem solved a moment ago, can reduce it to a few.

## Projected gradient: step, then project

The second method needs no bookkeeping. Take an ordinary gradient step and replace the result by the closest feasible point:

```math
x_{k+1}=\Pi_C\big(x_k-\alpha(Qx_k+c)\big),\qquad\Pi_C(y)=\underset{z\in C}{\mathrm{arg\,min}}\;\|z-y\| .
```

The repository uses $\alpha=1/\lambda_{\max}(Q)$, the reciprocal of the largest curvature. In our example $\alpha=\tfrac18$. Projecting onto the half-plane $x_1+x_2\le3$ just subtracts half of the excess from each coordinate. From $(0,0)$:

| $k$ | $x_k$ | trial point | excess over $3$ | distance to solution |
| --: | --- | --- | --: | --: |
| $0$ | $(0,\ 0)$ | $(1,\ 2)$ | $0$ | $2.1260$ |
| $1$ | $(1,\ 2)$ | $(1.75,\ 2)$ | $0.75$ | $0.8485$ |
| $2$ | $(1.375,\ 1.625)$ | $(2.0313,\ 2)$ | $1.0313$ | $0.3182$ |
| $3$ | $(1.5156,\ 1.4844)$ | $(2.1367,\ 2)$ | $1.1367$ | $0.1193$ |

In the left panel, the open circles are the trial points. Each lies off the wall, and its projection slides the iterate further along the wall toward the star.

### How fast it converges

From $k=1$ on, the iterates stay on the wall, so only movement along $d=(1,-1)/\sqrt2$ matters. The curvature in that direction is $d^\top Qd=(2+8)/2=5$. Gradient descent with step $\tfrac18$ therefore shrinks the error by $1-\tfrac58=0.375$ per iteration. The table agrees: $0.3182/0.8485=0.375$.

![Error of projected gradient against iteration, matching the predicted factor](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/qp_convergence.svg)

The convergence is steady but never finishes, in contrast to the active-set method. If the curvatures along the wall and across it were very different, it would also be slow.

### Why projecting does no harm

It is not obvious that $q$ still decreases after the correction. Let $g=Qx+c$, $z=\Pi_C(x-\alpha g)$ and $d=z-x$. Since $z$ is the nearest point of $C$ to $x-\alpha g$, the direction from $z$ to any feasible point makes an angle of at least $90^\circ$ with the direction from $z$ to $x-\alpha g$. Applied to the feasible point $x$:

```math
(x-\alpha g-z)^\top(x-z)\le0\quad\Longrightarrow\quad g^\top d\le-\frac{\|d\|^2}{\alpha}.
```

Because no curvature exceeds $L=\lambda_{\max}(Q)$,

```math
q(z)\le q(x)+g^\top d+\frac L2\|d\|^2\le q(x)-\left(\frac1\alpha-\frac L2\right)\|d\|^2 .
```

So $q$ decreases for any $\alpha<2/L$ unless $d=0$, and $d=0$ happens exactly at a solution. The proof relies on $z$ being the *nearest* feasible point. Just any feasible point will not do.

## Projecting onto several constraints

Projection onto one half-space $a^\top z\le b$ is a formula: subtract $\max(a^\top y-b,\thinspace0)\thinspace a/\Vert a\Vert^2$. Projection onto an intersection is harder. Repeating the single projections in turn finds *a* feasible point, usually not the nearest.

Take $C=\lbrace x_1+x_2\le1,\ x_2\le0\rbrace$ and $y=(0,3)$. The first projection gives $(-1,2)$, the second $(-1,0)$, which is feasible, so the process stops there. But the nearest feasible point is $(0,0)$, at distance $3$ rather than $\sqrt{10}\approx3.16$.

![Cyclic projections stop early, Dykstra's algorithm reaches the nearest point](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/qp_dykstra.svg)

**Dykstra's algorithm** repairs this with a small memory. For each constraint it remembers the correction that the constraint applied last time, and undoes it before projecting again. In the second sweep it adds $(1,1)$ back to $(-1,0)$ and gets $(0,1)$. That point needs no push from the first constraint, and the second one, after its own correction of $2$ is restored, sends it to $(0,0)$. The first constraint's push was only provisional; since the second constraint made it unnecessary, it is withdrawn.

Knowing when to stop takes care. The iterate can rest at a feasible but wrong point for several sweeps while the stored corrections are still changing. Projecting $(2,-6)$ onto $\lbrace-2x_1-2x_2\le1,\ 3x_1+x_2\le1,\ 2x_1-2x_2\le1\rbrace$ shows it: sweeps 2 to 5 all end at $(0.3,-0.2)$, and sweep 6 jumps to the correct answer $(0,-0.5)$. The implementation therefore stops only when the point *and* the corrections have settled.

## In code

```python
L = float(np.max(eigenvalues))
alpha = 1.0 / L
for iteration in range(max_iterations):
    x_new = x - alpha * (Q @ x + c)
    x_new = _project_feasible(x_new, A_ub, b_ub, A_eq, b_eq, tol)
    if np.linalg.norm(x_new - x) <= tol * size:
        return x_new
    x = x_new
```

This is condensed. The real code first scales every constraint row to length one, so that a violation is a distance, and skips the projection when there are no constraints. The tolerance is relative to the size of the points visited, so the units of $x$ do not matter. Bounds such as $x\ge0$ must be passed as rows of `A_ub`; unlike the repository's [linear programming](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/linear_programming.md) solver, this one does not assume them.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/convex_optimization/implementation/convex_optimization.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/convex_optimization/examples/example.ipynb)

## When there is no answer

A positive semidefinite $Q$ does not guarantee a minimum. With $Q=\mathrm{diag}(1,0)$ and $c=(0,-1)$ the objective $\tfrac12x_1^2-x_2$ falls forever as $x_2$ grows. The solver takes unit steps in that direction until it reaches its iteration limit and raises an error. If $Q$ has a negative eigenvalue the problem is not convex, and the code refuses it at once. (A $Q$ that is not symmetric is no obstacle: $x^\top Qx$ depends only on $\tfrac12(Q+Q^\top)$, and the code uses that.) If $Q$ is zero the problem is a linear program, with no curvature to set the step, and that is refused too.

With contradictory constraints there is no point to project onto. Take $x\le1$ and $x\ge3$: the sweeps go back and forth between the two walls while the stored corrections grow without end. After 5,000 sweeps the implementation gives up and raises an error with the violation that remains, here $2$. This is strong evidence, but not a proof. Two walls that meet at a very sharp angle can slow Dykstra's algorithm so much that a feasible problem is reported in the same way. Phase I of the [simplex method](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/linear_programming.md) settles the question exactly.

## Which method to use

For a small dense problem where accuracy matters, use an active-set solver. It gives exact answers, tells you which constraints bind, and restarts well when the data change slightly. For large sparse problems, interior-point methods are the usual choice. Projected gradient makes sense when the projection is cheap, as for simple bounds or a ball, and moderate accuracy is enough. With general linear constraints each projection is itself an iterative computation, so here it serves mainly to make the geometry visible.
