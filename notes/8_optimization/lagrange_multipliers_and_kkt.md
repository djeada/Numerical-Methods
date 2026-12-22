# Lagrange Multipliers and KKT Conditions

Without constraints, a smooth function is flat at its minimum. With constraints this is no longer true: the best allowed point may sit on the boundary, where the function would happily keep falling if only we were allowed to continue. So what replaces $\nabla f=0$? The answer is a balance. At a constrained optimum, the pull of the objective is cancelled exactly by the push of the constraints. The sizes of those pushes are the multipliers, and they turn out to be useful in their own right: they say how much each constraint costs.

## One equality constraint

Find the smallest and largest values of $f(x,y)=x+2y$ on the circle $x^2+y^2=5$. Write the constraint as $h(x,y)=x^2+y^2-5=0$.

Imagine walking along the circle. As long as the path crosses level lines of $f$, the value changes, and we can improve it by walking one way or the other. We can only be at an extreme point where the path runs momentarily *along* a level line.

![On the circle, the gradients of objective and constraint are parallel only at the extremes](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/lagrange_tangency.svg)

Let us turn this into an equation. If $r(t)$ is a path along the constraint, then $h(r(t))=0$ for all $t$. Differentiate:

$$
\nabla h^\top r'(t)=0 .
$$

So every direction of travel $d=r'(t)$ is perpendicular to $\nabla h$. At an extreme point $f(r(t))$ has zero derivative, so $\nabla f^\top d=0$ as well. In the plane, two vectors perpendicular to the same $d$ are parallel. Hence there is a number $\nu$ with

```math
\nabla f(x^*)+\nu\,\nabla h(x^*)=0 .
```

In higher dimensions the same argument applies to all tangent directions at once: $\nabla f$ is perpendicular to the whole tangent space and must be a combination of the constraint gradients, with one multiplier for each constraint. The argument needs $\nabla h\ne0$, and with several constraints, linearly independent gradients. We return to this below.

It is convenient to collect everything in the **Lagrangian** $\mathcal L(x,\nu)=f(x)+\nu h(x)$. Its derivative in $x$ gives the balance equation and its derivative in $\nu$ gives the constraint.

### Solving the example

The gradients are $(1,2)$ and $(2x,2y)$. The balance equations are $1+2\nu x=0$ and $2+2\nu y=0$, so

$$
x=-\frac1{2\nu},\qquad y=-\frac1\nu .
$$

Substitute into the circle: $\frac{1}{4\nu^2}+\frac1{\nu^2}=\frac{5}{4\nu^2}=5$, so $\nu=\pm\tfrac12$. The two solutions are

- $\nu=\tfrac12$: the point $(-1,-2)$ with $f=-5$, the minimum;
- $\nu=-\tfrac12$: the point $(1,2)$ with $f=5$, the maximum.

The equations find both and do not say which is which. In the figure, the black arrows are $\nabla f$ and the blue ones point along $\nabla h$. They are parallel at both extremes. At the orange point they are not, and the right panel shows that $f$ is still sloping there.

To tell a minimum from a maximum, look at the curvature of the *Lagrangian* along the tangent directions. Here $\nabla^2_{xx}\mathcal L=2\nu I$, which is positive for $\nu=\tfrac12$, so $(-1,-2)$ is a minimum. The curvature of $f$ alone would have told us nothing, since $f$ is linear and has none. The bending of the constraint is what matters, and only the Lagrangian sees it.

## The multiplier is a price

How does the minimum change if the constraint is relaxed? Replace $5$ by $c$. By scaling, the minimum of $x+2y$ on $x^2+y^2=c$ is $V(c)=-\sqrt{5c}$. Its derivative at $c=5$ is $-\tfrac12\sqrt{5/5}=-\tfrac12=-\nu$.

This is no coincidence. Let $x(c)$ be the solution of the problem with constraint $h_0(x)=c$. Then, using the balance equation $\nabla f=-\nu\nabla h_0$,

```math
\frac{dV}{dc}=\nabla f^\top x'(c)=-\nu\,\nabla h_0^\top x'(c)=-\nu,
```

where the last step differentiates $h_0(x(c))=c$. So a multiplier predicts the effect of a small change in the constraint without solving again. For $c=5.1$ it predicts $-5-0.05=-5.05$; the exact value is $-\sqrt{25.5}=-5.0498$. In economics this is called the *shadow price*. Its sign depends on how the constraint is written, so derive it rather than memorize it.

## Inequalities

An inequality $g(x)\le0$ is either **active** at the solution, $g(x^\ast)=0$, or **inactive**, $g(x^\ast)<0$. If it is inactive there is room on all sides, the constraint has no influence, and its multiplier must be zero. If it is active it behaves like an equality with one difference: a wall can push but not pull. For $f$ to stop falling at the wall, $-\nabla f$ must press *against* it, in the direction $\nabla g$ in which $g$ increases. So the multiplier $\lambda$ in $\nabla f+\lambda\nabla g=0$ cannot be negative.

These observations are the **Karush-Kuhn-Tucker (KKT) conditions** for minimizing $f$ subject to $g_i(x)\le0$ and $h_j(x)=0$:

```math
\begin{aligned}
&\nabla f(x)+\sum_i\lambda_i\nabla g_i(x)+\sum_j\nu_j\nabla h_j(x)=0 &&\text{(the forces balance)}\\
&g_i(x)\le0,\quad h_j(x)=0 &&\text{(the point is allowed)}\\
&\lambda_i\ge0 &&\text{(walls only push)}\\
&\lambda_i\,g_i(x)=0 &&\text{(only walls we touch can push)}
\end{aligned}
```

The last line, *complementary slackness*, says that for each $i$ at least one of $\lambda_i$ and $g_i$ is zero.

## A problem solved by cases

```math
\min\;(x-3)^2+(y-2)^2\quad\text{subject to}\quad x+y\le3,\qquad x\le1.5 .
```

The balance equations are

$$
2(x-3)+\lambda_1+\lambda_2=0,\qquad2(y-2)+\lambda_1=0 .
$$

We do not know which constraints are active, but complementary slackness leaves only four possibilities. Try each:

| case | assumed active | point | multipliers | verdict |
| --- | --- | --- | --- | --- |
| A | none | $(3,2)$ | $0,\ 0$ | $x+y=5$, not allowed |
| B | $x+y=3$ | $(2,1)$ | $2,\ 0$ | $x=2>1.5$, not allowed |
| C | $x=1.5$ | $(1.5,2)$ | $0,\ 3$ | $x+y=3.5$, not allowed |
| D | both | $(1.5,1.5)$ | $1,\ 2$ | all conditions hold |

In case D the point follows from the two constraints alone. The second equation then gives $\lambda_1=2(2-1.5)=1$, and the first gives $\lambda_2=3-1=2$. The minimum value is $2.25+0.25=2.5$.

![The four candidate points and the balance of forces at the optimum](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/kkt_cases.svg)

At the optimum the orange arrow $-\nabla f=(3,1)$ is balanced by the two aqua wall directions: $1\cdot(1,1)+2\cdot(1,0)=(3,1)$. Any feasible direction moves against at least one of them.

The sign condition has not been needed yet, because the wrong cases failed on feasibility. Loosen the second constraint to $x\le2.5$ and it becomes decisive. Case D is now the point $(2.5,0.5)$ with $\lambda_1=3$ and $\lambda_2=1-3=-2$. The point is allowed and the forces balance, but the second wall would have to *pull*. So we should move away from it, and case B, with $(2,1)$ and $\lambda=(2,0)$, is now feasible and optimal.

With $m$ inequalities there are up to $2^m$ cases. Practical algorithms avoid trying them all: [active-set methods](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/quadratic_programming.md) and the [simplex method](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/linear_programming.md) move from one guess to a better one, and barrier methods approach the solution without guessing.

### Checking the prices

Relax each constraint in turn by $0.1$ and solve again:

| change | new point | new minimum | predicted from the multiplier |
| --- | --- | --: | --: |
| $x+y\le3.1$ | $(1.5,\ 1.6)$ | $2.41$ | $2.5-0.1\cdot1=2.40$ |
| $x\le1.6$ | $(1.6,\ 1.4)$ | $2.32$ | $2.5-0.1\cdot2=2.30$ |

If you could buy a little slack in only one constraint, the second gives twice the improvement.

![Optimal value as a function of the constraint limit, with the multiplier as its slope](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/kkt_sensitivity.svg)

The figure shows the best value for every limit $b_1$ in $x+y\le b_1$. The multiplier is minus the slope of this curve at $b_1=3$. It is a local price: the curve flattens as the limit grows, and beyond $3.5$ the constraint is inactive and further slack is worth nothing.

## When the conditions can be trusted

**A solution can fail to satisfy KKT.** Minimize $f(x)=x$ subject to $h(x)=x^2=0$. The only allowed point is $0$, so it is optimal, but the balance equation reads $1+\nu\cdot0=0$. The derivation assumed that $\nabla h$ determines the directions of travel, and here $\nabla h=0$ says nothing. Conditions that exclude such cases are called *constraint qualifications*. The most common asks that the gradients of all active constraints be linearly independent (LICQ). For convex problems it is enough that some point satisfies every nonlinear inequality strictly and the linear constraints as stated (Slater's condition).

**A KKT point can fail to be a minimum,** as the maximum on the circle showed. In general one must check that the Lagrangian curves upward along the directions the active constraints leave free.

**For convex problems both worries shrink.** If $f$ and all $g_i$ are convex and the equalities are linear, any KKT point is a global minimum. The proof is one line. The Lagrangian with fixed $\lambda\ge0$ is convex in $x$ and stationary at $x^\ast$, so $x^\ast$ minimizes it. For every feasible $x$,

```math
f(x)\ge f(x)+\sum_i\lambda_ig_i(x)+\sum_j\nu_jh_j(x)\ge\mathcal L(x^*,\lambda,\nu)=f(x^*) .
```

The first inequality holds because $\lambda_i\ge0$ and $g_i(x)\le0$, and the final equality is complementary slackness. The argument also shows that minimizing the Lagrangian for *any* $\lambda\ge0$ gives a lower bound on the optimum, which is the idea behind duality. See Boyd and Vandenberghe, [Convex Optimization](https://web.stanford.edu/~boyd/cvxbook/), Chapter 5.

## In code

For equality constraints the KKT conditions are $n+p$ equations in $n+p$ unknowns, and `lagrange_multiplier_minimize` solves them by Newton's method:

```python
residual = np.concatenate([grad_f(x) + J.T @ lam, h(x)])
KKT = np.block([[H, J.T], [J, np.zeros((p, p))]])
delta = np.linalg.solve(KKT, -residual)
```

Here `H` is the Hessian of the Lagrangian, supplied by the user or estimated by differences, and `J` is the matrix of constraint gradients. The routine returns the point and the multipliers, in the sign convention used above. Before returning, it computes a basis $Z$ of the tangent directions, those with $Jd=0$, and the smallest eigenvalue of $Z^\top\nabla^2_{xx}\mathcal L\thinspace Z$. If that is negative, the point is a constrained maximum or saddle and the routine raises an error. On the circle, a start at $(1.5,1.5)$ is refused in this way at $(1,2)$, where the tangent curvature is $2\nu=-1$. Inequalities are not handled. The [constrained optimization note](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/constrained_optimization.md) follows its iterations.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/constrained_optimization/implementation/constrained_optimization.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/constrained_optimization/examples/example.ipynb)

Even when a library solves the problem for you, the KKT conditions are the right way to check its answer. Compute the violation of each line, scaled sensibly, and look at the multipliers. A zero multiplier marks a constraint you could remove; a large one marks the constraint worth questioning.
