# Optimization

Optimization is the search for the best choice: the cheapest design, the closest fit, the shortest route. Written down, it is

$$
\min_{x\in\Omega}f(x),
$$

where $x$ is a vector of $n$ decision variables, $f$ is the **objective** that assigns a cost to each choice, and $\Omega$ is the **feasible set** of allowed choices. To maximize, minimize $-f$.

What makes one problem easy and another hopeless is rarely its size. It is the shape of the landscape: whether it is smooth, how many valleys it has, how stretched they are, and what the boundary looks like. This chapter is organized around those questions, and this note is its map.

## One problem, many methods

Consider a landscape with two valleys, one slightly deeper than the other:

$$
f(x,y)=(x^2-1)^2+0.3x+2\left(y-\tfrac x2\right)^2 .
$$

The global minimum is at $(-1.036,-0.518)$ with $f=-0.305$. The other valley has its bottom at $(0.960,0.480)$ with $f=0.294$. We start on the wrong side, at $(1.5,-1)$, and run the solvers of this chapter.

![Three local methods from one start, and the effect of a constraint on the same landscape](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/optimization_common_problem.svg)

| method | uses | result | evaluations |
| --- | --- | --: | --- |
| [gradient descent](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/gradient_descent.md), step $0.05$ | $\nabla f$ | $0.294$ | 90 gradients |
| [Newton](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/newton_and_quasi_newton.md) | $\nabla f$, $\nabla^2f$ | $0.294$ | 6 gradients, 6 Hessians |
| [BFGS](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/newton_and_quasi_newton.md) | $f$, $\nabla f$ | $-0.305$ | 21 values, 19 gradients |
| [grid search](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/global_optimization.md), $41\times41$ | $f$ | $-0.300$ | 1,681 values |
| [simulated annealing](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/simulated_annealing.md) | $f$ | $-0.304$ | 2,001 values |
| [genetic algorithm](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/genetic_algorithms.md) | $f$ | $-0.305$ | 2,000 values |

The first two methods do their job: they find the bottom of the nearest valley, quickly and to many digits. That it is the wrong valley is not something they can notice. BFGS found the better one, but look at the figure: its first long step happened to jump over the ridge. That was luck, and from another start it would go the other way. The last three methods search the whole square $[-2,2]^2$ and find the right valley without any derivative. They spend well over a hundred times more evaluations than Newton and still deliver only two or three digits.

This is the central trade of the subject. Information about the slope and curvature makes the search fast but near-sighted. Seeing the whole landscape is expensive.

## Recognizing a minimum

If $x^\ast$ is a minimum inside the feasible set and $f$ is differentiable, the function must be level there:

```math
\nabla f(x^*)=0 .
```

Otherwise a small step along $-\nabla f$ would improve it. A point with zero gradient is called **stationary**. It could also be a maximum or a saddle, and the Hessian $H=\nabla^2f(x^\ast)$, the matrix of second derivatives, usually decides. If all its eigenvalues are positive, the function curves upward in every direction and $x^\ast$ is a strict local minimum. If all are negative it is a maximum, and with mixed signs it is a saddle. In our example the Hessian at the deeper minimum has eigenvalues $3.38$ and $10.49$.

If some eigenvalue is zero, the second derivatives cannot tell:

![Three functions with zero first and second derivative at the origin](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/optimization_flat_points.svg)

All three functions have $f'(0)=f''(0)=0$, and one has a minimum, one a maximum, one neither. In such a case look at higher derivatives, or simply at nearby values.

A minimum need not exist at all. The function $e^x$ comes as close to zero as you like and never gets there, and $x^3$ goes down forever. A continuous function on a closed and bounded set always attains its minimum. If a solver wanders off or never converges, consider the possibility that there is nothing to find.

## What constraints change

Now forbid everything to the left of $x=-0.9$, as in the right panel. The deeper valley's bottom is cut off, and the best allowed point is on the border, at $(-0.9,-0.45)$ with $f=-0.234$. The gradient there is $(0.984,\thinspace0)$, not zero. The function would like to continue left, and only the wall prevents it.

The conditions for an optimum must therefore include the walls. They say that the objective's pull is balanced by the push of the active constraints, and the strength of the push, here $0.984$, measures how much we would gain by moving the wall. This is the subject of [Lagrange multipliers and KKT conditions](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/lagrange_multipliers_and_kkt.md).

## Finding your way through the chapter

Start with the question that applies to your problem.

**Is it linear?** If the objective and all constraints are linear, use [linear programming](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/linear_programming.md). Problems with thousands of variables are routine.

**Is it quadratic with linear constraints?** Then it is a [quadratic program](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/quadratic_programming.md).

**Is it convex?** For a [convex](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/convex_optimization.md) function on a convex set, every local minimum is global, so a local method gives the complete answer. That note also explains the *condition number*, which governs how fast gradient methods converge.

**Is it smooth, without constraints?** Read [local optimization](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/local_optimization.md) for the comparison of gradient descent, Newton and BFGS, [Newton and quasi-Newton methods](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/newton_and_quasi_newton.md) for how curvature is used, and [line search](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/line_search.md) for choosing the step.

**Does it have constraints that are not linear?** See [constrained optimization](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/constrained_optimization.md) for penalties, barriers and Newton's method on the KKT system.

**Does it have many valleys, or no derivatives?** See [global optimization](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/global_optimization.md), with separate notes on [simulated annealing](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/simulated_annealing.md) and [genetic algorithms](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/genetic_algorithms.md).

It pays to spend time on this step. Reformulating a problem so that it becomes linear or convex often achieves more than any choice of solver.

## Knowing when to stop

Iterative methods need a rule for stopping. Three are common, with small tolerances $\varepsilon$:

```math
\begin{aligned}
\|\nabla f(x_k)\|&\le\varepsilon_g &&\text{(the ground is level)}\\
\|x_{k+1}-x_k\|&\le\varepsilon_x(1+\|x_k\|) &&\text{(we have stopped moving)}\\
\lvert f(x_{k+1})-f(x_k)\rvert&\le\varepsilon_f(1+\lvert f(x_k)\rvert) &&\text{(we have stopped improving)}
\end{aligned}
```

Each can be fooled. A tiny step length makes the second and third succeed anywhere. The first depends on the scale of $f$. At a constrained optimum the gradient is not zero, and the residual of the KKT conditions must be used instead.

A small gradient does not mean a small error either. Near a minimum $\nabla f\approx H(x-x^\ast)$, so

```math
\|x-x^*\|\lesssim\frac{\|\nabla f(x)\|}{\lambda_{\min}(H)},
```

where $\lambda_{\min}(H)$ is the smallest eigenvalue. If the valley floor is nearly flat, with $\lambda_{\min}=10^{-4}$, a gradient of $10^{-6}$ still allows an error of $0.01$ in $x$.

## Before trusting an answer

A few checks catch most mistakes. Compare your gradient code with a finite difference at a random point. Put the variables on similar scales, because a variable measured in nanometres beside one in kilometres creates a badly conditioned problem out of nothing. Check the constraints at the reported solution. Start again from other points and see whether the answer changes. Finally, perturb the data slightly: if the optimal $x$ jumps while the optimal value hardly moves, many choices are almost equally good, and that may be the most useful thing you learn.
