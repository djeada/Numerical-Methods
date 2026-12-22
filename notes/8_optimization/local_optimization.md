# Local Optimization

Picture standing on a hillside in fog. You can feel the slope under your feet, perhaps how it curves, and nothing else. Local optimization methods work under the same conditions: starting from a given point they use local information to move downhill until the ground is level. For smooth problems this is very efficient, often a few dozen evaluations even with many variables. The price is that you reach *a* valley floor, the one your starting point drains into, and not necessarily the lowest.

This note compares the three methods in the repository, gradient descent, Newton and BFGS, on the same problems. The mechanics have notes of their own: [line search](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/line_search.md) and [Newton and quasi-Newton methods](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/newton_and_quasi_newton.md).

## One template, three directions

All three methods repeat the update

$$
x_{k+1}=x_k+\alpha_kp_k,
$$

where $p_k$ is a direction and $\alpha_k>0$ a step length. With $g=\nabla f(x_k)$, Taylor's theorem gives for small $\alpha$

```math
f(x_k+\alpha p)=f(x_k)+\alpha\,g^\top p+o(\alpha),
```

so $f$ decreases at first whenever $g^\top p<0$. Any such $p$ is a **descent direction**, and the methods differ in which one they pick:

| method | direction | what it assumes about curvature |
| --- | --- | --- |
| gradient descent | $p=-g$ | the same in every direction |
| Newton | solve $\nabla^2f\thinspace p=-g$ | measured exactly |
| BFGS | $p=-Hg$ | learned from past gradients |

For gradient descent $g^\top p=-\Vert g\Vert^2<0$ always. For the other two $g^\top p=-g^\top Mg$ with $M$ the inverse Hessian or its approximation, which is negative if $M$ is positive definite. BFGS maintains that property. Newton does not have it when the Hessian is indefinite, a fact that will matter below.

## A quadratic by hand

Minimize

$$
f(x,y)=4x^2+y^2-4x-2y
$$

from $(0,0)$. The gradient is $(8x-4,\ 2y-2)$, so the minimizer is $(0.5,1)$ with $f=-2$. The Hessian is $\mathrm{diag}(8,2)$: the bowl is four times more curved in $x$ than in $y$.

**Newton** solves $8p_1=4$ and $2p_2=2$, steps by $(0.5,1)$, and is finished. The quadratic model is the function itself, so one step is always enough here.

**Gradient descent** must use one step length for both coordinates. Subtracting the minimizer from the update shows that the two errors evolve separately:

```math
e_x\leftarrow(1-8\alpha)\,e_x,\qquad e_y\leftarrow(1-2\alpha)\,e_y .
```

A larger $\alpha$ helps $y$ but makes $x$ overshoot. The best compromise balances the two factors, $8\alpha-1=1-2\alpha$, which gives $\alpha=0.2$ and a factor of $0.6$ for both:

| $k$ | $x_k$ | $y_k$ | distance to minimizer |
| --: | --: | --: | --: |
| $0$ | $0$ | $0$ | $1.1180$ |
| $1$ | $0.8$ | $0.4$ | $0.6708$ |
| $2$ | $0.32$ | $0.64$ | $0.4025$ |
| $3$ | $0.608$ | $0.784$ | $0.2415$ |

Watch $x$ jump back and forth across $0.5$ while $y$ creeps up toward $1$. Even with the ideal step, the distance falls by only 40% per iteration. In general the ideal factor is $(\kappa-1)/(\kappa+1)$, where $\kappa$ is the ratio of largest to smallest curvature. Here $\kappa=4$, which is mild.

## A harder valley

The standard test for local methods is the Rosenbrock function,

$$
f(x,y)=(1-x)^2+100(y-x^2)^2 .
$$

Its minimum is at $(1,1)$, at the end of a narrow, curved valley along $y=x^2$. Finding the valley is easy. Following it is the hard part, because the floor is almost flat while the walls are steep. We start from the traditional point $(-1.2,1)$.

![Paths of gradient descent, Newton and BFGS through the Rosenbrock valley](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/local_rosenbrock_paths.png)

Gradient descent, with step $0.001$, drops into the valley immediately and then crawls. After 1,000 steps it has covered about 60% of the distance along the floor. Newton takes six steps, including a wild one to $(0.76,-3.18)$, where $f$ rises from $4.7$ to $1412$. The next step lands back on the valley floor near the goal. BFGS, held in check by its line search, never climbs. It follows the bend in 34 moderate steps.

| method | iterations | gradient evaluations | also needed |
| --- | --: | --: | --- |
| gradient descent, $\alpha=0.001$ | 32,076 | 32,077 | |
| BFGS | 34 | 70 | 89 function values |
| Newton | 6 | 7 | 7 Hessians, 6 linear solves |

These runs use the repository's default tolerances: gradient norm below $10^{-6}$ for the first two and $10^{-8}$ for Newton. The seventh Hessian is not used for a step: it confirms that the final point is a minimum.

### Why gradient descent needs thousands of steps

The curvature at the minimum explains the number. The Hessian there is

```math
\begin{bmatrix}802&-400\\-400&200\end{bmatrix},
```

with eigenvalues $1001.6$ and $0.3994$, so $\kappa\approx2508$. Across the valley the step must satisfy $\alpha<2/1001.6=0.001997$ or the iteration bounces off the walls. Indeed, with $\alpha=0.002$ the method fails to converge even in 200,000 steps. Along the floor, a step of $0.001$ shrinks the error by the factor $1-0.001\cdot0.3994=0.9996$. Gaining one decimal digit then takes $\ln10/0.0003994\approx5{,}800$ steps.

![Distance to the minimizer against iteration number for the three methods](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/local_convergence.svg)

The shapes of the curves tell the methods apart. Both axes are logarithmic.

- Gradient descent converges **linearly**, $e_{k+1}\approx c\thinspace e_k$: a fixed number of steps per digit.
- BFGS converges **superlinearly**, $e_{k+1}/e_k\to0$. It spends most of its iterations travelling the valley and learning its shape, then gains almost nine digits in the last seven steps.
- Newton converges **quadratically**, $e_{k+1}\le C\thinspace e_k^2$. Its last three errors are $5.6\times10^{-2}$, $9.6\times10^{-6}$ and $1.9\times10^{-11}$.

Note also that Newton and BFGS look no better than gradient descent at the start. These rates describe the end of the journey only.

## The answer depends on the start

Himmelblau's function

$$
f(x,y)=(x^2+y-11)^2+(x+y^2-7)^2
$$

has four minima, all with $f=0$, separated by saddles and one local maximum. Colour each starting point by the minimum it leads to:

![Basins of attraction for gradient descent and Newton on Himmelblau's function](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/local_basins.png)

With a small step, gradient descent behaves like water: the plane divides into four connected basins, and a start usually ends at a minimum nearby. Plain Newton is another matter. From 42% of the starting points in this square it ends somewhere other than a minimum (gray), because it is attracted to *any* point where the gradient vanishes, saddles and the maximum included. Near the basin borders a tiny change of start switches the answer. This is why practical Newton codes combine curvature with a descent safeguard. The repository's routine at least recognizes the situation: when the Hessian at the end has a negative eigenvalue, it raises an error.

Two habits follow. Try several starting points when the landscape is unknown, and do not read a small gradient as proof of a minimum. At a proposed solution, positive Hessian eigenvalues confirm a local minimum; nothing local can confirm a global one, unless the function is [convex](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/convex_optimization.md). If many minima compete, see [global optimization](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/global_optimization.md).

## In code

Each solver is a short loop. This is Newton's method, with the error handling removed:

```python
for iteration in range(max_iterations):
    g, H = grad_f(x), hess_f(x)
    if np.linalg.norm(g) < tol:
        return x  # after checking that H has no negative eigenvalue
    d = np.linalg.solve(H, -g)
    x = x + d
```

`gradient_descent_optimize` replaces the solve by `-learning_rate * g`, and `bfgs` adds the strong Wolfe line search and the matrix update. All three stop only on the gradient norm and raise `ValueError` if the iteration limit comes first. If gradient descent grows without bound, because the step is too long or $f$ has no minimum, the error says so. A start where the gradient is already zero is returned at once by gradient descent and BFGS, even if it is a maximum, since they know nothing of the second derivatives. The test is absolute, so if you multiply $f$ by a million it becomes a million times stricter; scale the problem or the tolerance accordingly.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/local_optimization/implementation/local_optimization.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/local_optimization/examples/example.ipynb)

## Choosing among them

Start with BFGS if you have a gradient and at most a few hundred variables. It needs no tuning and tolerates poor starting points. Move to Newton when the Hessian is available and cheap, and add a safeguard if the start may be far from the solution. Gradient descent earns its place when the problem is enormous or the gradient is only a noisy estimate, as in training neural networks, and when moderate accuracy is enough.

When a solver misbehaves, look at the gradient norm, the step lengths and the objective at each iteration rather than the final point alone. A gradient that falls steadily but slowly suggests poor conditioning, and rescaling the variables may help more than changing methods. Steps that collapse to zero while the gradient stays large almost always mean an error in the gradient code; compare it with a [central difference](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/central_difference.md).
