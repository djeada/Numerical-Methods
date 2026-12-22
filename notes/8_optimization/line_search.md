# Line Search

Most descent methods answer two questions at every iteration: which way should I go, and how far? A line search answers the second. The direction $p_k$ has already been chosen, by steepest descent, Newton or BFGS, and the line search picks the step length $\alpha_k>0$ in

$$
x_{k+1}=x_k+\alpha_kp_k.
$$

The tempting answer is to find the $\alpha$ that makes $f$ as small as possible along the ray. That is rarely worth the effort, because the ray itself is only a guess and will be replaced at the next iteration. A practical line search asks for something cheaper: a step that is demonstrably good enough. This note explains what "good enough" has to mean.

## The problem in one dimension

Along the ray, $f$ depends on one number. Write

$$
\varphi(\alpha)=f(x_k+\alpha p_k),\qquad \varphi'(\alpha)=\nabla f(x_k+\alpha p_k)^\top p_k.
$$

The second formula is the chain rule. With $g_k=\nabla f(x_k)$, the slope at the start is $\varphi'(0)=g_k^\top p_k$, and $p_k$ is a **descent direction** when this number is negative. We assume so from here on: if the function does not go down at first, no choice of $\alpha$ can be trusted to help.

## Going down is not enough

It seems reasonable to accept any step that lowers $f$. The two sequences below show why it is not. Both start at $x_0=2$ on $f(x)=x^2$, and in both of them every single step reduces $f$.

![Two sequences on a parabola that descend at every step but never approach the minimum](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/line_search_stalling.svg)

On the left, $x_k=(-1)^k(1+2^{-k})$ jumps from one side of the valley to the other. The steps are long but gain almost nothing, and the iterates settle into hopping between $1$ and $-1$. On the right, $x_k=1+2^{-k}$ creeps forward with steps that shrink so fast that they add up to a total of only $1$. Neither sequence reaches the minimum at zero.

So there are two separate diseases. A step can be too long for the decrease it delivers, or needlessly short. Each gets its own test.

## Sufficient decrease

For a tiny step, the tangent line predicts $\varphi(\alpha)\approx\varphi(0)+\alpha\varphi'(0)$. We cannot demand the full predicted decrease, because a curve that bends upward never delivers it. The **Armijo condition** asks for a fixed fraction $c_1$ of it:

$$
\varphi(\alpha)\le\varphi(0)+c_1\alpha\varphi'(0),\qquad 0<c_1<1.
$$

The right-hand side is a line that starts at the current value and falls more gently than the tangent. A step passes if the curve is below that line. In practice $c_1=10^{-4}$, so the test is lenient: it mainly rejects steps that go up, or that go down by a negligible amount for their length.

**Backtracking** turns the test into an algorithm. Try $\alpha=1$; while Armijo fails, replace $\alpha$ by $\rho\alpha$, usually with $\rho=1/2$.

### Worked example

Take $f(x,y)=\tfrac12(x^2+10y^2)$ at $x_0=(10,1)$, and go along the negative gradient. The gradient is $(x,10y)=(10,10)$, so $p=(-10,-10)$ and

$$
\varphi(\alpha)=\tfrac12\left[(10-10\alpha)^2+10(1-10\alpha)^2\right]=55-200\alpha+550\alpha^2 .
$$

The starting slope is $-200$. Here is backtracking with $c_1=0.3$, a stricter constant than usual so that the line is easy to see in the plot:

| $\alpha$ | $\varphi(\alpha)$ | Armijo line $55-60\alpha$ | verdict |
| --: | --: | --: | --- |
| $1$ | $405$ | $-5$ | reject |
| $0.5$ | $92.5$ | $25$ | reject |
| $0.25$ | $39.375$ | $40$ | accept |

The step moves to $(7.5,-1.5)$ and lowers $f$ from $55$ to $39.375$. The exact minimizer along the ray is $\alpha=2/11\approx0.182$ with $\varphi=36.82$. Three function evaluations bought about 86% of the decrease that a perfect search would have found.

![The function along the ray, the Armijo line, and the interval of acceptable steps](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/line_search_conditions.svg)

The dashed violet line is the Armijo threshold. The blue curve crosses it at $\alpha=0.7\cdot200/550\approx0.2545$, and the step $0.25$ just slips under.

### Why backtracking always stops

Suppose the gradient cannot change faster than a constant $L$ allows, $\Vert\nabla f(u)-\nabla f(v)\Vert\le L\Vert u-v\Vert$. Then the slope $\varphi'$ changes by at most $L\alpha\Vert p\Vert^2$ over a step $\alpha$, and integrating the slope gives

```math
\varphi(\alpha)\le\varphi(0)+\alpha\varphi'(0)+\frac{L\alpha^2}{2}\|p\|^2 .
```

Armijo certainly holds if this upper bound is below the Armijo line. Cancel $\varphi(0)$, divide by $\alpha$ and solve:

```math
\alpha\le\frac{2(1-c_1)\,\lvert\varphi'(0)\rvert}{L\|p\|^2}.
```

The right side is a positive number, and repeated halving must eventually fall below it. The same formula warns about two failures. If $p$ is not a descent direction there is no such interval and the loop never ends, and if $f$ is noisy the test compares noise with noise. Real code therefore caps the number of trials.

In the example $L=10$, $\Vert p\Vert^2=200$ and $c_1=0.3$, so every step up to $0.14$ is guaranteed. The true limit was $0.2545$: the bound assumes the worst curvature in every direction, and this ray does not have it.

## The curvature condition

Armijo says nothing against steps that are too short; $\alpha=10^{-9}$ passes easily. Backtracking protects itself by starting from a long step. The alternative is a second test that looks at the slope at the new point:

$$
\varphi'(\alpha)\ge c_2\varphi'(0),\qquad c_1<c_2<1.
$$

If the function is still falling almost as steeply as at the start, there is more to gain and we should go farther. Armijo and this curvature test together are the **Wolfe conditions**. The **strong Wolfe conditions** use $\lvert\varphi'(\alpha)\rvert\le c_2\lvert\varphi'(0)\rvert$ instead, which also refuses points where the curve is already climbing steeply.

In the example $\varphi'(\alpha)=-200+1100\alpha$. With $c_2=0.9$ the slope must lie between $-180$ and $180$, that is $0.018\le\alpha\le0.345$. Combined with Armijo, the acceptable steps run from $0.018$ to $0.2545$, the shaded band in the figure. A step of $0.01$ has slope $-189$ and is rejected as too timid.

Quasi-Newton methods need this second test for a deeper reason. Let $s=\alpha p$ be the step taken and $y=g_{k+1}-g_k$ the change in gradient. Then

$$
y^\top s=\alpha\left[\varphi'(\alpha)-\varphi'(0)\right]\ge\alpha(c_2-1)\varphi'(0)>0,
$$

because both $c_2-1$ and $\varphi'(0)$ are negative. The [BFGS update](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/newton_and_quasi_newton.md) requires exactly $y^\top s>0$. Armijo backtracking alone cannot promise it.

Acceptable steps do not always exist. On $\varphi(\alpha)=-\alpha$ the slope never changes, so the curvature condition fails for every step. The usual existence theorem assumes that $f$ is smooth and bounded below along the ray.

## Searching for a Wolfe step

Because the right step may be longer than the first guess, halving is not enough. The repository uses the standard two-phase search:

1. **Bracketing.** Start from $\alpha=1$ and double until either the step is acceptable or the search has clearly gone too far: Armijo fails, the value stops falling, or the slope turns positive. An acceptable step then lies in the last interval.
2. **Zoom.** Bisect the interval, always keeping the half that must contain an acceptable step.

A flat bowl makes both phases visible. Let $f(x)=x^2/200$ and start at $x=10$ along the negative gradient, $p=-0.1$. The perfect step is $\alpha=100$, a long way from $1$. With a demanding $c_2=0.1$, the slope must shrink from $-0.01$ to at most $0.001$ in size:

| phase | $\alpha$ | $\varphi(\alpha)$ | $\varphi'(\alpha)$ | what happens |
| --- | --: | --: | --: | --- |
| start | $0$ | $0.5000$ | $-0.0100$ | |
| bracketing | $1$ | $0.4901$ | $-0.0099$ | still falling, double |
| | $\vdots$ | $\vdots$ | $\vdots$ | five more doublings |
| | $64$ | $0.0648$ | $-0.0036$ | still falling, double |
| | $128$ | $0.0392$ | $+0.0028$ | slope positive: bracket $[64,128]$ |
| zoom | $96$ | $0.0008$ | $-0.0004$ | accept |

With the repository default $c_2=0.9$, the same search stops as soon as the slope reaches $-0.0084$, at $\alpha=16$. A loose $c_2$ suits Newton-type methods, which will propose a better direction shortly anyway.

## What the line search buys

Newton's method is superb near a solution and unpredictable far from it. The function $f(x)=\sqrt{1+x^2}$ is smooth, convex and has its only minimum at zero. Its derivatives are $f'=x/\sqrt{1+x^2}$ and $f''=(1+x^2)^{-3/2}$, so the Newton step is $-f'/f''=-x(1+x^2)$ and

$$
x_{k+1}=x_k-x_k(1+x_k^2)=-x_k^3 .
$$

Inside $(-1,1)$ this converges at spectacular speed. Outside, it explodes: from $1.5$ the iterates are $-3.375$, then $38.4$, then $-56815$.

![Full Newton steps diverge while a single halved step leads to convergence](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/line_search_globalization.svg)

Armijo backtracking rejects the first full step, because $f$ would rise from $1.80$ to $3.52$. The half step lands on $-0.9375$, inside the safe interval, and every later step is accepted at full length. After six steps the error is $1.5\times10^{-7}$. This is the usual pattern, and the reason for always trying $\alpha=1$ first: the safeguard acts early and then steps aside, leaving Newton's fast convergence untouched.

## In code

The heart of `_wolfe_line_search` is the bracketing loop, slightly abridged:

```python
for i in range(max_iterations):
    phi_a = phi(alpha)
    if phi_a > fx + c1 * alpha * slope or (i > 0 and phi_a >= phi_prev):
        found = zoom(alpha_prev, alpha, phi_prev)
        break
    dphi_a = dphi(alpha)
    if abs(dphi_a) <= -c2 * slope:
        found = alpha
        break
    if dphi_a >= 0:
        found = zoom(alpha, alpha_prev, phi_a)
        break
    alpha_prev, phi_prev = alpha, phi_a
    alpha = min(2.0 * alpha, alpha_max)
```

The function is private and serves `bfgs`, with $c_1=10^{-4}$ and $c_2=0.9$. If no acceptable step is found, BFGS throws away its curvature model and retries along the plain negative gradient before giving up. The repository's `gradient_descent_optimize` and `newtons_method_optimize` have no line search at all, which makes them good places to observe what goes wrong without one.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/local_optimization/implementation/local_optimization.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/local_optimization/examples/example.ipynb)

## Which search to use

Use Armijo backtracking with Newton's method or with gradient descent: it needs only function values and a few lines of code. Use a Wolfe search with BFGS and its relatives, where the curvature condition keeps the method healthy; the price is extra gradient evaluations. When $f$ is a quadratic, the exact step has a closed form, $\alpha=-g^\top p/(p^\top Bp)$ for Hessian $B$, and no search is needed.

If a line search keeps returning tiny steps, treat it as a symptom. Common causes are a wrong gradient, a direction that is not a descent direction, variables on wildly different scales, or noise in $f$ comparable to the decrease being tested.
