# Relaxation Method

Type any number into a calculator set to radians and keep pressing the cosine key. The display settles on $0.739085$. You have just solved $x=\cos x$ by repetition alone.

This is fixed-point iteration: write the equation as $x=g(x)$, and feed the output of $g$ back in as the next input. Relaxation adds one adjustable knob. Instead of jumping all the way to $g(x)$, move a chosen fraction $\omega$ of the way. The right fraction can speed up a slow iteration or tame one that diverges.

Everything depends on a single number, the slope of $g$ at the solution. This note shows why, and how to use it.

## From a root to a fixed point

A point $\alpha$ with $g(\alpha)=\alpha$ is a **fixed point** of $g$. To solve $f(x)=0$, rearrange it into $x=g(x)$ and iterate

$$
x_{n+1}=g(x_n).
$$

If the sequence converges and $g$ is continuous, its limit is a fixed point, and so a root of $f$. The rearrangement can be done in many ways, and the choice matters. Take

$$
x^2-3x+2=(x-1)(x-2)=0,
$$

with roots $1$ and $2$. Moving $3x$ to the other side and dividing by $3$ gives one form. Moving $3x-2$ over and dividing by $x$ gives another:

$$
g_1(x)=\frac{x^2+2}{3},\qquad g_2(x)=3-\frac2x.
$$

Both describe the same equation (for $x\ne0$), yet as iterations they behave in opposite ways.

![Cobweb diagrams for two rearrangements: the first map converges to 1 and leaves 2, the second converges to 2 and leaves 1](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/relaxation_rearrangements.svg)

These are *cobweb diagrams*. From the current $x$ on the dashed diagonal go vertically to the blue curve, which gives $g(x)$, then horizontally back to the diagonal, which makes that value the new $x$. On the left every orange path ends at $1$, even the one starting at $1.9$, right next to the other root. The red path starts at $2.05$ and leaves for good. On the right the roles are swapped.

Compare the steepness of the curves at the black dots. Where the curve is flatter than the diagonal the staircase closes in. Where it is steeper the staircase moves out.

## Why the slope decides

Let $e_n=x_n-\alpha$ be the error. Since $\alpha=g(\alpha)$, the mean value theorem gives

```math
e_{n+1}=g(x_n)-g(\alpha)=g'(\xi_n)\,e_n
```

for some $\xi_n$ between $x_n$ and $\alpha$. Close to the fixed point $g'(\xi_n)\approx g'(\alpha)$, so every step multiplies the error by nearly the same factor. The iteration converges locally if

$$
\lvert g'(\alpha)\rvert<1
$$

and moves away if $\lvert g'(\alpha)\rvert>1$. A positive slope gives a staircase from one side. A negative slope makes the error change sign each time, and the cobweb becomes a spiral.

Check this on the example. We have $g_1'(x)=2x/3$, which is $\frac23$ at $x=1$ and $\frac43$ at $x=2$. And $g_2'(x)=2/x^2$, which is $2$ at $x=1$ and $\frac12$ at $x=2$. In each case the root with slope below one is the one that attracts.

A guarantee for a whole interval, not only for points "close enough", needs two conditions: $g$ maps the closed interval $I$ into itself, so that no iterate escapes, and $\lvert g'\rvert\le q<1$ throughout $I$. Then there is exactly one fixed point in $I$, every start in $I$ reaches it, and $\lvert e_n\rvert\le q^n\lvert e_0\rvert$. For $g_1$ on $[0,1]$ the values stay in $[\frac23,1]$ and $q=\frac23$.

## Worked example

Iterate $g_1$ from $x_0=0$:

$$
x_1=\frac{0+2}{3}=0.666667,\qquad x_2=\frac{0.444444+2}{3}=0.814815,\qquad x_3=\frac{0.663923+2}{3}=0.887974.
$$

| $n$ | $x_n$ | error $1-x_n$ | ratio to previous |
| --: | --: | --: | --: |
| 0 | $0.000000$ | $1.000000$ | |
| 1 | $0.666667$ | $0.333333$ | $0.3333$ |
| 2 | $0.814815$ | $0.185185$ | $0.5556$ |
| 3 | $0.887974$ | $0.112026$ | $0.6049$ |
| 4 | $0.929500$ | $0.070500$ | $0.6293$ |
| 5 | $0.954656$ | $0.045344$ | $0.6432$ |
| 6 | $0.970456$ | $0.029544$ | $0.6516$ |

The ratios climb toward $g_1'(1)=\frac23$, as predicted. That is slower than bisection, whose factor is $\frac12$.

### A small step is not a small error

The method stops when two successive guesses are close. How close is the root then? Suppose the errors shrink with a factor of at most $q$. The remaining distance is a sum of ever smaller steps, a geometric series, which gives

```math
\lvert x_{n+1}-\alpha\rvert\le\frac{q}{1-q}\,\lvert x_{n+1}-x_n\rvert.
```

For $q=\frac23$ the factor is $2$, so the error may be twice the last step. With `tol=1e-6` the code stops at $0.99999832$, an error of $1.7\times10^{-6}$. As $q$ approaches one the gap becomes serious. The map $g(x)=\sin x$ has its fixed point at $0$, where the slope is exactly $1$. Started at $x=1$, the code makes 9079 iterations and returns $0.0182$. The step was below $10^{-6}$; the error is eighteen thousand times larger.

## Turning the knob

Now move only a fraction $\omega$ of the way from $x_n$ to $g(x_n)$:

```math
x_{n+1}=(1-\omega)x_n+\omega\,g(x_n).
```

For $\omega\neq0$ this has the same fixed points as $g$. But its slope at $\alpha$ is different. Writing $s=g'(\alpha)$, it is

$$
(1-\omega)+\omega s=1-\omega(1-s).
$$

This is the new error factor, and we are free to choose $\omega$. Convergence needs $0<\omega(1-s)<2$. The best choice makes the factor zero:

$$
\omega_{\text{best}}=\frac{1}{1-s}.
$$

For $g_1$ at the root $1$, $s=\frac23$ and $\omega_{\text{best}}=3$. We should go *three times* as far as $g$ suggests. The relaxed map is then $-2x+(x^2+2)=1+(x-1)^2$, so the new error is exactly the square of the old one. From $x_0=0.5$ the errors are $0.5,\ 0.25,\ 0.0625,\ 0.0039,\ 0.000015$ in size, which is quadratic convergence out of a plain rearrangement.

![Iterations needed against the relaxation factor, falling to a sharp minimum at 3 and rising steeply near 0 and 6](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/relaxation_omega.svg)

The dots count iterations for $g_1$ from $x_0=0.9$. Plain iteration needs 27, and $\omega=3$ needs 4. The method works for every $\omega$ between $0$ and $6$, but the count shoots up at both ends, where the factor approaches one in size.

There is a familiar face behind the best choice. If $s$ is updated at every step, $\omega=1/(1-g'(x_n))$ turns the iteration into

$$
x_{n+1}=x_n-\frac{x_n-g(x_n)}{1-g'(x_n)},
$$

which is [Newton's method](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/newtons_method.md) for $x-g(x)=0$.

### Rescuing a divergent iteration

Solve $x^3+x-1=0$ by iterating $g(x)=1-x^3$. The root is $\alpha=0.682328$ and the slope there is $-3\alpha^2=-1.397$, too steep.

![Left: the plain cobweb spirals outward to a cycle between 0 and 1. Right: with omega 0.4 it settles in a few steps](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/relaxation_rescue.svg)

Starting at $0.5$, plain iteration gives $0.875,\ 0.330,\ 0.964,\ 0.104,\ 0.999$ and ends up swinging between $0$ and $1$. The overshoot calls for shorter steps, and $\omega_{\text{best}}=1/2.397=0.417$. With $\omega=0.4$ the error factor is $1-0.4\cdot2.397=0.041$, and the guesses are $0.65,\ 0.68015,\ 0.682234,\ 0.682324$. The right panel shows why: mixing in some of the diagonal has bent the curve until it is nearly flat at the crossing.

If $s>1$, the best $\omega$ is negative. That is the only way to make $g_1$ find its other root, $2$. If $s=1$ exactly, no constant $\omega$ helps.

## In code

```python
gx = func(x)
if omega is None:
    delta = 1e-8 * max(1.0, np.abs(x))
    f_prime = (func(x + delta) - func(x - delta)) / (2 * delta)
    w = -1.0 / f_prime if np.abs(f_prime) >= 1 else 1.0
else:
    w = omega
x_new = (1 - w) * x + w * gx
if max(1.0, np.abs(w)) * np.abs(gx - x) < tol + 4 * np.finfo(float).eps * np.abs(x):
    return x_new
```

`relaxation_method` takes the map $g$, not $f$. Pass `omega=1` for plain iteration or any other value for a fixed factor.

If `omega` is left out, the slope is estimated by a central difference with $\delta=10^{-8}$ (scaled up with $\lvert x\rvert$ when $\lvert x\rvert>1$) at every step, which raises the cost to three evaluations of $g$ per iteration. Where $\lvert g'\rvert<1$ the code iterates plainly. Otherwise it uses $\omega=-1/g'$, for which the error factor is

$$
1+\frac{1-g'}{g'}=\frac{1}{g'}.
$$

That is smaller than one in size whenever $\lvert g'\rvert>1$, so the steep fixed point is made attractive. It is a safe choice rather than the fastest. For $g_1$ started at $2.5$ the default finds the root $2$, which plain iteration cannot do, with error factor $\frac34$ and 42 iterations. For $1-x^3$ it needs 38 iterations, where a fixed $\omega=0.4$ needs 6.

It can also change which solution you get. From $1.6$, plain iteration of $g_1$ goes to $1$, but the default goes to $2$. That follows from the rule above: at $1.6$ the slope is $1.07$, so the code treats the nearby steep fixed point as the target and walks toward it, away from $g(x)$. Both numbers solve the equation. If you want the solution that plain iteration would find, say so with `omega=1`.

The stopping test needs some care once $\omega$ is adjustable. The step has length $\lvert\omega\rvert\thinspace\lvert g(x)-x\rvert$, so a small $\omega$ makes it short *anywhere*. With $\omega=10^{-6}$ the first step of $g_1$ from $0$ is only $6.7\times10^{-7}$ long, and a test of the step alone would accept that point as the solution. The code therefore demands that the mismatch $\lvert g(x)-x\rvert$ is below `tol` as well. With such an $\omega$ it keeps going and finally reports that it did not converge.

Two more errors are worth knowing. When $g'=-1$ the heuristic does nothing: for $g(x)=1-x$ the guesses alternate between $x_0$ and $1-x_0$ until the iteration limit raises an error, while $\omega=\frac12$ solves the problem in one step. And when the guesses grow without bound, as on the red path in the first figure, the code stops as soon as they overflow and says that the method diverges.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/1_root_and_extrema_finding/relaxation_method/implementation/relaxation_method.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/1_root_and_extrema_finding/relaxation_method/examples/example.ipynb)

## When to use it

Fixed-point iteration is attractive when the problem already has the form $x=g(x)$ and $g$ is cheap: a self-consistent field, a steady state, an implicit time step with a small step size. It needs no derivative and no bracket, and it extends unchanged to vectors. For large linear systems the same idea, with the same $\omega$, appears as the [Jacobi](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/jacobi_method.md) and [Gauss-Seidel](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/gauss_seidel.md) methods.

Estimate the slope before you trust it: watch the ratio of successive steps, which tends to $g'(\alpha)$. If that ratio is close to one, adjust $\omega$ or change method. For a single scalar equation given as $f(x)=0$, the [secant method](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/secant_method.md) is usually less work. Take care, too, that a rearrangement does not change the problem. Squaring both sides can add solutions, and dividing by an expression can lose the root where it vanishes.
