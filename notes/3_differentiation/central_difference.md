# Central Difference Method

To estimate a slope at $x$, the central difference takes one step to the right and one step to the left and measures the rise between those two points. It costs the same two function evaluations as a one-sided difference, yet it is usually far more accurate. The reason is symmetry: whatever curvature adds on one side, it takes away on the other.

$$
f'(x)\approx D_hf(x)=\frac{f(x+h)-f(x-h)}{2h},\qquad h>0.
$$

The value $f(x)$ itself is not used. This looks like a waste of the most relevant point, and later we will see a case where it does cause trouble. First let us see why it works so well.

## Two errors that cancel

Take $f(x)=\ln x$ at $x=2$, where the exact slope is $\frac12$. With $h=0.4$ we need

$$
\ln1.6=0.470004,\qquad \ln2=0.693147,\qquad \ln2.4=0.875469.
$$

The [forward](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/forward_difference.md) and [backward](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/backward_difference.md) differences are

$$
\frac{0.875469-0.693147}{0.4}=0.455804,\qquad
\frac{0.693147-0.470004}{0.4}=0.557859.
$$

One is too small by $0.0442$, the other too large by $0.0579$. Their average is

$$
\frac{0.455804+0.557859}{2}=0.506831,
$$

which is off by only $0.0068$. The average is the central difference, because $\ln 2$ drops out when the two fractions are added: $(0.875469-0.470004)/0.8=0.506831$.

![Left: the central chord of ln x is closer in slope to the tangent than either one-sided chord. Right: forward and backward errors have opposite signs](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/3_differentiation/resources/plots/central_difference_cancellation.svg)

On the left the step is a full unit, to exaggerate the effect. The one-sided chords have slopes $0.405$ and $0.693$; the long orange chord has slope $0.549$, closest to the tangent's $0.5$. On the right, follow the violet and green errors as $h$ grows. They leave zero in opposite directions at almost the same rate, and the orange error between them stays nearly flat at first. A curve that leaves zero without a slope is one whose linear term is missing.

## Deriving the error

Taylor's theorem shows exactly what cancels. Assume $f$ has a continuous third derivative. Then there are points $\xi_1$ in $(x,x+h)$ and $\xi_2$ in $(x-h,x)$ with

```math
\begin{aligned}
f(x+h)&=f(x)+hf'(x)+\frac{h^2}{2}f''(x)+\frac{h^3}{6}f'''(\xi_1),\\
f(x-h)&=f(x)-hf'(x)+\frac{h^2}{2}f''(x)-\frac{h^3}{6}f'''(\xi_2).
\end{aligned}
```

Even powers of $h$ have the same sign in both lines, odd powers have opposite signs. We want to keep $f'$, which is odd, so we subtract. Both $f(x)$ and the curvature term vanish:

$$
f(x+h)-f(x-h)=2hf'(x)+\frac{h^3}{6}\bigl(f'''(\xi_1)+f'''(\xi_2)\bigr).
$$

Now divide by $2h$. Since $f'''$ is continuous, it takes the average of its values at $\xi_1$ and $\xi_2$ at some point $\xi$ between them, so the two remainders merge into one:

$$
\frac{f(x+h)-f(x-h)}{2h}=f'(x)+\frac{h^2}{6}f'''(\xi).
$$

The error is *second order*, written $O(h^2)$. Halving the step divides it by four. For parabolas $f'''=0$ and the formula is exact for every $h$, so $x^2$ is a poor test function: it cannot reveal the error. For $x^3$ the error is exactly $h^2$.

For the logarithm, $f'''(2)=2/2^3=\frac14$, and the predicted error is $h^2/24$:

| $h$ | forward error | backward error | central error | predicted $h^2/24$ |
| --: | --: | --: | --: | --: |
| $0.4$ | $-0.044196$ | $0.057859$ | $0.006831$ | $0.006667$ |
| $0.2$ | $-0.023449$ | $0.026803$ | $0.001677$ | $0.001667$ |
| $0.1$ | $-0.012098$ | $0.012933$ | $0.000417$ | $0.000417$ |
| $0.05$ | $-0.006148$ | $0.006356$ | $0.000104$ | $0.000104$ |

At $h=0.05$ the central difference is about 59 times more accurate than the forward difference, using the same number of evaluations. The gap widens as $h$ shrinks.

## Choosing the step

Rounding limits this method as it limits every difference formula. If each function value is wrong by at most $\delta$, the numerator is wrong by at most $2\delta$ and the quotient by $\delta/h$. With $|f'''|\le M$,

```math
\text{total error}\;\le\;\frac{M}{6}h^2+\frac{\delta}{h}.
```

The first term falls with $h$ and the second rises. Setting the derivative $\frac{M}{3}h-\frac{\delta}{h^2}$ to zero gives

$$
h_{\text{best}}=\left(\frac{3\delta}{M}\right)^{1/3}.
$$

For the logarithm in double precision, $\delta\approx1.1\times10^{-16}\times\ln2$ and $M=\frac14$ give $h_{\text{best}}\approx10^{-5}$, with an error near $10^{-11}$. Compare the forward difference, whose best step is near $10^{-8}$ with an error near $10^{-8}$. The central formula works with a longer step *and* gets a better answer.

![Error against step for first-derivative formulas (left) and the second-derivative stencil (right)](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/3_differentiation/resources/plots/central_difference_error_vs_step.svg)

In the left panel, the orange dots follow the dashed line $h^2/24$ down to about $10^{-5}$, then rounding takes over. The violet dots belong to Richardson extrapolation, and the right panel to second derivatives. Both reuse the same symmetry.

## Richardson extrapolation: cancelling the next term

The error of a central difference is very regular. If $f$ is smooth enough, only even powers of $h$ appear:

$$
D_h=f'(x)+ch^2+O(h^4),\qquad D_{h/2}=f'(x)+\frac{c h^2}{4}+O(h^4),
$$

where $c$ does not depend on $h$. We do not know $c$, but we have two equations and can eliminate it. Four times the second minus the first leaves $3f'(x)$, so

$$
f'(x)=\frac{4D_{h/2}-D_h}{3}+O(h^4).
$$

Using the two values already computed for the logarithm, $D_{0.4}=0.506831$ and $D_{0.2}=0.501677$:

$$
\frac{4(0.501677)-0.506831}{3}=0.499959.
$$

The better of the two inputs was off by $0.0017$; the combination is off by $0.00004$, some 40 times less. No new kind of formula was needed, only the knowledge of how the error behaves. The same idea applied to the trapezoidal rule gives [Simpson's rule](https://github.com/djeada/Numerical-Methods/blob/master/notes/4_integration/simpsons_rule.md).

Extrapolation relies on the error being smooth in $h$. Noise is not, and the weights $\frac43$ and $-\frac13$ make it somewhat larger instead of removing it.

## Second derivatives

If subtracting the two Taylor expansions keeps the odd terms, adding them keeps the even ones:

$$
f(x+h)+f(x-h)=2f(x)+h^2f''(x)+\frac{h^4}{12}f^{(4)}(\xi).
$$

Solve for $f''$ and the standard three-point stencil appears:

$$
f''(x)=\frac{f(x+h)-2f(x)+f(x-h)}{h^2}-\frac{h^2}{12}f^{(4)}(\xi).
$$

For $\ln x$ at $2$ with $h=0.4$,

$$
\frac{0.875469-2(0.693147)+0.470004}{0.16}=-0.255137,
$$

against the exact $-\frac14$. Repeating with $h=0.2$ gives $-0.251258$, and the error has fallen from $0.0051$ to $0.0013$, a factor of four.

Because of the division by $h^2$, noise in the data is amplified by up to $4/h^2$. The right panel of the figure shows the consequence: the left branch is twice as steep, the best step moves up to a few times $10^{-4}$, and the default $h=10^{-5}$ used for first derivatives already loses accuracy (the error there is about $10^{-6}$). At $h=10^{-9}$ the three values are so close that the numerator is computed as zero, and the estimate of $-\frac14$ is $0$.

This stencil is the basis of finite-difference methods for [partial differential equations](https://github.com/djeada/Numerical-Methods/blob/master/notes/7_ordinary_differential_equations/partial_differential_equations.md).

## Unequal spacing

Real samples are not always evenly spaced. Suppose the neighbours are at $x-h_-$ and $x+h_+$. Simply dividing the rise by the distance $h_-+h_+$ loses the cancellation, because the curvature terms now have different sizes. Instead, pass a parabola through the three points and differentiate it at $x$:

$$
f'(x)\approx-\frac{h_+}{h_-(h_-+h_+)}f(x-h_-)+\frac{h_+-h_-}{h_-h_+}f(x)+\frac{h_-}{h_+(h_-+h_+)}f(x+h_+).
$$

When $h_-=h_+$ the middle weight is zero and the ordinary formula returns. For $\ln x$ at $2$ with $h_-=0.1$ and $h_+=0.4$ the weights are $-8$, $7.5$ and $0.5$, and

$$
-8(0.641854)+7.5(0.693147)+0.5(0.875469)=0.501507.
$$

The naive quotient $(0.875469-0.641854)/0.5=0.467230$ is off by $0.033$. The weighted formula is off by $0.0015$.

## What symmetry hides

A method that ignores $f(x)$ can be fooled. Consider samples that alternate between $+1$ and $-1$, the most violent oscillation a grid can hold.

![Samples alternating between 1 and -1: the backward difference gives plus or minus 2, the central difference gives zero everywhere](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/3_differentiation/resources/plots/central_difference_sawtooth.svg)

Each point's left and right neighbours are equal, so every central difference is zero. The data look constant to it. The backward difference reports slopes of $\pm2$. In fluid simulations this blindness allows sawtooth errors to live on undamped, which is one reason such codes sometimes prefer one-sided formulas or staggered grids.

A corner produces the same kind of silence. For $|x|$ at $x=0$ the central difference is $(h-h)/2h=0$ for every $h$. The estimate is perfectly stable as $h$ shrinks, and the derivative does not exist. Comparing it with the forward and backward values, $+1$ and $-1$, exposes the problem.

## In code

```python
def central_difference(f, x, h=1e-5):
    x = np.float64(1) * x
    x_ahead, x_behind = x + h, x - h
    width = x_ahead - x_behind
    if np.any(width == 0):
        raise ValueError(f"The step h = {h} is lost in x + h. Use a larger h.")
    return (f(x_ahead) - f(x_behind)) / width
```

The default step is close to the best one for a smooth function of ordinary size. The width is computed from the two points because both are rounded, so that it is not exactly $2h$. If $|x|$ is large, scale $h$ with it; a step too small to change $x$ at all raises an error. The companion `central_difference_gradient` does this for each coordinate in turn and needs $2n$ evaluations in $n$ dimensions, against $n+1$ for forward differences. Richardson extrapolation, the second derivative and the unequal formula are not part of the module, but they are short enough to write in one line and appear in the notebooks.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/3_derivatives/central_difference/implementation/central_difference.py)
- [Notebook: accuracy, step size and extrapolation](https://github.com/djeada/Numerical-Methods/blob/master/src/3_derivatives/central_difference/examples/example.ipynb)
- [Notebook: velocity and acceleration from recorded data](https://github.com/djeada/Numerical-Methods/blob/master/src/3_derivatives/central_difference/examples/example_b.ipynb)

## When to use it

Make the central difference your default whenever you can evaluate or have measured both sides of the point. At the ends of a table one neighbour is missing, so switch to the three-point forward or backward formula there; they are second order too, and the accuracy matches the interior. For live data the right-hand neighbour lies in the future, and only a backward difference is possible.
