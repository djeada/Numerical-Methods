# Forward Difference Method

The forward difference estimates how fast a function is changing at $x$ by taking one small step ahead and measuring how much the function moved. Divide the change in height by the length of the step and you have a slope. It is the cheapest derivative estimate there is, and the one to use when nothing is known to the left of $x$: at the first point of a table, at the left wall of a simulation, or at the start of a recording.

The idea comes straight from the definition of the derivative,

$$
f'(x) = \lim_{h\to 0}\frac{f(x+h)-f(x)}{h}.
$$

A computer cannot take the limit, so we stop at a small positive $h$ and accept an error. The rest of this note is about how large that error is and how to choose $h$ sensibly.

## The formula

$$
f'(x)\approx D_h^+f(x)=\frac{f(x+h)-f(x)}{h},\qquad h>0.
$$

The derivative is the slope of the tangent at $x$. The forward difference is the slope of the secant, the line through $(x,f(x))$ and $(x+h,f(x+h))$. As the second point slides toward the first, the secant turns into the tangent.

![Secant lines approaching the tangent to sin x at x = 1 as h shrinks](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/3_differentiation/resources/plots/forward_difference_secants.svg)

The curve here is $\sin x$, and the true slope at $x=1$ is $\cos 1=0.5403$. With $h=1$ the secant strides over the bend in the curve and reports $0.0678$, which is nearly useless. With $h=0.1$ it reports $0.4974$. Notice that every secant is too shallow. That is no accident: $\sin x$ bends downward at $x=1$, so looking ahead always sees a flatter curve.

## Where the error comes from

Taylor's theorem makes that observation precise. If $f$ has a continuous second derivative, then for some point $\xi$ between $x$ and $x+h$,

$$
f(x+h)=f(x)+hf'(x)+\frac{h^2}{2}f''(\xi).
$$

Move $f(x)$ to the left and divide by $h$:

$$
\frac{f(x+h)-f(x)}{h}=f'(x)+\frac{h}{2}f''(\xi).
$$

The last term is the **truncation error**, the price of cutting the Taylor series short. It tells us three things:

- The error is proportional to $h$, so halving the step halves the error. The method is called *first-order accurate*, written $O(h)$.
- The error is proportional to the curvature $f''$. On a straight line it vanishes, and the formula is exact for any $h$.
- The sign of the error follows the sign of $f''$. A curve bending upward gives an estimate that is too large, and one bending downward gives an estimate that is too small.

## Worked example

Estimate the derivative of $f(x)=\sin x$ at $x=1$ with $h=0.1$.

**Step 1: evaluate the function at both points.**

$$
f(1)=\sin 1=0.841471,\qquad f(1.1)=\sin 1.1=0.891207.
$$

**Step 2: divide the change by the step.**

$$
D_{0.1}^+f(1)=\frac{0.891207-0.841471}{0.1}=0.49736.
$$

**Step 3: compare with the prediction.** The true value is $\cos 1=0.540302$, so the error is about $-0.0429$. Since $f''(1)=-\sin 1$, the theory predicts

$$
\frac{h}{2}f''(1)=\frac{0.1}{2}(-0.841471)=-0.0421.
$$

The prediction has the right sign and is within about 2% of the true error. It is not exact because $f''$ is evaluated at $x=1$ rather than at the unknown point $\xi$.

Repeating the calculation for several steps shows first-order convergence at work:

| $h$ | estimate | actual error | predicted $\frac{h}{2}f''(1)$ |
| --: | --: | --: | --: |
| $0.4$ | $0.359947$ | $-0.180355$ | $-0.168294$ |
| $0.2$ | $0.452841$ | $-0.087462$ | $-0.084147$ |
| $0.1$ | $0.497364$ | $-0.042939$ | $-0.042074$ |
| $0.05$ | $0.519045$ | $-0.021257$ | $-0.021037$ |

Read down the error column: each time $h$ halves, the error roughly halves too, and the prediction gets better.

## Why a tiny step makes things worse

The table suggests making $h$ as small as possible. On a computer this fails, because $f(x+h)$ and $f(x)$ become almost equal and their difference loses most of its correct digits. Dividing by a tiny $h$ then magnifies what is left of the rounding error.

Suppose each function value carries an absolute error of at most $\delta$, and $|f''|\le M$ near $x$. The two function values contribute at most $2\delta$ to the numerator, so

```math
\text{total error}\;\le\;\underbrace{\frac{M}{2}h}_{\text{truncation}}+\underbrace{\frac{2\delta}{h}}_{\text{noise}}.
```

One term shrinks with $h$ and the other grows. Setting the derivative of the right-hand side to zero finds the balance point:

$$
\frac{M}{2}-\frac{2\delta}{h^2}=0
\quad\Longrightarrow\quad
h_{\text{best}}=2\sqrt{\frac{\delta}{M}}.
$$

In double precision with $f$ and $f''$ of size about one, $\delta\approx 2.2\times10^{-16}$ gives $h_{\text{best}}\approx 3\times10^{-8}$. The best achievable error is also around $10^{-8}$: about half of the sixteen available digits are gone.

![Measured error falls with h, reaches a minimum near 1e-8, and rises again](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/3_differentiation/resources/plots/forward_difference_error_vs_step.svg)

Read the plot from right to left. The error first slides down the blue line exactly as Taylor predicts. Near $h=10^{-8}$ it meets the violet roundoff line, turns around and becomes ragged, because rounding errors behave almost randomly.

The same formula applies to measurements, where $\delta$ is the sensor error and is far larger. If readings are accurate to $\delta=10^{-4}$ and $M=1$, then $h_{\text{best}}=2\sqrt{10^{-4}}=0.02$. A step of $10^{-8}$ would return pure noise.

## Working from a table

Often there is no formula for $f$, only samples. Here is the distance travelled by a falling object:

| $t$ (s) | $0.0$ | $0.5$ | $1.0$ | $1.5$ | $2.0$ |
| --- | --: | --: | --: | --: | --: |
| $s$ (m) | $0.0$ | $1.2$ | $4.9$ | $11.1$ | $19.6$ |

At the start there is no earlier sample, so the forward difference is the natural choice:

$$
v(0)\approx\frac{1.2-0.0}{0.5}=2.4\ \text{m/s}.
$$

The object was released from rest, so the true answer is zero. The estimate is really the *average* speed over the first half second, and with acceleration near $9.8\ \text{m/s}^2$ the predicted error $\frac{h}{2}f''=\frac{0.5}{2}(9.8)=2.45$ accounts for nearly all of it.

At the last sample the formula cannot be used at all, because $s(2.5)$ is missing. Use a [backward difference](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/backward_difference.md) there, and a [central difference](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/central_difference.md) in between.

## A better one-sided formula

If two samples ahead are available, their errors can be made to cancel. Expand both:

```math
\begin{aligned}
f(x+h) &= f+hf'+\tfrac{h^2}{2}f''+\tfrac{h^3}{6}f'''+O(h^4),\\
f(x+2h) &= f+2hf'+2h^2f''+\tfrac{4h^3}{3}f'''+O(h^4).
\end{aligned}
```

Four times the first line minus the second removes $f''$:

$$
4f(x+h)-f(x+2h)=3f+2hf'-\tfrac{2h^3}{3}f'''+O(h^4).
$$

Solving for $f'$ gives a second-order forward formula:

$$
f'(x)=\frac{-3f(x)+4f(x+h)-f(x+2h)}{2h}+\frac{h^2}{3}f'''(x)+O(h^3).
$$

For $\sin x$ at $x=1$ with $h=0.1$ this returns $0.541887$, an error of $0.0016$ instead of $0.0429$. One extra evaluation makes the answer about 27 times more accurate. On the falling object it gives

$$
v(0)\approx\frac{-3(0)+4(1.2)-4.9}{2(0.5)}=-0.1\ \text{m/s},
$$

which is much closer to zero than $2.4$. The small remainder comes from rounding the distances to one decimal.

## In code

```python
def forward_difference(f, x, h=1e-5):
    x = np.float64(1) * x
    x_ahead = x + h
    step = x_ahead - x
    if np.any(step == 0):
        raise ValueError(f"The step h = {h} is lost in x + h. Use a larger h.")
    return (f(x_ahead) - f(x)) / step
```

The default $h=10^{-5}$ is deliberately cautious: larger than the ideal step for a clean formula, but safer if $f$ carries some noise.

Why divide by `step` and not by `h`? The sum $x+h$ is rounded to the nearest floating-point number, so the step really taken differs a little from $h$. Near $x=1$ this is negligible. Near $x=10^{10}$ neighbouring numbers are about $1.9\times10^{-6}$ apart, and a step of $10^{-5}$ becomes $0.95\times10^{-5}$. Dividing by $h$ would then report a slope of $0.95$ for the function $f(x)=x$. Dividing by the step actually taken gives exactly $1$. At $x=10^{12}$ the gap is $1.2\times10^{-4}$, the step disappears altogether, and the code raises an error instead of returning a slope of zero. For large $|x|$, choose $h$ in proportion to $|x|$, as long as $f$ is smooth on that scale.

The repository also provides `forward_difference_gradient`, which nudges one coordinate at a time to build a gradient. In $n$ dimensions a forward-difference gradient needs only $n+1$ function values, because $f(x)$ is shared by all components, against $2n$ for central differences, which is why forward differences remain popular when each evaluation is expensive.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/3_derivatives/forward_difference/implementation/forward_difference.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/3_derivatives/forward_difference/examples/example.ipynb)

## When to use it

Use a forward difference at a left boundary, or when $f(x)$ is already known and every new evaluation is costly. If you can sample on both sides, a central difference is more accurate for the same step. If the data are noisy, choose $h$ from the noise level, or smooth the data first; a smaller step will not help.

Be careful near a corner or a jump. The error formula assumed a continuous second derivative, and without one the forward difference measures only the slope on the right-hand side. For $|x|$ at $x=0$ it returns exactly $1$ for every $h$, even though the derivative does not exist.
