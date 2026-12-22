# Backward Difference Method

The backward difference estimates the slope of a function from its current value and an earlier one. It is what you use when the future is not available: a thermometer that has just been read, the last row of a table, the right-hand wall of a simulation. Nothing beyond $x$ is needed, only a memory of where the function was a moment ago.

For a step $h>0$ the formula is

$$
f'(x)\approx D_h^-f(x)=\frac{f(x)-f(x-h)}{h}.
$$

It is the mirror image of the [forward difference](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/forward_difference.md). Most of what is true of one is true of the other with a sign changed. This note concentrates on what is special about looking backward: the estimate always arrives slightly late, and it is often fed by sensors whose readings are coarse.

## A cooling cup of coffee

A cup of coffee starts at $90\thinspace°\mathrm C$ in a room at $20\thinspace°\mathrm C$ and cools according to

$$
T(t)=20+70e^{-t/10},
$$

with $t$ in minutes. Five minutes in, how fast is it cooling? The formula lets us check the answer: $T'(5)=-7e^{-1/2}=-4.2457$ degrees per minute.

A thermometer that logs once a minute knows

$$
T(4)=66.9224,\qquad T(5)=62.4571.
$$

The backward difference with $h=1$ is therefore

$$
D_1^-T(5)=\frac{62.4571-66.9224}{1}=-4.4653.
$$

It says that the coffee is cooling by $4.47$ degrees per minute, about 5% too fast.

![Backward secants to the cooling curve at t = 5 for steps of 4, 2 and 1 minutes, approaching the tangent](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/3_differentiation/resources/plots/backward_difference_secants.svg)

The dotted part of the curve lies in the future and plays no role. Each secant is steeper than the tangent because it leans on a time when the coffee was hotter and cooled faster. Shortening the step brings the secant round to the tangent.

## How large is the error?

To connect the earlier value to the present one, expand $f(x-h)$ around $x$. If $f$ has a continuous second derivative, Taylor's theorem says that for some $\xi$ between $x-h$ and $x$,

$$
f(x-h)=f(x)-hf'(x)+\frac{h^2}{2}f''(\xi).
$$

The linear term is negative because we step to the left. The quadratic term stays positive because $(-h)^2=h^2$. We want $f'(x)$, so subtract this from $f(x)$ and divide by $h$:

$$
\frac{f(x)-f(x-h)}{h}=f'(x)-\frac h2f''(\xi).
$$

The error is first order, as for the forward difference, with the opposite sign. A curve that bends upward gives an estimate that is too small. That fits the coffee: $T''>0$, and $-4.4653$ is indeed below $-4.2457$.

With $T''(5)=0.7e^{-1/2}=0.4246$, the predicted error for $h=1$ is $-\frac12(0.4246)=-0.2123$. The actual one is $-0.2195$. Other steps behave as expected:

| $h$ (min) | estimate | actual error | predicted $-\frac h2T''(5)$ |
| --: | --: | --: | --: |
| $2$ | $-4.7001$ | $-0.4544$ | $-0.4246$ |
| $1$ | $-4.4653$ | $-0.2195$ | $-0.2123$ |
| $0.5$ | $-4.3536$ | $-0.1079$ | $-0.1061$ |
| $0.25$ | $-4.2992$ | $-0.0535$ | $-0.0531$ |

Halving the step halves the error.

## The estimate is late

There is another way to read the same error. The slope between $x-h$ and $x$ is a very good estimate of the derivative in the *middle* of that interval, at $x-\frac h2$, because there the two points are placed symmetrically. The backward difference is a [central difference](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/central_difference.md) at the wrong time.

For the coffee, the exact rate at $t=4.5$ is $-4.4634$. The estimate $-4.4653$, which was $0.22$ away from the rate at $t=5$, is only $0.002$ away from the rate half a minute earlier.

For a sine wave the statement can be made exact. Using $\sin A-\sin B=2\cos\frac{A+B}{2}\sin\frac{A-B}{2}$,

```math
\frac{\sin x-\sin(x-h)}{h}=\frac{\sin(h/2)}{h/2}\,\cos\!\left(x-\frac h2\right).
```

The true derivative is $\cos x$. The backward difference returns the same wave, delayed by $h/2$ and slightly flattened.

![Backward difference of a sine is the cosine shifted right by half a step](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/3_differentiation/resources/plots/backward_difference_delay.svg)

With $h=1$ the peaks lose only 4% of their height, but the whole curve runs half a unit behind. For a controller that must react to the current rate of change, this delay often matters more than the size of the error.

## When the readings are coarse

It is tempting to log faster and shrink $h$. Suppose the thermometer displays one decimal, so that every reading is off by up to $\delta=0.05$ degrees. Between $t=4.99$ and $t=5$ the coffee cools from $62.4996$ to $62.4571$, but the display shows $62.5$ both times. The backward difference reports

$$
\frac{62.5-62.5}{0.01}=0.
$$

The coffee has apparently stopped cooling. With $h=0.01$ the smallest change the display can show is $0.1$ degrees, which corresponds to $10$ degrees per minute, so the estimate can only be $0$ or $-10$ here.

![Cooling rates from a thermometer with one decimal: two absurd levels at h = 0.01, a close match at h = 0.7](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/3_differentiation/resources/plots/backward_difference_rounded_sensor.svg)

In the left panel no estimate comes near the blue curve. The middle panel still shows steps of one degree per minute. On the right, with $h=0.7$, the estimates follow the curve, slightly low because of the half-step delay.

That value was not guessed. The total error is at most

$$
\frac{M}{2}h+\frac{2\delta}{h},
$$

where $M$ bounds $|f''|$: the first term is the truncation error and the second is the effect of two readings, each wrong by $\delta$. Setting the derivative with respect to $h$ to zero gives $h_{\text{best}}=2\sqrt{\delta/M}$. Here

$$
h_{\text{best}}=2\sqrt{\frac{0.05}{0.4246}}=0.69\ \text{min}.
$$

For a formula evaluated in double precision, $\delta$ is about $10^{-16}$ and the same balance gives $h$ near $10^{-8}$.

## Using one more past value

If two earlier values are stored, their curvature errors can be made to cancel. We look for weights so that

$$
\frac{a f(x)+b f(x-h)+c f(x-2h)}{h}\approx f'(x).
$$

Insert the expansions $f(x-h)=f-hf'+\frac{h^2}{2}f''-\cdots$ and $f(x-2h)=f-2hf'+2h^2f''-\cdots$ and collect terms. Three conditions must hold:

```math
\begin{aligned}
a+b+c&=0 &&\text{(no multiple of } f \text{ remains)},\\
-b-2c&=1 &&\text{(exactly one } f' \text{)},\\
\tfrac12b+2c&=0 &&\text{(the curvature cancels)}.
\end{aligned}
```

The last line gives $b=-4c$. The second becomes $4c-2c=1$, so $c=\frac12$, $b=-2$, and $a=\frac32$:

$$
f'(x)=\frac{3f(x)-4f(x-h)+f(x-2h)}{2h}+\frac{h^2}{3}f'''(x)+O(h^3).
$$

The remainder is what must be added to the formula to get the derivative; the formula's own error is $-\frac{h^2}{3}f'''$. With $h=1$ and $T(3)=71.8573$,

$$
\frac{3(62.4571)-4(66.9224)+71.8573}{2}=-4.2304.
$$

The error drops from $-0.2195$ to $+0.0153$, about 14 times smaller, for the price of remembering one more number.

This is also the right repair at the end of a table. The [forward difference note](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/forward_difference.md) uses a falling object with $s=4.9,\ 11.1,\ 19.6$ metres at $t=1.0,\ 1.5,\ 2.0$ seconds. At the last sample the plain backward difference gives $(19.6-11.1)/0.5=17.0$ m/s. The three-point formula gives $3(19.6)-4(11.1)+4.9=19.3$ m/s, close to the true $9.8\times2=19.6$.

## Why solvers for stiff equations look backward

The backward difference has a second career in differential equations. Take $y'=-50y$ with $y(0)=1$, whose solution decays almost at once, and use a step $h=0.1$. Replacing $y'$ by a forward difference at the *old* time gives [Euler's method](https://github.com/djeada/Numerical-Methods/blob/master/notes/7_ordinary_differential_equations/eulers_method.md):

```math
\frac{y_{n+1}-y_n}{h}=-50y_n\quad\Longrightarrow\quad y_{n+1}=(1-5)\,y_n=-4y_n.
```

After three steps $y=-64$: the numerical solution explodes. Replacing $y'$ by a backward difference at the *new* time gives

$$
\frac{y_{n+1}-y_n}{h}=-50y_{n+1}\quad\Longrightarrow\quad y_{n+1}=\frac{y_n}{1+5}=\frac{y_n}{6}.
$$

After three steps $y=1/216\approx0.0046$. It is not very accurate, since the true value is about $3\times10^{-7}$, but it decays as it should. This is the implicit, or backward, Euler method, and the three-point formula above leads in the same way to the widely used BDF2 method.

## In code

```python
def backward_difference(f, x, h=1e-5):
    x = np.float64(1) * x
    x_behind = x - h
    step = x - x_behind
    if np.any(step == 0):
        raise ValueError(f"The step h = {h} is lost in x - h. Use a larger h.")
    return (f(x) - f(x_behind)) / step
```

The code divides by the distance between the two points as they are stored, because $x-h$ is rounded. The [forward difference note](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/forward_difference.md) shows with numbers why this matters for large $x$.

The function takes a callable, not a table. For samples, apply the formula to the array directly, for example `(s[-1] - s[-2]) / dt`. The default $h=10^{-5}$ suits smooth formulas of moderate size; for measured data choose the step from the noise, as above. `backward_difference_gradient` moves one coordinate back at a time to estimate a gradient, with $n+1$ function values in $n$ dimensions.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/3_derivatives/backward_difference/implementation/backward_difference.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/3_derivatives/backward_difference/examples/example.ipynb)

## When to use it

Use a backward difference for live data and at the right end of an interval. Prefer the three-point version when you have two past values and little noise. If the data are already recorded and you can look at both sides, a central difference is more accurate and has no delay.

At the left end of the data it cannot be used, because $f(x-h)$ is missing. At a corner it reports only the slope on the left: for $|x|$ at $x=0$ it returns $-1$ for every $h$ while the forward difference returns $+1$. Comparing the two is a cheap test for a corner.
