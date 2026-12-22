# Differentiation in Calculus

A derivative answers the question "how fast is this changing right now?" The speed of a car, the rate at which a drug leaves the blood, the direction in which a cost function falls most steeply: all are derivatives. Calculus gives rules for finding them when there is a formula to work on. Often there is none. There is a table of measurements, or a simulation that returns a number for each input but cannot be differentiated on paper.

Numerical differentiation handles those cases. It replaces the derivative by an ordinary slope between nearby points. This page compares the basic ways of doing that on one problem, shows what each costs, and points to the note that derives it.

## From a limit to a slope

The derivative of $f$ at $x$ is defined as

$$
f'(x)=\lim_{h\to 0}\frac{f(x+h)-f(x)}{h},
$$

provided the limit exists, is finite, and is the same from both sides. Geometrically it is the slope of the tangent to the graph. It also predicts the effect of a small change, $f(x+h)\approx f(x)+hf'(x)$, which is why derivatives appear wherever something is linearized.

A computer cannot let $h$ go to zero. It has to stop at some finite step, and once we accept that, there is a choice to make: which nearby points should the slope pass through?

| Method | Formula | Error for small $h$ | Order |
| --- | --- | --- | --: |
| [Forward](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/forward_difference.md) | $\dfrac{f(x+h)-f(x)}{h}$ | $+\frac{h}{2}f''(x)$ | 1 |
| [Backward](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/backward_difference.md) | $\dfrac{f(x)-f(x-h)}{h}$ | $-\frac{h}{2}f''(x)$ | 1 |
| [Central](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/central_difference.md) | $\dfrac{f(x+h)-f(x-h)}{2h}$ | $+\frac{h^2}{6}f'''(x)$ | 2 |

The *order* is the power of $h$ in the error. Halving the step divides a first-order error by about 2 and a second-order error by about 4. These error terms come from the [Taylor expansion](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/taylor_series.md) of $f$ around $x$, which is the tool behind everything in this chapter. They require $f$ to be smooth enough near $x$: two continuous derivatives for the one-sided formulas and three for the central one.

## One problem, three answers

After a tablet is swallowed, suppose the concentration of a drug in the blood, in mg/l, follows

```math
c(t)=10\,t\,e^{-t/2},
```

with $t$ in hours. How fast is it rising after one hour? Because this example has a formula, we can compute the exact answer and use it as a referee:

$$
c'(t)=10e^{-t/2}\left(1-\frac t2\right),\qquad c'(1)=5e^{-1/2}=3.0327.
$$

Now pretend that we only have three blood samples taken half an hour apart:

| $t$ (h) | $0.5$ | $1.0$ | $1.5$ |
| --- | --: | --: | --: |
| $c$ (mg/l) | $3.8940$ | $6.0653$ | $7.0855$ |

The three formulas with $h=0.5$ give

```math
\begin{aligned}
\text{backward:}\quad&\frac{6.0653-3.8940}{0.5}=4.3426,\\
\text{forward:}\quad&\frac{7.0855-6.0653}{0.5}=2.0404,\\
\text{central:}\quad&\frac{7.0855-3.8940}{1.0}=3.1915.
\end{aligned}
```

![Backward, central and forward secants through the concentration curve at t = 1, compared with the tangent](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/3_differentiation/resources/plots/differentiation_three_secants.svg)

Compare each orange line with the dashed tangent. The curve is flattening out, so looking back sees a slope that is too steep and looking ahead sees one that is too shallow. The central line does not even pass through the point at $t=1$, yet its direction is much closer to the tangent. The two one-sided mistakes have opposite signs and nearly cancel.

Taking smaller steps confirms the orders in the table. The last two rows are improved formulas, derived in the notes on forward and central differences.

| Signed error at $t=1$ | $h=0.5$ | $h=0.25$ | $h=0.125$ | Last reduction |
| --- | --: | --: | --: | --: |
| Forward | $-0.9923$ | $-0.5308$ | $-0.2747$ | $1.93$ |
| Backward | $+1.3100$ | $+0.6099$ | $+0.2944$ | $2.07$ |
| Central | $+0.1588$ | $+0.0395$ | $+0.0099$ | $4.00$ |
| Three-point forward | $-0.2442$ | $-0.0693$ | $-0.0185$ | $3.75$ |
| Richardson | $-2.2\times10^{-4}$ | $-1.4\times10^{-5}$ | $-8.7\times10^{-7}$ | $16.0$ |

This table is also a debugging tool. If you halve $h$ and the error does not shrink by the expected factor, then either the code has a mistake, the function is not smooth, or something other than the step is controlling the error.

## The step cannot be too small

That "something other" is usually rounding. When $h$ is tiny, the two function values agree in almost all their digits, and the subtraction leaves mostly noise, which is then divided by a tiny number. If each value of $f$ can be wrong by $\delta$, the slope can be wrong by $2\delta/h$ for a one-sided formula and $\delta/h$ for the central one.

![Error against step for forward, three-point, central and Richardson formulas; each has a minimum at a different step](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/3_differentiation/resources/plots/differentiation_error_comparison.svg)

Follow each colour from right to left. The straight descending parts are the formula's error, and they get steeper as the order rises. On the left all four methods climb the same ragged slope, which belongs to the arithmetic and not to any method. What the order buys is a lower turning point: the forward difference bottoms out near $10^{-8}$, the second-order formulas near $10^{-11}$, and Richardson's fourth-order formula reaches about $10^{-13}$. It gets there with a *larger* step, around $10^{-3}$.

As a rule of thumb, in double precision with $x$, $f$ and its derivatives of size about one, use $h\approx10^{-8}$ for one-sided differences and $h\approx10^{-5}$ for central ones.

## Measured data

With real data the noise is far larger than rounding, and the same balance dominates everything. Sample the concentration every $0.1$ hours and add a random error of at most $0.05$ mg/l to each reading, less than one percent of the peak.

![Derivative of noisy samples: scattered with a short step, smoother with a wide step or a local cubic fit](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/3_differentiation/resources/plots/differentiation_noisy_samples.svg)

On the left, the central difference uses neighbouring samples and noise alone can move an estimate by $\delta/h=0.05/0.1=0.5$, on a curve whose lowest value is $-1.35$. Its typical (root-mean-square) error is $0.18$. In the middle, the same formula with $h=0.5$ skips over samples and brings that down to $0.080$. On the right, a cubic is fitted by least squares to each window of 15 consecutive samples and the cubic is differentiated, for an error of $0.043$. The fit wins because it averages 15 readings where a difference uses two.

The lesson is that a noisy derivative is not repaired by a shorter step. Widen the step, or [fit a smooth curve](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/least_squares.md) and differentiate that.

## Choosing a method

| Situation | Reasonable choice |
| --- | --- |
| Samples on both sides of the point | Central difference |
| Left end of a table, nothing earlier | Forward, or its three-point version |
| Right end of a table, or live data | Backward, or its three-point version |
| Unequal spacing | [Weighted three-point formula](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/central_difference.md) |
| Smooth function, high accuracy needed | Richardson extrapolation |
| Noisy data | Wider step, or a local fit |
| Gradient in $n$ variables | Forward ($n+1$ evaluations) or central ($2n$) |

If you own the source code of $f$, consider not using differences at all. Automatic differentiation applies the chain rule to each operation of the program and has no step size. Another trick works for functions that accept complex numbers: from $f(x+ih)=f(x)+ihf'(x)+O(h^2)$ we get

```math
f'(x)\approx\frac{\mathrm{Im}\,f(x+ih)}{h}.
```

Nothing is subtracted, so $h$ can be absurdly small. With $h=10^{-20}$ it reproduces $c'(1)$ with an error of about $4\times10^{-16}$, the limit of double precision. Finite differences remain the tool for tables, for black-box programs, and for checking derivatives obtained some other way.

No formula can supply a derivative that does not exist. At a corner or a jump every difference still returns a number, and nothing in that number warns you. Plot the data, try two or three step sizes, and trust the result only when they agree.
