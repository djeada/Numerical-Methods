# Integration in Calculus

Integration adds up a quantity that keeps changing. Speed integrated over time gives distance, power integrated over time gives energy, and a probability density integrated over a range gives the chance of landing in it. For a graph, the integral is the area between the curve and the axis, counted as negative where the curve is below. Over one full wave the integral of $\sin x$ is therefore $0$, although the area enclosed is $4$.

Calculus courses find integrals by finding antiderivatives. That works less often than the exercises suggest. The bell curve $e^{-x^2}$ has no antiderivative that can be written with elementary functions, and a table of measurements has no formula to begin with. Numerical integration, also called *quadrature*, needs neither. It needs only values of $f$ at some points, and it returns

```math
\int_a^b f(x)\,dx\approx\sum_i w_if(x_i),
```

a weighted sum. The methods in this chapter differ only in where they put the points $x_i$ and how they choose the weights $w_i$.

## One integral, four methods

The simple rules share a plan. An integral over a long interval is the sum of integrals over its pieces, so cut $[a,b]$ into $n$ pieces of width $h=(b-a)/n$, replace the curve on each piece by something easy to integrate, and add up. Monte Carlo skips the pieces altogether. Here are all four on

$$
I=\int_0^1e^{-x^2}dx=0.746824\ldots
$$

![Rectangles, trapezoids, a parabola and random samples approximating the bell curve between 0 and 1](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/integration_introduction_methods.svg)

- The [midpoint rule](https://github.com/djeada/Numerical-Methods/blob/master/notes/4_integration/midpoint_rule.md) uses a flat top at the height of the panel's centre.
- The [trapezoidal rule](https://github.com/djeada/Numerical-Methods/blob/master/notes/4_integration/trapezoidal_rule.md) joins neighbouring samples with straight lines.
- [Simpson's rule](https://github.com/djeada/Numerical-Methods/blob/master/notes/4_integration/simpsons_rule.md) puts a parabola through each group of three samples.
- [Monte Carlo integration](https://github.com/djeada/Numerical-Methods/blob/master/notes/4_integration/monte_carlo.md) averages the heights at random points and multiplies by the width of the interval.

In the picture the parabola does not look much better than the trapezoids. Its excess on one side cancels its deficit on the other, and its three samples already give $0.7472$. The trapezoidal rule gets $0.7314$ from the same three.

With a slightly larger budget, $n=4$ for the grid rules and five random points for Monte Carlo:

| Method | evaluations | result | error $I-\text{result}$ |
| --- | --: | --: | --: |
| Midpoint | $4$ | $0.748747$ | $-0.001923$ |
| Trapezoidal | $5$ | $0.742984$ | $+0.003840$ |
| Simpson | $5$ | $0.746855$ | $-0.000031$ |
| Monte Carlo (seed 0) | $5$ | $0.822094$ | $-0.075270$ |

The midpoint error is half the trapezoidal error and has the opposite sign. That is typical, and Simpson's rule is built on it: two parts midpoint and one part trapezoid cancel each other's mistakes. Monte Carlo is far behind, and its typical error with five samples, $0.090$, shows that this was not bad luck.

## What more work buys

The error at one value of $n$ matters less than how fast it falls when $n$ grows. A rule has *order* $p$ if its error is proportional to $h^p$, so that doubling the work divides the error by $2^p$.

![Error against number of evaluations for the four methods on logarithmic axes](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/integration_introduction_convergence.svg)

On logarithmic axes the order is the steepness of the line. Midpoint and trapezoid descend together, Simpson twice as steeply, and Monte Carlo barely descends. For an error below $10^{-6}$ on this integral, Simpson needs $11$ evaluations, midpoint $176$, trapezoid $249$, and Monte Carlo about forty billion.

| Method | error for smooth $f$ | doubling the work divides the error by | what it needs |
| --- | --- | --: | --- |
| Midpoint | $O(h^2)$ | $4$ | continuous $f''$ |
| Trapezoidal | $O(h^2)$ | $4$ | continuous $f''$ |
| Simpson | $O(h^4)$ | $16$ | continuous $f^{(4)}$, even $n$ |
| Monte Carlo | $O(N^{-1/2})$ typically | $1.4$ | finite variance |

Why keep Monte Carlo, then? Because in $d$ dimensions a grid with $n$ points per axis has $n^d$ points, and $N$ evaluations give an error of only $O(N^{-2/d})$ for the second-order rules. The Monte Carlo rate does not change with $d$. Above roughly four dimensions the slowest method on this plot overtakes the midpoint and trapezoidal rules, and above eight its rate beats Simpson's.

## The integrand has a say

The orders in the table are promises made to smooth functions. The next plot applies Simpson's rule, unchanged, to four different integrands.

![Simpson's rule converges with order four for a smooth function and with lower orders for a corner, an infinite slope and a jump](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/integration_introduction_smoothness.svg)

Only the smooth function gets the advertised order four. A corner reduces it to two, the infinite slope of $\sqrt x$ at $0$ to three halves, and a jump to one, with an error that also hops about depending on where the jump falls between grid points. A single bad point is enough.

This suggests what to do about trouble. Split the interval at corners and jumps, so that each piece is smooth. Remove an endpoint singularity by a change of variable; for example, $x=u^2$ turns $\int_0^1\sqrt x\thinspace dx$ into $\int_0^12u^2\thinspace du$. Map an infinite interval onto a finite one, or cut it off where the remainder is negligible. Such preparation usually helps far more than a finer grid.

One integrand does much better than promised: for a smooth periodic function over a full period, the humble trapezoidal rule converges faster than any power of $h$. Its note explains why.

## Knowing the error without knowing the answer

Refining the grid tells you how accurate you are. If the error behaves like $ch^p$, then halving $h$ divides it by $2^p$, and a little algebra gives

$$
I-Q_{h/2}\approx\frac{Q_{h/2}-Q_h}{2^p-1},
$$

where $Q_h$ is the result with step $h$. In our example the trapezoidal rule gives $T_4=0.742984$ and $T_8=0.745866$. With $p=2$ the estimated error of $T_8$ is $(0.745866-0.742984)/3=0.000961$. The true error is $0.000959$.

A third grid checks the assumption itself. The ratio of successive changes should be near $2^p$, and here

$$
\frac{T_4-T_2}{T_8-T_4}=\frac{0.742984-0.731370}{0.745866-0.742984}=4.03,
$$

as expected for order two. For Simpson's rule on $\sqrt x$ the same test with $n=4,8,16$ gives $2.83$ rather than $16$, a clear sign that something is not smooth.

No test of this kind is foolproof. If every sample misses a narrow peak, all the grids agree with each other and all are wrong. Plot the function first whenever you can.

## Choosing a method

| What you have | What to use |
| --- | --- |
| A table of measurements | Trapezoidal rule; it copes with uneven spacing and does not amplify noise |
| A smooth function you can evaluate anywhere | Simpson's rule, with a second grid to estimate the error |
| A smooth periodic function over full periods | Trapezoidal rule |
| A function that is infinite or undefined at an endpoint | Midpoint rule, preferably after a change of variable |
| More than about four dimensions, or a complicated region | Monte Carlo |

For everyday work in one dimension, `scipy.integrate.quad` does more than any of these. It places its points more cleverly (Gaussian quadrature), refines where needed, and returns an error estimate. On $\int_0^1e^{-x^2}dx$ it uses $21$ evaluations and is right to about $15$ digits. The simple rules are still worth knowing, because they show what such a routine is doing, when to distrust it, and what to use when all you have is a table.
