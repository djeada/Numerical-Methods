# Golden Ratio Search

A root can be trapped between two points, because the sign of $f$ tells you which side you are on. A minimum cannot. Knowing the heights at two points says nothing about where the valley floor lies between them. You need two points *inside* the interval, and by comparing them you can discard one end.

Golden ratio search, also called golden-section search, places those two inner points so that one of them can be used again in the next, smaller interval. After the start, each step costs one evaluation. No derivative is needed. This makes it the counterpart of [bisection](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/bisection_method.md) for minimization in one variable.

## Which end can go?

Assume $f$ is **unimodal** on $[a,b]$: it falls strictly until its minimizer $x^\ast$ and rises strictly afterwards. Take two inner points $x_1<x_2$.

- If $f(x_1)<f(x_2)$, the minimizer cannot lie to the right of $x_2$, for then $f$ would still be falling from $x_1$ to $x_2$. Keep $[a,x_2]$.
- If $f(x_1)>f(x_2)$, the mirrored argument rules out everything left of $x_1$. Keep $[x_1,b]$.

This works for any two inner points. The question is where to put them.

## Where the golden ratio comes from

Scale the interval to $[0,1]$. We make two reasonable demands.

**Symmetry.** We do not know which end will be discarded, so neither should be favoured. Put the points at $1-\rho$ and $\rho$, with $\frac12<\rho<1$. Whichever end goes, a piece of length $\rho$ remains.

**Reuse.** Suppose the right end is discarded and $[0,\rho]$ remains. The old point $1-\rho$ is still inside, and its value is known. We want it to serve as one of the two inner points of the new interval, whose proper positions are $\rho(1-\rho)$ and $\rho\cdot\rho$. The first is smaller than $1-\rho$, so it must be the second:

$$
1-\rho=\rho^2\quad\Longrightarrow\quad\rho^2+\rho-1=0\quad\Longrightarrow\quad\rho=\frac{\sqrt5-1}{2}\approx0.618.
$$

This is $1/\varphi$, the reciprocal of the golden ratio $\varphi=\frac{1+\sqrt5}{2}\approx1.618$. By symmetry the same $\rho$ works if the left end is discarded. On a general interval the points are

$$
x_1=b-\rho(b-a),\qquad x_2=a+\rho(b-a).
$$

So the golden ratio is not there for its beauty. It is the only spacing that is symmetric and lets every old point be used again. Each evaluation shrinks the interval by the factor $0.618$. Splitting into equal thirds would shrink it by $\frac23$ but need two new evaluations, which is a factor of only $\sqrt{2/3}=0.816$ per evaluation.

## Worked example: the thriftiest can

A closed cylindrical can must hold $330\ \text{cm}^3$. Which radius uses the least metal? A can of radius $r$ and height $H$ has volume $\pi r^2H=330$, so $H=330/(\pi r^2)$, and its surface is

$$
A(r)=2\pi r^2+2\pi rH=2\pi r^2+\frac{660}{r}.
$$

A narrow can is all wall, a wide one is all lid, and the best lies somewhere between. Search on $[2,7]$.

**Step 1.** The interval has length $5$, and $5\rho=3.0902$. The inner points are $x_1=7-3.0902=3.9098$ and $x_2=2+3.0902=5.0902$, with $A(x_1)=264.85$ and $A(x_2)=292.46$. The left point is lower, so the right end goes and $[2,\thinspace5.0902]$ remains.

**Step 2.** The new length is $3.0902$. The new $x_2$ should be at $2+0.618\cdot3.0902=3.9098$, which is the point we already have. Only $x_1=3.1803$ is new, with $A=271.08$. This time the right point is lower, so $[3.1803,\thinspace5.0902]$ remains.

| step | interval | $x_1$ | $x_2$ | $A(x_1)$ | $A(x_2)$ | length |
| --: | :-- | --: | --: | --: | --: | --: |
| 1 | $[2.0000,\thinspace7.0000]$ | $3.9098$ | $5.0902$ | $264.85$ | $292.46$ | $5.0000$ |
| 2 | $[2.0000,\thinspace5.0902]$ | $3.1803$ | $3.9098$ | $271.08$ | $264.85$ | $3.0902$ |
| 3 | $[3.1803,\thinspace5.0902]$ | $3.9098$ | $4.3607$ | $264.85$ | $270.83$ | $1.9098$ |
| 4 | $[3.1803,\thinspace4.3607]$ | $3.6312$ | $3.9098$ | $264.61$ | $264.85$ | $1.1803$ |
| 5 | $[3.1803,\thinspace3.9098]$ | $3.4590$ | $3.6312$ | $265.98$ | $264.61$ | $0.7295$ |

![The area curve with numbered evaluations, and below it the shrinking intervals with one reused and one new point in each](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/golden_brackets.svg)

In the lower panel each interval has one filled dot, just evaluated, and one open dot inherited from the row above. The dashed line marks the exact answer.

That answer can be found by calculus here. Setting $A'(r)=4\pi r-660/r^2$ to zero gives $r^3=330/(2\pi)$, so $r^\ast=3.7449$ cm and $A(r^\ast)=264.36\ \text{cm}^2$. The height is then $7.49$ cm, exactly twice the radius: the thriftiest can is as tall as it is wide.

## How many steps?

After $n$ reductions the interval has length $\rho^nL$, where $L=b-a$, and its midpoint is within half of that from $x^\ast$. The repository code stops when the length is below `tol`, so it needs

$$
n>\frac{\ln(L/\text{tol})}{\ln\varphi}.
$$

For the can with `tol=1e-4` this is $\ln(50000)/\ln 1.618=22.5$, so 23 reductions. They cost 24 evaluations: two at the start and one for every further reduction but the last. Splitting into thirds would need 27 steps and 54 evaluations. The returned radius is off by $2.3\times10^{-5}$.

## Why the last digits are out of reach

Ask for `tol=1e-8` and the answer is off by about $10^{-8}$. Ask for `tol=1e-10`, a hundred times more, and it is still off by about $10^{-8}$. The method has hit a wall that no amount of iteration removes.

Near the minimum the curve is flat. Taylor's theorem, with $A'(r^\ast)=0$, says that a displacement $\delta$ changes the height by only

```math
A(r^*+\delta)-A(r^*)\approx\tfrac12A''(r^*)\,\delta^2.
```

A computer cannot see this change once it is smaller than the spacing of floating-point numbers near $A(r^\ast)$, which is about $\epsilon\lvert A(r^\ast)\rvert$ with $\epsilon=2.2\times10^{-16}$. Setting the two equal gives the smallest visible displacement:

```math
\delta\approx\sqrt{\frac{2\epsilon\,\lvert A(r^*)\rvert}{A''(r^*)}}.
```

Here $A''(r^\ast)=12\pi=37.7$, and $\delta\approx5.6\times10^{-8}$. Halving the number of digits is the price of comparing heights at the bottom of a bowl.

![Left: computed areas near the minimum form a staircase around the smooth parabola. Right: the interval keeps shrinking while the error levels off near 1e-8](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/golden_accuracy_floor.svg)

On the left, the smooth parabola and what the computer sees of it. Within about $5\times10^{-8}$ of the minimum there are only a couple of distinct heights, and comparing them is a matter of luck. On the right, the search has been given a tolerance far below that. The interval shrinks obediently, but the error stalls near $10^{-8}$: from there on the method is discarding ends on the strength of rounding noise. (The dashed line drops faster at the end because equal heights allow both ends to be discarded at once, as explained below.) A tolerance below $\sqrt\epsilon$ times the size of $x$ is therefore wasted. If you need more digits and have a derivative, solve $f'(x)=0$ with a root finder, because a sign change is sharp where a minimum is flat.

## When there is more than one valley

The argument for discarding an end used unimodality. Without it, the method still runs, and still returns something. Take $f(x)=\sin x+\sin2x+\sin3x$ on $[-2,4]$.

![A curve with several valleys; the first comparison discards the region holding the deepest one](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/golden_multimodal.svg)

The first two points are $x_1=0.29$ and $x_2=1.71$. The second is lower, so everything left of $0.29$ is discarded, including the deepest valley at $-0.667$ with height $-2.50$. The search ends in a shallow one at $1.815$ with height $-0.24$. Nothing signals the mistake. Plot the function or sample it coarsely first, and search only around the lowest sample.

## In code

```python
if b - a <= tol:
    return (a + b) / 2
if c is None:
    c = b - (b - a) / gr
    fc = f(c)
if d is None:
    d = a + (b - a) / gr
    fd = f(d)
if fc < fd:
    # Minimum in [a, d]: old c becomes the new d.
    b, d, fd, c = d, c, fc, None
elif fc > fd:
    # Minimum in [c, b]: old d becomes the new c.
    a, c, fc, d = c, d, fd, None
elif fc == fd:
    # Minimum in [c, d]: no old point is left inside.
    a, b, c, d = c, d, None, None
```

Here `c` and `d` are our $x_1$ and $x_2$, and `gr` is $\varphi$. The value `None` marks a point that has to be evaluated, so the line `b, d, fd, c = d, c, fc, None` is the reuse we designed for: the old $x_1$ becomes the new $x_2$ together with its value, and only $x_1$ is new. To find a maximum, pass $-f$.

The last branch deserves attention. For a strictly unimodal function, two equal heights mean that the minimizer lies *between* the two points, and both ends can go. Neither inner point survives inside the new interval, so this step costs two evaluations. Exact ties are rare for smooth functions until the rounding floor is reached, but common when the values are coarse. If the can's area is rounded to whole square centimetres, the fourth comparison is a tie at $265$. The search goes on inside $[3.6312,\thinspace3.9098]$ and ends at $3.77$. That is not $3.7449$, but it cannot be blamed on the method: every radius between $3.66$ and $3.83$ has the rounded area $264$, and all of them are equally good.

A tie on a flat *shelf*, with the valley off to one side, is a different matter. There the function is not strictly unimodal, the comparison carries no information, and the search may settle on the shelf.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/1_root_and_extrema_finding/golden_ratio_search/implementation/golden_ratio_search.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/1_root_and_extrema_finding/golden_ratio_search/examples/example.ipynb)

## When to use it

Use golden ratio search for a function of one variable with a single valley, when derivatives are unavailable or unreliable and a guaranteed rate matters more than raw speed. Tuning one parameter of an experiment is typical, and so is choosing a step length inside a larger optimizer.

If $f$ is smooth, Brent's minimizer (`scipy.optimize.minimize_scalar`) is usually quicker, since it fits parabolas and falls back on golden steps when they misbehave. If a derivative is available, [root finding](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/root_finding.md) on $f'$ is faster and more accurate. With several variables, turn to [gradient descent](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/gradient_descent.md) and the methods of the [optimization chapter](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/optimization.md).
