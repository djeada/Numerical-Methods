# Interpolation

You know a quantity at a handful of places and need it somewhere in between: a boiling point between two rows of a table, a position between two GPS fixes, the result of a simulation too expensive to run again. Interpolation builds a function that passes *exactly* through the known values and reads the missing one from it.

Exactness is the defining feature, and also the first thing to question. If the values carry noticeable errors, a curve through every point reproduces those errors. In that case you want [regression](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/regression.md), which is allowed to miss. Interpolation is for values you trust.

This note is a map. It runs the main methods on the same problems, shows where each one shines or fails, and points to the notes that derive them.

## The data do not decide

Take three points, $(0,1)$, $(1,3)$ and $(2,2)$, and ask for the value at $1.5$.

![Four interpolants through the same three points](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/interpolation_four_answers.svg)

| method | value at $1.5$ | assumption between the points |
| --- | --: | --- |
| [piecewise linear](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/linear_interpolation.md) | $2.5000$ | it does not bend |
| [natural cubic spline](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/cubic_spline_interpolation.md) | $2.7813$ | it bends as little as possible while staying smooth |
| [Gaussian RBF](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/gaussian_interpolation.md), $\varepsilon=0.8$ | $2.8599$ | it is a sum of bells of one width |
| polynomial ([Lagrange](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/lagrange_polynomial_interpolation.md), [Newton](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/newton_polynomial.md)) | $2.8750$ | it is one parabola |

All four match the data perfectly, and none of them is wrong. The points alone cannot tell us what happens between them. Choosing a method means choosing an assumption, so the useful question is always: what do I know about the function?

Lagrange and Newton share a row because they are two ways of writing the *same* polynomial. Exactly one polynomial of degree at most $n$ passes through $n+1$ points. The two forms differ in how conveniently they are built and evaluated, not in the curve.

## A race on two functions

To measure accuracy we need functions whose values we know everywhere. Here each method interpolates equally spaced samples on $[-1,1]$. For the Gaussian the shape parameter is set to $0.8$ divided by the spacing.

![Largest error against number of nodes for a very smooth and a harder function](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/interpolation_error_comparison.svg)

With $21$ nodes the largest errors are:

| method | $e^x\sin3x$ | $1/(1+25x^2)$ |
| --- | --: | --: |
| piecewise linear | $2.8\times10^{-2}$ | $4.2\times10^{-2}$ |
| natural cubic spline | $9.6\times10^{-3}$ | $3.2\times10^{-3}$ |
| Gaussian RBF | $3.4\times10^{-2}$ | $1.5\times10^{-3}$ |
| polynomial | about $10^{-12}$ | $60$ |

The polynomial is the best method and the worst method in the same table. For the first function its red line plunges to $10^{-12}$ before rounding errors turn it around. For the second, just as smooth to the eye, more points make it steadily worse. The error formula

```math
f(x)-p_n(x)=\frac{f^{(n+1)}(\xi)}{(n+1)!}\,(x-x_0)(x-x_1)\cdots(x-x_n)
```

explains both. The high derivatives of $e^x\sin3x$ stay modest and the factorial wins. Those of $1/(1+25x^2)$ outgrow the factorial, and the product of distances is large near the ends of an equally spaced grid. With [Chebyshev nodes](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/lagrange_polynomial_interpolation.md) the polynomial converges for both.

The other three improve slowly but reliably on both functions. For linear interpolation the error shrinks like $h^2$, where $h$ is the spacing. A cubic spline reaches $h^4$ in the interior, but the natural end conditions limit it to $h^2$ near the ends, which is what the left panel shows. The Gaussian line flattens out because its bells shrink together with the spacing. Holding their width fixed gives far better accuracy for smooth functions, at the price of a nearly singular matrix.

## What if one value is wrong?

Accuracy is one side of the story. The other is sensitivity. Take eleven nodes and raise only the middle value by $0.1$. How does the curve change?

![Response of four interpolants to raising a single value by 0.1](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/interpolation_one_bad_value.svg)

Linear interpolation reacts only in the two intervals next to the bad point: it is *local*. The spline and the Gaussian react everywhere in principle, but the effect dies out quickly. Beyond two intervals it is at most $0.004$ for the spline and $0.009$ for the Gaussian. The polynomial is *global* in the worst sense. Its largest change, $0.61$, is six times the original error and appears at the far ends of the interval, where nobody would look for the cause.

This amplification belongs to the polynomial and its nodes, not to the computer. Even exact arithmetic would show it.

## Cost

For $N$ nodes:

| method | preparation | one evaluation | smoothness |
| --- | --: | --: | --- |
| piecewise linear | none | $O(\log N)$ | continuous, with corners |
| cubic spline | $O(N)$ | $O(\log N)$ | two continuous derivatives |
| Newton form | $O(N^2)$ | $O(N)$ | polynomial |
| Lagrange, barycentric | $O(N^2)$ | $O(N)$ | polynomial |
| Gaussian RBF | $O(N^3)$ | $O(N)$ | all derivatives |
| thin-plate spline | $O(N^3)$ | $O(N)$ | smooth except for $\ln r$ curvature at the sites |

The logarithm is the binary search for the right interval. For a few hundred nodes every entry is negligible on a modern computer. For a million nodes only the first two rows are practical without further tricks.

## Choosing a method

For accurate samples of a smooth function of one variable, start with a [cubic spline](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/cubic_spline_interpolation.md). It is accurate, fast and stable, and there is nothing to tune. Depart from it for a reason, and these are the usual ones:

| situation | choice |
| --- | --- |
| the result must stay between neighbouring values | linear interpolation, or a monotone cubic such as SciPy's `PchipInterpolator` |
| you may choose where to sample a smooth function | a polynomial at Chebyshev nodes |
| points arrive one at a time, or you want a running error estimate | the Newton form |
| points are scattered in the plane | a [thin-plate spline](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/thin_plate_spline_interpolation.md) |
| points are scattered in several dimensions and the function is smooth | Gaussian RBFs, with a carefully chosen width |

A spline can overshoot next to a jump, which is why the first row exists. The second row deserves more use than it gets: for smooth functions, no other method in this chapter extracts as much accuracy from each sample. The thin-plate spline in the fourth row carries the least-bending idea of the cubic spline over to surfaces.

## Outside the data

Everything above concerns queries *between* the nodes. Beyond the last node the data push on the curve from one side only, and the method's assumption takes over completely. Continue the first example to $x=2.5$: the parabola says $0.375$ and the Gaussian $1.065$. A step of half an interval beyond the data has already separated two methods that agreed to within $0.02$ at $x=1.5$.

Libraries also disagree on what to do there. `np.interp` holds the end value, SciPy's `CubicSpline` continues the last cubic, and the repository's linear and spline functions raise an error. Decide on a policy and make it explicit.

Before trusting an interpolant, plot it on a grid much finer than the data. Oscillations, overshoot and mistyped values are obvious to the eye, and a check at the nodes will never reveal them, because at the nodes every interpolant is perfect.
