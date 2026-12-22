# Linear Interpolation

Linear interpolation fills the gap between two known values with a straight line. If a table gives a quantity at $x=2$ and at $x=3$ and you need it at $x=2.5$, take the value halfway between the two entries. Every printed table of logarithms was used this way, and most plotting programs still do it each time they join the dots.

Two samples cannot say how the function behaves between them, so we make the simplest assumption available: it does not bend. This note shows how good that assumption is, how closely a table must be spaced to make it safe, and where it breaks down.

## The formula

Let the known points be $(x_0,y_0)$ and $(x_1,y_1)$ with $x_0<x_1$. First ask how far along the interval the query $x$ lies, as a fraction:

$$
t=\frac{x-x_0}{x_1-x_0}.
$$

At the left end $t=0$, at the right end $t=1$, and halfway $t=\tfrac12$. A straight line covers the same fraction of the height as of the width, so

```math
L(x)=y_0+t\,(y_1-y_0)=(1-t)\,y_0+t\,y_1.
```

The second form is a weighted average. The weights $1-t$ and $t$ add up to one, and for a query inside the interval both lie between zero and one. Two useful facts follow at once. The result always lies between $y_0$ and $y_1$, so linear interpolation can never overshoot its data. And if each table entry is wrong by at most $\delta$, the result is wrong by at most $(1-t)\delta+t\delta=\delta$ on that account, so errors in the data are not amplified.

## Worked example: reading a logarithm table

Suppose the table contains $\ln 2=0.693147$ and $\ln 3=1.098612$, and we want $\ln 2.5$.

**Step 1: find the fraction.**

$$
t=\frac{2.5-2}{3-2}=0.5.
$$

**Step 2: average the two entries.**

$$
L(2.5)=0.5(0.693147)+0.5(1.098612)=0.895880.
$$

**Step 3: compare.** The exact value is $\ln 2.5=0.916291$, so the estimate is $0.020411$ too small.

![A chord below the curve ln x, and the arch-shaped error between x = 2 and x = 3](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/linear_interpolation_segment.svg)

On the left, the chord runs below the curve for the whole interval, because $\ln x$ bends downward. On the right the gap itself is drawn. It is zero at both nodes and forms an arch in between, close to the violet prediction that we derive next.

## Where the error comes from

Let $f$ be the unknown function, with two continuous derivatives. The error $f(x)-L(x)$ vanishes at $x_0$ and at $x_1$. The simplest function with those two zeros is the product $(x-x_0)(x-x_1)$, so we try to write the error as a multiple of it.

Fix a query $x$ that is not a node, and choose the number $K$ so that

$$
g(s)=f(s)-L(s)-K(s-x_0)(s-x_1)
$$

is zero at $s=x$. Then $g$ has three zeros: $x_0$, $x$ and $x_1$. Between two zeros a smooth function must turn around, so $g'$ has at least two zeros. By the same argument $g''$ has at least one, at some point $\xi$. This is Rolle's theorem used twice.

Now compute $g''$. The straight line has $L''=0$ and the product has second derivative $2$, so $0=g''(\xi)=f''(\xi)-2K$ and $K=\tfrac12 f''(\xi)$. Setting $s=x$ in the definition of $g$ gives

$$
f(x)-L(x)=\frac{f''(\xi)}{2}(x-x_0)(x-x_1).
$$

Inside the interval the product is negative, so the sign of the error is opposite to the sign of $f''$. A curve that bends upward lies below its chord. One that bends downward, like $\ln x$, lies above it.

For a bound, write $h=x_1-x_0$. The product is largest in size at the midpoint, where it equals $\frac h2\cdot\frac h2=\frac{h^2}{4}$. If $\lvert f''\rvert\le M$ on the interval, then

$$
\lvert f(x)-L(x)\rvert\le\frac{Mh^2}{8}.
$$

For $\ln x$ we have $f''(x)=-1/x^2$, so on $[2,3]$ the largest curvature is $M=\tfrac14$ and the bound is $\tfrac1{32}=0.03125$. The actual error $0.0204$ respects it. Using the curvature at the midpoint, $1/2.5^2=0.16$, predicts $0.02$, which is within about 2% of the truth.

## Many points: join the dots

With a sorted table $x_0<x_1<\cdots<x_n$, find the interval that contains the query and apply the two-point formula there. The pieces meet at the nodes, so the result is continuous. The slope jumps at each node, so the result has corners.

![Piecewise linear interpolation of sin x with 2, 4 and 8 intervals](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/linear_interpolation_refinement.svg)

The shaded area is the error. With two intervals it is obvious; with eight it is already hard to see. The bound explains why: the width $h$ enters squared, so halving it divides the error by four.

| intervals on $[0,\pi]$ | $h$ | largest error for $\sin x$ | bound $h^2/8$ |
| --: | --: | --: | --: |
| $4$ | $0.7854$ | $0.070378$ | $0.077106$ |
| $8$ | $0.3927$ | $0.018846$ | $0.019277$ |
| $16$ | $0.1963$ | $0.004792$ | $0.004819$ |
| $32$ | $0.0982$ | $0.001203$ | $0.001205$ |

The error ratio from one row to the next is $3.73$, then $3.93$, then $3.98$, settling toward $4$.

### How fine must a table be?

The bound can be turned around to design a table. Suppose we want $\ln x$ on $[1,10]$ with an error below $5\times10^{-5}$, enough for four decimals before the entries themselves are rounded. The largest curvature is $1$, at $x=1$, so we need

$$
\frac{h^2}{8}\le 5\times10^{-5}\quad\Longrightarrow\quad h\le 0.02,
$$

which means $450$ equal intervals.

Most of them are wasted. Near $x=10$ the curvature is a hundred times smaller than near $x=1$, so the spacing there could be ten times wider. If each node is instead a fixed factor $1.02$ beyond the previous one, the interval starting at $x_i$ has $h_i=0.02x_i$ and curvature at most $1/x_i^2$. Its error is at most $0.02^2/8=5\times10^{-5}$ wherever it sits. Now $\ln 10/\ln 1.02\approx116.3$, so $117$ intervals do the work of $450$. Put the nodes where the function bends.

## What it does not do well

The error formula promised second-order accuracy for *values* of a *smooth* function. Drop either word and the convergence slows down.

![Errors against interval width: values of a sine at order 2, slopes at order 1, square root at order one half](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/linear_interpolation_convergence.svg)

The orange line falls two decades for each decade in $h$ and lies on the predicted bound. The violet line shows the slope of the interpolant used as an estimate of $f'$. A chord has one slope for the whole interval while $f'$ keeps changing, so the error shrinks only in proportion to $h$. Never judge a derivative by how good the values look.

The red line is $\sqrt x$ on $[0,1]$. Its second derivative is infinite at $x=0$, so the bound says nothing. On the first interval the chord is $x/\sqrt h$, and the gap $\sqrt x-x/\sqrt h$ is largest at $x=h/4$, where it equals

$$
\frac{\sqrt h}{2}-\frac{\sqrt h}{4}=\frac{\sqrt h}{4}.
$$

With $64$ intervals that is still $0.031$. To gain one decimal digit the grid would have to be a hundred times finer. Crowding nodes toward zero, as in the logarithm table, repairs this.

### Outside the table

The formula still returns a number when $x$ is outside $[x_0,x_1]$, but now $t<0$ or $t>1$ and the comfortable properties are gone. Extending the line through $\ln2$ and $\ln3$ to $x=4$ gives $t=2$ and

$$
L(4)=-\ln 2+2\ln 3=1.504077,
$$

against the true $1.386294$. The error is almost six times the one at $2.5$. The weights $-1$ and $2$ still add up to one, but their absolute values add up to three, so table errors may be tripled as well.

## In code

The repository function handles a whole sorted table and one query. After validating the input, it does this:

```python
idx = np.searchsorted(x_data, point) - 1
if idx < 0 or idx >= len(x_data) - 1:
    raise ValueError("Point is outside the interpolation range.")

x1, x2 = x_data[idx], x_data[idx + 1]
y1, y2 = y_data[idx], y_data[idx + 1]
return y1 + (y2 - y1) * (point - x1) / (x2 - x1)
```

The binary search takes $O(\log n)$ steps, and the rest is constant work. If there are many sorted queries, one pass through both lists avoids repeated searches. The nodes must be strictly increasing, because a repeated node would mean dividing by zero.

Notice the policy at the edges. This function refuses to extrapolate, whereas `np.interp` silently returns the nearest end value. Both are defensible, but you should know which one you are using.

If the coordinates are huge and close together, such as time stamps in nanoseconds, subtract a common offset while they are still integers. Once two of them have been rounded to the same floating-point number, no later shift can separate them.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/linear_interpolation/implementation/linear_interpolation.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/linear_interpolation/examples/example.ipynb)

## When to use it

Linear interpolation is a good first choice for a dense table, for data that must not overshoot (probabilities, concentrations, anything monotone), and when entries change often, since a changed entry affects only its two neighbouring intervals.

Move to a [cubic spline](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/cubic_spline_interpolation.md) when the samples are sparse and the function is smooth, or when corners are unacceptable, for example if the result will be differentiated. If the values are noisy, joining the dots reproduces the noise faithfully, and [least squares](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/least_squares.md) is the better tool.
