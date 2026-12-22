# Midpoint Rule

A definite integral is a width multiplied by an average height. The width is known, so the whole difficulty is the average height of a curve that we can only sample. The midpoint rule makes the simplest reasonable guess: cut the interval into narrow panels, and in each panel let the value at the centre stand for the average.

One sample per panel sounds crude, and with the sample taken at the left or right edge it would be. The centre is special. Whatever a sloping curve gains on one side of the centre it loses on the other, so the slope does no harm at all and only the bending of the curve causes an error. This note shows where that cancellation comes from, how much error is left, and what happens when the panels are too wide to see the function properly.

## The formula

Divide $[a,b]$ into $n$ panels of width

$$
h=\frac{b-a}{n}.
$$

Panel number $i$ (counting from zero) has its centre at $m_i=a+\left(i+\tfrac12\right)h$. The rectangle over it has area $hf(m_i)$, and the rule adds these areas:

```math
\int_a^b f(x)\,dx\approx M_n=h\sum_{i=0}^{n-1}f(m_i).
```

Areas are signed: where $f$ is negative, the rectangle hangs below the axis and counts as negative, just as in the exact integral.

![Midpoint rectangles under 1/x on the interval from 1 to 2, with one, two and four panels](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/midpoint_rule_rectangles.svg)

The curve is $1/x$ on $[1,2]$, whose integral is $\ln 2=0.693147$. Each rectangle sticks out above the curve on the right half of its panel and leaves a gap on the left half. The two mismatches nearly balance. Even a single rectangle gives $0.6667$, and four give $0.6912$.

## Worked example

Take $\int_1^2 \frac{dx}{x}$ with $n=4$, so $h=0.25$ and the centres are $1.125,\ 1.375,\ 1.625,\ 1.875$.

| panel | centre $m_i$ | $f(m_i)=1/m_i$ | rectangle $hf(m_i)$ | exact area | difference |
| --- | --: | --: | --: | --: | --: |
| $[1,1.25]$ | $1.125$ | $0.888889$ | $0.222222$ | $0.223144$ | $0.000921$ |
| $[1.25,1.5]$ | $1.375$ | $0.727273$ | $0.181818$ | $0.182322$ | $0.000503$ |
| $[1.5,1.75]$ | $1.625$ | $0.615385$ | $0.153846$ | $0.154151$ | $0.000305$ |
| $[1.75,2]$ | $1.875$ | $0.533333$ | $0.133333$ | $0.133531$ | $0.000198$ |

The rectangles add up to $M_4=0.691220$. The exact answer is $0.693147$, so the error is $0.001927$, or about 0.3%, from four divisions and a sum.

Two patterns in the last column deserve an explanation. Every rectangle is too small, and the differences are largest on the left, where $1/x$ bends most sharply.

## Why the centre is the right place to sample

Draw the tangent line at the centre of a panel. Tilting the flat top of the rectangle until it lies along the tangent adds a triangle on one side and removes an identical triangle on the other. The area does not change.

![The midpoint rectangle has the same area as the region under the tangent, and the curve lies above the tangent](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/midpoint_rule_tangent.svg)

So the midpoint rule secretly integrates the tangent line, and its error is the red sliver between the tangent and the curve on the right. A curve that bends upward lies above all its tangents, which is why every rectangle in the example was too small. For a curve that bends downward the rule is too large, and for a straight line it is exact.

### The error on one panel

To measure the sliver, put the origin at the centre: write $x=m+t$ with $-h/2\le t\le h/2$. If $f$ has a continuous second derivative, Taylor's theorem says

$$
f(m+t)=f(m)+tf'(m)+\frac{t^2}{2}f''(\xi_t),
$$

where $\xi_t$ is some point between $m$ and $m+t$. Integrate the three terms over the panel. The first gives $hf(m)$, which is the rectangle. The second gives zero, because $t$ is as often negative as positive. The third is therefore the entire error. Since the weight $t^2/2$ is never negative, the mean value theorem for integrals lets us replace $f''(\xi_t)$ with its value at a single point $\xi$ of the panel:

```math
\int_{m-h/2}^{m+h/2}f(x)\,dx-hf(m)
=f''(\xi)\int_{-h/2}^{h/2}\frac{t^2}{2}\,dt
=\frac{h^3}{24}f''(\xi).
```

On the first panel of the example, $f''(x)=2/x^3$ gives $\frac{0.25^3}{24}\cdot\frac{2}{1.125^3}=0.000914$, close to the actual $0.000921$.

### Adding up the panels

The total error is the sum of the panel errors, and that sum is itself a midpoint-like sum for the integral of $f''$:

```math
\int_a^b f(x)\,dx-M_n=\frac{h^2}{24}\sum_{i=0}^{n-1}hf''(\xi_i)
\approx\frac{h^2}{24}\int_a^b f''(x)\,dx
=\frac{h^2}{24}\bigl[f'(b)-f'(a)\bigr].
```

This version is excellent for predicting errors. For a guaranteed bound, average the values $f''(\xi_i)$ instead: by the intermediate value theorem their mean equals $f''(\xi)$ for some $\xi$ in $[a,b]$, so

```math
\int_a^b f(x)\,dx-M_n=\frac{b-a}{24}h^2f''(\xi).
```

One panel has an error proportional to $h^3$, but there are $(b-a)/h$ panels, so the total is proportional to $h^2$. The rule is *second-order accurate*: halving $h$ divides the error by about four.

For $1/x$ on $[1,2]$ we have $f'(2)-f'(1)=-\frac14+1=\frac34$, and the prediction is simply $h^2/32$:

| $n$ | $M_n$ | error $\ln 2-M_n$ | predicted $h^2/32$ |
| --: | --: | --: | --: |
| $1$ | $0.666667$ | $0.026481$ | $0.031250$ |
| $2$ | $0.685714$ | $0.007433$ | $0.007813$ |
| $4$ | $0.691220$ | $0.001927$ | $0.001953$ |
| $8$ | $0.692661$ | $0.000487$ | $0.000488$ |
| $16$ | $0.693025$ | $0.000122$ | $0.000122$ |

The prediction also answers the practical question of how many panels to use. For an error below $10^{-6}$ we need $h^2/32\le10^{-6}$, so $h\le0.00566$ and $n=177$ panels are enough.

## A singular endpoint

The rule never evaluates $f$ at $a$ or $b$. That makes it usable for an integral such as

$$
\int_0^1\frac{dx}{\sqrt x}=2,
$$

where the integrand is infinite at $x=0$ and any rule that samples the endpoint breaks down immediately. Usable does not mean accurate, though. The first panel alone contains the area $\int_0^h x^{-1/2}dx=2\sqrt h$, while its rectangle has area $h/\sqrt{h/2}=\sqrt{2h}$. The gap is $0.586\sqrt h$, so the total error cannot shrink faster than $\sqrt h$.

![Midpoint error against panel width: slope two for 1/x, slope one half for one over the square root of x](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/midpoint_rule_convergence.svg)

Compare the slopes. For the smooth function, a panel ten times narrower makes the error a hundred times smaller, and the measurements sit on the theoretical line. For the singular one, the same effort gains a factor of about three. With $n=1024$ panels the estimate is $1.9811$, still wrong by $0.019$.

More panels are the wrong cure. Substituting $x=u^2$, $dx=2u\thinspace du$ turns the integral into $\int_0^1 2\thinspace du$, which a single midpoint panel gets exactly right. When the order of convergence is poor, look for a change of variable before buying more samples.

## When the grid cannot see the function

The error formula promises good results only once the panels are narrow enough to follow the curve. Before that, anything can happen. Consider

$$
\int_0^1\bigl(1+\cos 8\pi x\bigr)dx=1.
$$

![Midpoint samples of an oscillating function hitting only peaks, only troughs, and then the mean](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/midpoint_rule_aliasing.svg)

With $n=1$ or $n=2$ every sample lands on a crest and the answer is $2$. With $n=4$ every sample lands in a trough and the answer is $0$. Only at $n=8$ do the samples represent the wave, and the answer is $1$.

The dangerous part is the beginning of that sequence. Somebody who computes $M_1=2$ and $M_2=2$, sees perfect agreement, and stops, has a result that is wrong by 100%. Agreement between two grids is good evidence only when both are fine enough to resolve the function. If $f$ is known to oscillate, choose $h$ well below its shortest wavelength; if it has a narrow peak or a jump, split the interval there.

## In code

```python
h = (b - a) / n
midpoints = a + h * (np.arange(n) + 0.5)
values = np.broadcast_to(f(midpoints), midpoints.shape)  # f may be constant
return h * np.sum(values)
```

The function `midpoint_rule` calls `f` once with the whole array of midpoints, so `f` must be written with NumPy operations. A constant function that returns a plain number is also accepted. A value of $n$ that is not a positive integer raises a `ValueError`, and so does an infinite limit.

`midpoint_rule_multidim` does the same on a box in several dimensions, with $n$ panels along every axis and therefore $n^d$ evaluations in $d$ dimensions. It accepts either a function of the whole array of points or a function of one point, which it then calls point by point. The growth of $n^d$ is what eventually makes [Monte Carlo integration](https://github.com/djeada/Numerical-Methods/blob/master/notes/4_integration/monte_carlo.md) attractive.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/4_integration/midpoint_rule/implementation/midpoint_rule.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/4_integration/midpoint_rule/examples/example.ipynb)

## When to use it

The midpoint rule is a good first choice when you can evaluate $f$ anywhere you like and want something simple, and the natural choice when $f$ misbehaves at an endpoint. On the same panels its error is typically half that of the [trapezoidal rule](https://github.com/djeada/Numerical-Methods/blob/master/notes/4_integration/trapezoidal_rule.md), with the opposite sign, and it uses one evaluation fewer.

Choose the trapezoidal rule when the data come as a table, since a table rarely contains the panel centres. The trapezoidal rule also refines more economically: when $n$ doubles, all its old samples are reused, whereas the midpoint rule must start again. (Tripling $n$ does keep the old midpoints.) For a smooth function and a tight tolerance, [Simpson's rule](https://github.com/djeada/Numerical-Methods/blob/master/notes/4_integration/simpsons_rule.md) combines the two and needs far fewer samples than either.
