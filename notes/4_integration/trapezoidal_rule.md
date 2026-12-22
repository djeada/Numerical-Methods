# Trapezoidal Rule

Suppose a sensor gives you the speed of a car once every few seconds and you want the distance it covered. You need the area under a curve of which you know only a few points. The most natural thing to do is to join the points with straight lines and measure the area under those. That is the trapezoidal rule.

It needs values only at the ends of the panels, so it works directly on tables of measurements, and neighbouring panels share their ends, so almost nothing is wasted. For an ordinary smooth function it is modestly accurate. For a smooth periodic function it is astonishingly accurate, and the same error formula explains both.

## The formula

Between two samples $f(u)$ and $f(v)$ a distance $h=v-u$ apart, the straight line has average height $\frac{f(u)+f(v)}{2}$. The area below it is a trapezoid:

```math
\int_u^v f(x)\,dx\approx\frac h2\bigl[f(u)+f(v)\bigr].
```

For a whole interval, take $n$ equal panels with $h=(b-a)/n$ and grid points $x_i=a+ih$, and add the trapezoids. Every interior point belongs to two panels, so its two halves combine into a full weight, while $a$ and $b$ keep weight one half:

```math
\int_a^b f(x)\,dx\approx T_n=h\left[\frac{f(a)}2+\sum_{i=1}^{n-1}f(x_i)+\frac{f(b)}2\right].
```

This takes $n+1$ evaluations. As in the exact integral, parts of the curve below the axis count as negative area.

![Trapezoids over 1/x on the interval from 1 to 2, with one, two and four panels](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/trapezoidal_rule_panels.svg)

The curve is again $1/x$ on $[1,2]$, with integral $\ln2=0.693147$. The chords lie above the curve everywhere, because $1/x$ bends upward, and so every estimate is too large. With one panel the gap is easy to see. With four it has almost closed.

## Worked example

Take $n=4$, so $h=0.25$ and the grid points are $1,\ 1.25,\ 1.5,\ 1.75,\ 2$. The function values are

$$
1,\qquad 0.8,\qquad 0.666667,\qquad 0.571429,\qquad 0.5.
$$

Halve the first and the last, add everything, and multiply by $h$:

```math
T_4=0.25\,\bigl(0.5+0.8+0.666667+0.571429+0.25\bigr)=0.25(2.788095)=0.697024.
```

The error is $\ln2-T_4=-0.003877$, about 0.6% too high.

## Unequal spacing

Measurements are often irregular. Then there is no common $h$ to factor out, and we simply add the trapezoids one at a time. Here is the speed of a cyclist:

| $t$ (s) | $0$ | $1$ | $3$ | $4$ | $6$ |
| --- | --: | --: | --: | --: | --: |
| $v$ (m/s) | $0$ | $4$ | $10$ | $12$ | $9$ |

$$
\text{distance}\approx 1\cdot\frac{0+4}{2}+2\cdot\frac{4+10}{2}+1\cdot\frac{10+12}{2}+2\cdot\frac{12+9}{2}
=2+14+11+21=48\ \text{m}.
$$

The repository function assumes equal panels; for data like these use `scipy.integrate.trapezoid(v, t)`.

## Deriving the error

We want to know exactly what is lost by replacing the curve with a chord. Integration by parts gives the answer with no approximation. Put the origin at the centre $m$ of a panel, so that $x=m+t$ with $-h/2\le t\le h/2$. All integrals below run over that range.

**First integration by parts.** Write the integrand as $1\cdot f$ and integrate the $1$ to get $t$:

```math
\int f(m+t)\,dt=\Bigl[t\,f(m+t)\Bigr]_{-h/2}^{h/2}-\int t\,f'(m+t)\,dt.
```

The bracket is $\frac h2[f(v)+f(u)]$, which is the trapezoid itself. The remaining integral is the error.

**Second integration by parts.** Integrate $t$ to get $\frac{t^2}{2}-\frac{h^2}{8}$. The constant is our choice, and this one makes the boundary term vanish at $t=\pm h/2$. What remains is

```math
\int_u^v f(x)\,dx-\frac h2\bigl[f(u)+f(v)\bigr]
=-\int_{-h/2}^{h/2}\left(\frac{h^2}{8}-\frac{t^2}{2}\right)f''(m+t)\,dt.
```

The factor in parentheses is never negative on the panel, and its integral is $\frac{h^3}{8}-\frac{h^3}{24}=\frac{h^3}{12}$. The mean value theorem for integrals then gives, for some $\xi$ in the panel,

$$
\text{panel error}=-\frac{h^3}{12}f''(\xi).
$$

Add the panels. Just as for the [midpoint rule](https://github.com/djeada/Numerical-Methods/blob/master/notes/4_integration/midpoint_rule.md), the sum of $hf''(\xi_i)$ approximates $\int_a^b f''\thinspace dx=f'(b)-f'(a)$, so

```math
\int_a^b f(x)\,dx-T_n\approx-\frac{h^2}{12}\bigl[f'(b)-f'(a)\bigr],
```

and, as an exact statement for some $\xi$ in $[a,b]$,

```math
\int_a^b f(x)\,dx-T_n=-\frac{b-a}{12}h^2f''(\xi).
```

The rule is exact for straight lines and second-order accurate, provided $f''$ is continuous. For $1/x$ on $[1,2]$ the slopes give $f'(2)-f'(1)=\frac34$, and the predicted error is $-h^2/16$:

| $n$ | $T_n$ | error $\ln2-T_n$ | predicted $-h^2/16$ |
| --: | --: | --: | --: |
| $1$ | $0.750000$ | $-0.056853$ | $-0.062500$ |
| $2$ | $0.708333$ | $-0.015186$ | $-0.015625$ |
| $4$ | $0.697024$ | $-0.003877$ | $-0.003906$ |
| $8$ | $0.694122$ | $-0.000975$ | $-0.000977$ |
| $16$ | $0.693391$ | $-0.000244$ | $-0.000244$ |

The approximate formula is so good that it can be used as a correction. If the slopes at the ends are known, subtract the predicted error: $T_4-\frac{0.25^2}{12}\cdot\frac34=0.693118$. The error falls from $0.003877$ to $0.000030$ without a single new sample inside the interval.

## Why the midpoint rule is twice as good

It seems strange that one sample per panel should beat two. To see why, compare three heights on a panel where $f''$ is nearly constant, measured from the central value $f(m)$. From the Taylor expansion $f(m+t)\approx f(m)+tf'(m)+\frac{t^2}{2}f''(m)$:

- the midpoint rule uses the height $f(m)$, with nothing added;
- the true average height is $f(m)+\frac{h^2}{24}f''$, because the average of $t^2/2$ over the panel is $h^2/24$;
- the chord has average height $f(m)+\frac{h^2}{8}f''$, because $t^2/2$ equals $h^2/8$ at both ends.

![On one curved panel the chord is twice as far above the true mean height as the midpoint sample is below it](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/trapezoidal_rule_vs_midpoint.svg)

The ends of a panel are its most extreme points. Sampling them exaggerates the bend, while the centre merely ignores it. The chord ends up $\frac18-\frac1{24}=\frac1{12}$ too high and the midpoint $\frac1{24}$ too low, in units of $h^2f''$. At $n=4$ the two errors in our example are $-0.003877$ and $+0.001927$, a ratio of $-2.01$.

The opposite signs are useful in three ways.

First, if $f''$ keeps one sign, the two rules trap the integral between them. For $1/x$ we know without consulting the exact answer that $0.691220<\ln2<0.697024$.

Second, averaging them gives the trapezoidal rule on twice as many panels, because together they use all the points of the finer grid:

$$
T_{2n}=\frac{T_n+M_n}{2},\qquad\text{here}\quad\frac{0.697024+0.691220}{2}=0.694122=T_8.
$$

Third, weighting the midpoint rule twice as heavily cancels the leading errors altogether. That combination, $\frac{2M_n+T_n}{3}$, is [Simpson's rule](https://github.com/djeada/Numerical-Methods/blob/master/notes/4_integration/simpsons_rule.md). Repeating the cancellation at higher orders leads to Romberg integration.

A factor of two is what to expect for smooth functions on a fine grid. It is not a promise for every integrand and every $n$.

## The surprise: periodic functions

Look once more at the error estimate $-\frac{h^2}{12}[f'(b)-f'(a)]$. If $f$ is periodic and we integrate over exactly one period, then $f'(b)=f'(a)$ and the leading error is zero. The later terms of the full expansion, known as the Euler–Maclaurin formula, contain differences of higher derivatives at the ends, and for a smooth periodic function those vanish too. The error then falls faster than any power of $h$.

Try it on $\int_0^{2\pi}e^{\cos x}dx=7.954926521\ldots$:

| $n$ | $T_n$ | error in size |
| --: | --: | --: |
| $4$ | $7.989323439822$ | $3.4\times10^{-2}$ |
| $6$ | $7.955209121874$ | $2.8\times10^{-4}$ |
| $8$ | $7.954927772702$ | $1.3\times10^{-6}$ |
| $10$ | $7.954926524472$ | $3.5\times10^{-9}$ |
| $12$ | $7.954926521019$ | $6.5\times10^{-12}$ |

Twelve evaluations give twelve correct digits. (Only twelve, because the two ends hold the same value.) There is a second way to see it. A periodic function is a sum of waves $e^{ikx}$, and $n$ equally spaced samples of such a wave cancel perfectly unless $k$ is a multiple of $n$. The trapezoidal rule therefore gets every wave right up to $k=n-1$, and for a smooth function the waves beyond that are tiny.

## When convergence is slow

The derivation needed a continuous $f''$. The function $\sqrt x$ on $[0,1]$ violates this at one point only: at $x=0$ its slope is infinite. That is enough. The first panel contains the area $\frac23h^{3/2}$, while its trapezoid has area $\frac12h\sqrt h$. This panel alone contributes an error of $\frac16h^{3/2}$, which shrinks more slowly than $h^2$ and dominates everything else.

![Trapezoidal error for three functions: slope 3/2 for the square root, slope 2 for 1/x, and a plunge for the periodic function](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/trapezoidal_rule_convergence.svg)

All three curves come from the same code. The orange line is the ordinary case: ten times the panels, a hundredth of the error. The red line for $\sqrt x$ is visibly flatter, and at $n=1024$ its error is $6.3\times10^{-6}$ against $6.0\times10^{-8}$ for $1/x$. The periodic function, after a poor start, drops off a cliff.

As with the midpoint rule, a substitution cures the slow case. With $x=u^2$ the integral becomes $\int_0^1 2u^2\thinspace du$, whose integrand is smooth, and at $n=1024$ the error is $3.2\times10^{-7}$. At a corner or jump inside the interval, put a grid point there and treat the two sides separately. If $f$ is infinite at an endpoint, the trapezoidal rule cannot be applied directly at all, because it asks for that value.

## In code

```python
x = np.linspace(a, b, n + 1)
y = np.broadcast_to(f(x), x.shape)  # f may be constant
h = (b - a) / n
w = np.ones(n + 1)
w[1:-1] = 2
return np.sum(y * w) * h / 2
```

`trapezoid_rule` calls `f` once on the whole grid, so `f` must accept a NumPy array. The weights $1,2,\dots,2,1$ with the factor $h/2$ are the same rule as above. All weights are positive and add up to $b-a$, so an error of at most $\delta$ in each sample changes the result by at most $(b-a)\delta$, however many panels there are. Unlike [numerical differentiation](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/differentiation.md), integration does not amplify noise.

`trapezoid_rule_multidim` applies the weights along each axis of a box, using $(n+1)^d$ points in $d$ dimensions.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/4_integration/trapezoid_rule/implementation/trapezoid_rule.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/4_integration/trapezoid_rule/examples/example.ipynb)

## When to use it

Use the trapezoidal rule for tabulated data, especially when the spacing is irregular or the values are noisy, and for smooth periodic functions, where little can beat it. It is also the right building block when you refine step by step, since doubling $n$ reuses every old sample.

For a smooth non-periodic function that you can evaluate freely, Simpson's rule reaches the same accuracy with far fewer samples.
