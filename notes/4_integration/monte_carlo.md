# Monte Carlo Integration

To estimate the average height of the people in a city you do not measure everyone. You pick some at random and average them. Monte Carlo integration treats a function the same way: it picks random points in the domain, averages the function values there, and multiplies by the size of the domain.

For a smooth function of one variable this is a slow way to work, and any rule on a regular grid will beat it easily. Its strength shows in many dimensions, where grids become impossibly large while the accuracy of a random sample depends only on how many points were drawn and how much the function varies. It also reports its own uncertainty, which no grid rule does.

## From an average to an integral

Let $D$ be the domain and $V$ its size: a length in one dimension, an area in two, a volume in three. The average value of $f$ over $D$ is its integral divided by $V$, so

```math
I=\int_D f(x)\,dx=V\times(\text{average of }f\text{ over }D).
```

Replace the true average by the average over $N$ points $X_1,\dots,X_N$, drawn independently and uniformly from $D$:

$$
\widehat I_N=\frac VN\sum_{i=1}^N f(X_i).
$$

The hat is a reminder that this is an estimate, and a random one: different points give a different answer.

![Eight and then one hundred random samples of 1/x, with their average height drawn as a dashed line](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/monte_carlo_samples.svg)

The function is $1/x$ on $[1,2]$, with $V=1$ and exact integral $\ln2=0.6931$. The dashed line is the average of the sampled heights. Notice that the points are not evenly spread; clumps and gaps are normal for random points, and they are the source of the error. Notice also that the 100 points on the right happened to give a *worse* estimate than the 8 on the left. More samples make a good answer more likely, but they do not guarantee an improvement in any particular run.

## Worked example

These are the eight points of the left plot, produced by the repository's default seed:

| $X_i$ | $1.6370$ | $1.2698$ | $1.0410$ | $1.0165$ | $1.8133$ | $1.9128$ | $1.6066$ | $1.7295$ |
| --- | --: | --: | --: | --: | --: | --: | --: | --: |
| $1/X_i$ | $0.6109$ | $0.7875$ | $0.9606$ | $0.9837$ | $0.5515$ | $0.5228$ | $0.6224$ | $0.5782$ |

The average of the second row is $0.7022$, and since $V=1$ this is also the estimate of the integral. The error is $0.0091$.

If we did not know the answer, how much should we trust $0.7022$? The values themselves tell us. They are scattered around their average with a sample standard deviation of

$$
s=\sqrt{\frac{1}{N-1}\sum_{i=1}^N\bigl(f(X_i)-\overline f\bigr)^2}=0.1845,
\qquad \overline f=\frac1N\sum_{i=1}^N f(X_i).
$$

The next section shows that the average of $N$ values is less uncertain than a single one by a factor $\sqrt N$. That makes the standard error of our estimate about $0.1845/\sqrt8=0.065$, and the honest way to report the result is $0.70\pm0.07$. The actual error was smaller than that, which was partly luck.

## Why the error shrinks like one over root N

Two facts about random variables are enough.

**The estimate is right on average.** Each $f(X_i)$ has expected value equal to the true average of $f$, which is $I/V$. Averaging does not change an expected value, so $\mathbb E[\widehat I_N]=I$. The estimator is *unbiased*: its errors are scatter, with no systematic lean to one side.

**The scatter averages out.** Let $\sigma^2$ be the variance of $f(X)$ for one random point. Variances of independent quantities add, and pulling out a constant factor squares it. Therefore

$$
\mathrm{Var}(\widehat I_N)=\frac{V^2}{N^2}\bigl(\underbrace{\sigma^2+\cdots+\sigma^2}_{N\text{ terms}}\bigr)=\frac{V^2\sigma^2}{N}.
$$

The typical size of the error is the square root of this, called the **standard error**:

$$
\text{standard error}=\frac{V\sigma}{\sqrt N}.
$$

The sum of $N$ random deviations grows like $\sqrt N$, because deviations of opposite sign partly cancel, and dividing by $N$ leaves $1/\sqrt N$. To halve the error you need four times as many samples. One more correct digit costs a hundred times as many.

For $1/x$ on $[1,2]$ the variance can be computed: $\sigma^2=\int_1^2\frac{dx}{x^2}-(\ln2)^2=\frac12-0.4805=0.0195$, so $\sigma=0.1398$. Here is what single runs with the default seed do:

| $N$ | estimate | error | standard error $\sigma/\sqrt N$ |
| --: | --: | --: | --: |
| $8$ | $0.702215$ | $0.009068$ | $0.049430$ |
| $100$ | $0.673752$ | $-0.019395$ | $0.013981$ |
| $10^4$ | $0.693534$ | $0.000387$ | $0.001398$ |
| $10^6$ | $0.693092$ | $-0.000056$ | $0.000140$ |

The last column falls steadily by a factor of ten for every hundredfold increase. The error column does not, because it is random, but it stays of the same order.

![Five running estimates wander inside a grey band that narrows as the number of samples grows](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/monte_carlo_running.svg)

Each orange line is one run, with its estimate updated after every new sample. The lines drift, cross the exact value and drift away again. What shrinks is the grey band in which they typically live.

To see how slow this is, compare with the [trapezoidal rule](https://github.com/djeada/Numerical-Methods/blob/master/notes/4_integration/trapezoidal_rule.md), which reaches an error of $0.0039$ on this integral with five samples. Monte Carlo needs about $1300$ to bring its standard error down to the same level. To match [Simpson's rule](https://github.com/djeada/Numerical-Methods/blob/master/notes/4_integration/simpsons_rule.md) on those five samples it needs about $1.7$ million.

## Error bars you can check

For large $N$ the central limit theorem says that the error is approximately normally distributed, and a normal variable lies within $1.96$ standard deviations of its mean 95% of the time. Replacing the unknown $\sigma$ by the sample value $s$ gives an approximate 95% confidence interval:

```math
\widehat I_N\pm1.96\,\frac{Vs}{\sqrt N}.
```

This is a claim about how often the procedure succeeds, and we can test it by running it many times.

![One hundred confidence intervals, three of which miss the exact value](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/monte_carlo_intervals.svg)

Each vertical bar is the interval from one run with $N=100$. Of the hundred bars, 97 cross the blue line and three, in red, miss it. That is what 95% confidence should look like: about five misses in a hundred, give or take a few. A single run cannot tell you whether it is one of the red ones.

## What dimension does to a grid

Suppose we use the [midpoint rule](https://github.com/djeada/Numerical-Methods/blob/master/notes/4_integration/midpoint_rule.md) in $d$ dimensions with $n$ panels along each axis. That takes $N=n^d$ evaluations. Turned around, $N$ evaluations buy only $n=N^{1/d}$ panels per axis. The error is proportional to $h^2$, hence to $n^{-2}$, hence to

$$
N^{-2/d}.
$$

In one dimension that is $N^{-2}$, which is excellent. In four dimensions it is $N^{-1/2}$, the same as Monte Carlo. Beyond four it is worse. For Simpson's rule, with error $N^{-4/d}$, the break-even point is at $d=8$. The growth of $n^d$ is known as the *curse of dimensionality*: ten points per axis in ten dimensions already means ten billion evaluations.

Nothing in the formula $V\sigma/\sqrt N$ mentions $d$.

![In two dimensions the grid is far better than Monte Carlo; in eight dimensions Monte Carlo overtakes it](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/monte_carlo_dimension.svg)

The integrand is $e^{-(x_1^2+\cdots+x_d^2)}$ on the unit cube. In two dimensions, 256 evaluations give the grid a relative error of 0.03%, against a typical 2.4% for Monte Carlo. In eight dimensions the lines cross. With $65\thinspace536$ evaluations the grid has only four panels per axis and an error of 2.1%, while Monte Carlo typically reaches 0.34%. Look at the slopes: the orange line is equally steep in both plots, and the green one has gone from steep to nearly flat.

The dimension can still enter through the back door, because $\sigma$ often grows with it. In this example the standard deviation relative to the integral rises from $0.39$ at $d=2$ to $0.87$ at $d=8$. The *rate* is independent of dimension; the constant is not.

## When random points miss everything

The error bar is computed from the samples, so it knows only what the samples saw. Take

$$
\int_0^{1000}e^{-x^2}dx\approx0.8862.
$$

Almost all of the area lies in $0\le x\le3$, which is 0.3% of the interval. With $N=100$ uniform points, the probability that none of them lands there is $0.997^{100}\approx0.74$. In such a run every sampled value is practically zero, so the estimate is practically zero, and so is its standard error. In $1000$ runs, $746$ gave an estimate below $0.001$, and only 16% of the 95% intervals contained the true value. The largest estimate was $18.2$. The method is still unbiased, but its average is made up of many zeros and a few wild overestimates.

The other classic trouble is infinite variance. For $\int_0^1x^{-1/2}dx$ we would need $\int_0^1x^{-1}dx$, which diverges. The estimates still converge to $2$, but $\sigma$ does not exist and the usual error bar means nothing.

### Importance sampling

The cure is to send the samples where the function is large. Draw $X_i$ from a probability density $p$ that is positive wherever $f$ is nonzero, and correct for the uneven sampling by dividing by $p$:

$$
\widehat I_N=\frac1N\sum_{i=1}^N\frac{f(X_i)}{p(X_i)}.
$$

The estimate is still unbiased, because $\int\frac{f(x)}{p(x)}\thinspace p(x)\thinspace dx=\int f(x)\thinspace dx$. Uniform sampling is the special case $p=1/V$. The error now depends on the variance of the ratio $f/p$, which is small when $p$ has roughly the shape of $f$.

For the example, take $p(x)=e^{-x}$, the exponential distribution. (It extends beyond $1000$, but nothing noticeable happens out there.) With 100 samples and seed 0 the estimate is $0.810\pm0.049$, and the theoretical standard error is $0.044$, compared with $2.50$ for uniform sampling. Uniform sampling would need about $3200$ times as many points to do as well. A badly chosen $p$ works in the other direction: where $p$ is much smaller than $f$, the ratio explodes and the variance can become infinite.

### Spreading the points

Clumps and gaps can also be reduced directly. **Stratified sampling** cuts the domain into cells and draws one random point in each. For $1/x$ on $[1,2]$ with $N=100$, this lowers the standard error from $0.0140$ to $0.00016$. **Quasi-Monte Carlo** goes further and uses deterministic point sets designed to fill space evenly, such as Sobol points (`scipy.stats.qmc`). Its points are not independent, so the error bar above does not apply; randomly scrambled versions restore one.

## In code

```python
rng = np.random.default_rng(seed)
samples = a + (b - a) * rng.random(num_samples)
values = f(samples)
integral = (b - a) * np.mean(values)
```

The default is `seed=0`, so repeated calls return the *same* number. That is good for reproducibility, but it means that repeating a call tells you nothing about the uncertainty. Pass different seeds, or `seed=None` for fresh randomness.

By default you get only the estimate. Ask for `return_error=True` and you get the standard error $Vs/\sqrt N$ as well, computed from the same samples. For the eight points of the worked example:

```python
estimate, error = monte_carlo_integral(lambda x: 1 / x, 1, 2, 8, return_error=True)
# estimate = 0.7022, error = 0.0652
```

`monte_carlo_integral` calls `f` on the whole array at once. `monte_carlo_integral_multidim` takes a list of bounds, one pair per axis, and accepts two kinds of integrand. A function of all points at once, such as `lambda p: np.sum(p**2, axis=1)`, receives an array with one row per point and is by far the faster choice. A function of a single point, such as `lambda x: x[0] + x[1]`, is called in a loop.

The two must not be confused, because the second kind can accept the big array and quietly add two *points* instead of two coordinates. The code therefore tries `f` on a few points first, always one more than there are dimensions, and treats it as a function of all points only if it returns exactly one value for each. With as many points as dimensions, the mistaken sum would have the right length too. For a domain that is not a box, enclose it in one and let `f` return zero outside the domain.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/4_integration/monte_carlo_integral/implementation/monte_carlo_integral.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/4_integration/monte_carlo_integral/examples/example.ipynb)

## When to use it

Use Monte Carlo when the dimension is above about four, when the domain has an awkward shape, or when the quantity you want is naturally an average over random outcomes, as in finance or particle physics. Expect two or three digits cheaply and further digits at a steep price.

In one or two dimensions, use a grid rule. If the function is concentrated in a small region, do not trust plain uniform sampling, or its error bar, until you have found out where that region is.
