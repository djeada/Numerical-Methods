# Simpson's Rule

The midpoint and trapezoidal rules make opposite mistakes. On a curve that bends upward, one is too low and the other too high, and the second mistake is almost exactly twice the first. Simpson's rule takes the two answers and mixes them so that the mistakes cancel.

There is a second way to describe the same rule: pass a parabola through three neighbouring samples and integrate the parabola instead of the curve. Both descriptions lead to one formula, each explains something the other hides, and the result is far more accurate than the small extra effort suggests.

## Cancelling two errors

Take one panel of width $2h$, from $m-h$ to $m+h$, with its centre at $m$. The two simple rules give

```math
M=2h\,f(m),\qquad T=h\bigl[f(m-h)+f(m+h)\bigr].
```

For a smooth function on a narrow panel, their leading errors are in the ratio $1:-2$, as derived in the [trapezoidal rule note](https://github.com/djeada/Numerical-Methods/blob/master/notes/4_integration/trapezoidal_rule.md). Two parts of $M$ and one part of $T$ therefore cancel them. Divide by three so that the weights still add up to one:

$$
S=\frac{2M+T}{3}=\frac h3\bigl[f(m-h)+4f(m)+f(m+h)\bigr].
$$

This is Simpson's rule on one panel. The famous weights $1,4,1$ are simply the bookkeeping of that average.

We can check it on $\int_1^2\frac{dx}{x}=\ln2=0.693147$ with a single panel, $h=0.5$. The midpoint rule gives $0.666667$ and the trapezoid $0.750000$, so

$$
S=\frac{2(0.666667)+0.750000}{3}=0.694444.
$$

The two ingredients are wrong by $0.0265$ and $-0.0569$. The mixture is wrong by $-0.0013$.

## The same rule from a parabola

Now forget the errors and fit a parabola through the three samples. With $x=m+ht$, so that the samples sit at $t=-1,0,1$, the parabola is

```math
p(t)=f(m-h)\frac{t(t-1)}{2}+f(m)\,(1-t^2)+f(m+h)\frac{t(t+1)}{2}.
```

Each of the three polynomials equals $1$ at its own sample and $0$ at the other two, so $p$ passes through all three points. Their integrals from $-1$ to $1$ are $\frac13,\frac43,\frac13$. Since $dx=h\thinspace dt$, the area under the parabola is $\frac h3[f(m-h)+4f(m)+f(m+h)]$, the same formula as before.

To cover a long interval, divide $[a,b]$ into an **even** number $n$ of subintervals of width $h=(b-a)/n$, with grid points $x_i=a+ih$, and fit one parabola to each pair. Points where two parabolas meet are counted twice, which produces the weights $1,4,2,4,\dots,2,4,1$:

```math
S_n=\frac h3\left[f(x_0)+4\sum_{i\text{ odd}}f(x_i)+2\sum_{\substack{i\text{ even}\\0<i<n}}f(x_i)+f(x_n)\right].
```

![One parabola and then two parabolas fitted to x sin x between 0 and pi](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/simpsons_rule_parabolas.svg)

Here the function is $x\sin x$ on $[0,\pi]$, with integral $\pi$. A single parabola misplaces the hump badly and yet the area is off by only 5%, because the excess on the left makes up for most of the deficit on the right. With two parabolas, five samples in all, the fit is hard to tell from the curve and the area is within 0.23%.

## Worked example

Return to $\ln2$ with $n=4$ and $h=0.25$:

| $x_i$ | $f(x_i)=1/x_i$ | weight | product |
| --: | --: | --: | --: |
| $1.00$ | $1.000000$ | $1$ | $1.000000$ |
| $1.25$ | $0.800000$ | $4$ | $3.200000$ |
| $1.50$ | $0.666667$ | $2$ | $1.333333$ |
| $1.75$ | $0.571429$ | $4$ | $2.285714$ |
| $2.00$ | $0.500000$ | $1$ | $0.500000$ |

The products add up to $8.319048$, and

$$
S_4=\frac{0.25}{3}(8.319048)=0.693254.
$$

The error is $-0.000107$. The trapezoidal rule uses the *same five samples* and is off by $-0.003877$, which is 36 times more. Only the weights differ.

## A free extra degree

A parabola through three points reproduces any quadratic, so the rule must be exact for quadratics. It turns out to be exact for cubics as well, and nobody paid for that.

![A cubic and its Simpson parabola enclose two lobes of equal area and opposite sign](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/simpsons_rule_cubic.svg)

The cubic and its parabola disagree almost everywhere in this picture. But their difference is a cubic that is zero at all three equally spaced samples, so it must be a multiple of $t(t-1)(t+1)=t^3-t$. That is an odd function: what it adds on the left it takes away on the right. The green and red lobes have equal areas, and the integral is right although the curve is wrong.

The first power to escape is the fourth. Over $[-h,h]$ the integral of $t^4$ is $\frac25h^5$, but the rule returns $\frac h3(h^4+0+h^4)=\frac23h^5$.

## How large the error is

The missing cubic term means that the error starts with the fourth derivative. To find the constant, expand both the integral and the rule about $m$ for one panel of width $2h$. Odd powers cancel by symmetry:

```math
\begin{aligned}
\int_{m-h}^{m+h}f\,dx&=2hf+\frac{h^3}{3}f''+\frac{h^5}{60}f^{(4)}+\cdots,\\
\frac h3\bigl[f(m-h)+4f(m)+f(m+h)\bigr]&=2hf+\frac{h^3}{3}f''+\frac{h^5}{36}f^{(4)}+\cdots,
\end{aligned}
```

with every derivative taken at $m$. The first two terms agree. Subtract the third ones:

$$
\text{panel error}\approx\left(\frac1{60}-\frac1{36}\right)h^5f^{(4)}(m)=-\frac{h^5}{90}f^{(4)}(m).
$$

A more careful argument shows that this is exact, not just approximate, if $f^{(4)}$ is continuous and evaluated at a suitable point $\xi$ of the panel instead of at $m$.

There are $n/2$ such panels, each of width $2h$. Summing them turns $2h\thinspace f^{(4)}$ into an integral, as in the previous notes:

```math
\int_a^b f\,dx-S_n\approx-\frac{h^4}{180}\bigl[f'''(b)-f'''(a)\bigr],
\qquad
\left|\int_a^b f\,dx-S_n\right|\le\frac{b-a}{180}h^4\max_{[a,b]}\lvert f^{(4)}\rvert.
```

The rule is *fourth-order accurate*: halving $h$ divides the error by about sixteen. For $1/x$ we have $f'''(x)=-6/x^4$, so $f'''(2)-f'''(1)=5.625$ and the prediction is $-h^4/32$:

| $n$ | $S_n$ | error $\ln2-S_n$ | predicted $-h^4/32$ |
| --: | --: | --: | --: |
| $2$ | $0.69444444$ | $-1.30\times10^{-3}$ | $-1.95\times10^{-3}$ |
| $4$ | $0.69325397$ | $-1.07\times10^{-4}$ | $-1.22\times10^{-4}$ |
| $8$ | $0.69315453$ | $-7.35\times10^{-6}$ | $-7.63\times10^{-6}$ |
| $16$ | $0.69314765$ | $-4.72\times10^{-7}$ | $-4.77\times10^{-7}$ |
| $32$ | $0.69314721$ | $-2.97\times10^{-8}$ | $-2.98\times10^{-8}$ |

![Errors of three rules on 1/x: two parallel lines of slope two and a steeper line of slope four that reaches rounding level](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/simpsons_rule_convergence.svg)

Midpoint and trapezoid run side by side, a factor of two apart. Simpson's line is twice as steep, and the gap keeps widening. It flattens near $10^{-16}$ because double precision has no more digits to give, at a point where the other two still have errors of about $10^{-9}$.

## Estimating the error without the exact answer

In practice the exact integral is unknown, but the factor sixteen can be used against itself. Compute $S_n$ and $S_{2n}$. If the error of $S_{2n}$ is $E$, then the error of $S_n$ is about $16E$, and the difference between the two results is about $15E$. Hence

```math
\int_a^b f\,dx-S_{2n}\approx\frac{S_{2n}-S_n}{15}.
```

For $\ln2$ with $n=4$ this gives $(0.69315453-0.69325397)/15=-6.63\times10^{-6}$. The true error of $S_8$ is $-7.35\times10^{-6}$, so the estimate is right to about 10%. Adding it as a correction improves the result once more, to an error of $-7.2\times10^{-7}$.

### Adaptive Simpson

The same estimate can be made panel by panel. Adaptive Simpson keeps a panel if its estimated error is small enough and otherwise cuts it in two, so samples collect where the function is difficult. On $\int_0^1\sqrt x\thinspace dx$ with tolerance $10^{-6}$, a basic version uses $105$ samples, $77$ of them in the first tenth of the interval, and ends with an error of $2.7\times10^{-7}$. The uniform rule needs more than $4000$ subintervals to do as well.

The repository does not include an adaptive version. For real work use `scipy.integrate.quad`, which is adaptive and is built on more accurate rules. Be aware that every such estimate looks only at the samples: if all of them miss a narrow spike, the two results agree and both are wrong.

## When Simpson's rule loses its advantage

Everything above relied on four continuous derivatives. The left plot shows a function with a corner, $\lvert x-0.3\rvert$ on $[0,1]$.

![Simpson and trapezoid have the same slope on a function with a corner, and Simpson is far worse on a periodic function](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/4_integration/resources/plots/simpsons_rule_limits.svg)

Simpson's rule integrates every straight piece exactly, but the one panel that contains the corner contributes an error proportional to $h^2$. Both rules are now second order. At $n=1024$ the errors are $1.0\times10^{-7}$ for Simpson and $1.5\times10^{-7}$ for the trapezoid, hardly a difference. The remedy is to split the integral at $0.3$; each half is then a straight line and both rules are exact.

The right plot is more surprising. On the smooth periodic function $e^{\cos x}$ over one period, Simpson with $n=8$ has an error of $0.011$, and the trapezoidal rule with the same samples $1.3\times10^{-6}$. The trapezoidal errors are not of the form $ch^2$ here, so there is nothing to cancel. Since $S_n=\frac{4T_n-T_{n/2}}{3}$, Simpson's rule merely mixes in the much worse result from half as many samples.

## In code

```python
x = np.linspace(a, b, n + 1)
y = np.array([f(xi) for xi in x])
h = (b - a) / n
return (h / 3) * (y[0] + y[-1] + 4 * np.sum(y[1:-1:2]) + 2 * np.sum(y[2:-2:2]))
```

The slice `y[1:-1:2]` picks the odd points and `y[2:-2:2]` the even interior points. `simpson_rule` calls `f` at one point at a time, so ordinary scalar functions work, at the price of a slower loop for large $n$. An odd or non-positive $n$ raises a `ValueError`. `simpson_rule_multidim` uses products of the same weights on a grid of $(n+1)^d$ points.

If measured data come with an odd number of equal intervals, use the trapezoidal rule on the last one, or call `scipy.integrate.simpson`, which handles that case and unequal spacing with a corrected formula.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/4_integration/simpson/implementation/simpson_rule.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/4_integration/simpson/examples/example.ipynb)

## When to use it

Simpson's rule is the default among the simple rules for a smooth function that you can evaluate where you like. Prefer the [trapezoidal rule](https://github.com/djeada/Numerical-Methods/blob/master/notes/4_integration/trapezoidal_rule.md) for smooth periodic functions, irregular tables and noisy data, and the [midpoint rule](https://github.com/djeada/Numerical-Methods/blob/master/notes/4_integration/midpoint_rule.md) when an endpoint is singular. In many dimensions, turn to [Monte Carlo integration](https://github.com/djeada/Numerical-Methods/blob/master/notes/4_integration/monte_carlo.md).
