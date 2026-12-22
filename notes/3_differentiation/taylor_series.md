# Taylor Series

Suppose you know everything about a function at one point: its value, its slope, its curvature, and so on. How much can you say about it elsewhere? Taylor's answer is to build the polynomial that agrees with the function in all of those respects at the one point, and to use it nearby. Polynomials need only addition and multiplication, so this turns functions such as $e^x$ and $\sin x$ into something a computer can evaluate.

The second half of the answer matters even more for numerical work: a formula for the error. Nearly every accuracy statement in these notes, from "the forward difference is first order" to the convergence of Newton's method, is a Taylor expansion with its remainder kept in view.

## Building the polynomial

We want a polynomial that imitates $f$ near a chosen centre $a$. Write it in powers of the distance from the centre:

$$
P_n(x)=c_0+c_1(x-a)+c_2(x-a)^2+\cdots+c_n(x-a)^n.
$$

Setting $x=a$ kills every term but the first, so matching the value requires $c_0=f(a)$. Differentiate once and set $x=a$ again: $c_1=f'(a)$. After $k$ derivatives, the term $c_k(x-a)^k$ has become the constant $k(k-1)\cdots1\cdot c_k=k!\thinspace c_k$, lower powers have vanished, and higher powers are zero at $a$. Matching the $k$-th derivative therefore forces $c_k=f^{(k)}(a)/k!$, and

$$
P_n(x)=\sum_{k=0}^{n}\frac{f^{(k)}(a)}{k!}(x-a)^k.
$$

This is the **Taylor polynomial** of degree $n$. The factorials are there only to undo what differentiation does to powers.

For $\sin x$ at $a=0$ the derivatives cycle through $0,1,0,-1$, which leaves

$$
\sin x\approx x-\frac{x^3}{3!}+\frac{x^5}{5!}-\frac{x^7}{7!}+\cdots
$$

![Taylor polynomials of sin x of degree 1, 5, 9 and 13, each leaving the curve further from the centre](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/3_differentiation/resources/plots/taylor_series_sine.svg)

All the information comes from the black dot at the origin. Each polynomial follows the sine for a while and then departs abruptly toward infinity, as polynomials must. Raising the degree does not improve the fit evenly. It extends the stretch over which the fit is good.

## How large is the remainder?

Call the error $R_n(x)=f(x)-P_n(x)$. The fundamental theorem of calculus gives the simplest case, $n=0$:

```math
f(x)=f(a)+\int_a^x f'(t)\,dt.
```

To bring out the next term, integrate by parts, choosing $-(x-t)$ as the antiderivative of $1$ so that the boundary term vanishes at $t=x$:

```math
\int_a^x f'(t)\,dt=\Bigl[-(x-t)f'(t)\Bigr]_a^x+\int_a^x(x-t)f''(t)\,dt=f'(a)(x-a)+\int_a^x(x-t)f''(t)\,dt.
```

The linear Taylor term has appeared, with a new integral as its error. Each further integration by parts peels off one more term. After $n$ of them,

```math
R_n(x)=\int_a^x\frac{(x-t)^n}{n!}f^{(n+1)}(t)\,dt.
```

The factor $(x-t)^n$ does not change sign between $a$ and $x$. If $f^{(n+1)}$ is continuous, the mean value theorem for integrals lets us take it outside, evaluated at some point $\xi$ between $a$ and $x$. The integral that remains is $(x-a)^{n+1}/(n+1)!$, so

$$
R_n(x)=\frac{f^{(n+1)}(\xi)}{(n+1)!}(x-a)^{n+1}.
$$

This is the **Lagrange form** of the remainder. It looks like the next term of the series, except that the derivative is taken at an unknown point $\xi$ instead of at $a$. We rarely know $\xi$, but we seldom need it. If $\lvert f^{(n+1)}\rvert\le M$ between $a$ and $x$, then

```math
\lvert R_n(x)\rvert\le\frac{M\,\lvert x-a\rvert^{n+1}}{(n+1)!}.
```

## Worked example: the square root of e

Compute $e^{0.5}$ from the expansion at $a=0$. Every derivative of $e^x$ is $e^x$, which equals $1$ at the origin, so the terms are $0.5^k/k!$. Each one is the previous term times $0.5/k$.

For the bound, the largest value of $e^t$ on $[0,0.5]$ is $e^{0.5}$. Using the number we are trying to compute would be cheating, but $e<4$ gives $e^{0.5}<2$, so $M=2$ will do.

| Degree $n$ | term $0.5^n/n!$ | sum $P_n(0.5)$ | actual error | bound $\dfrac{2\cdot0.5^{n+1}}{(n+1)!}$ |
| --: | --: | --: | --: | --: |
| $0$ | $1$ | $1$ | $0.648721$ | $1$ |
| $1$ | $0.5$ | $1.5$ | $0.148721$ | $0.25$ |
| $2$ | $0.125$ | $1.625$ | $0.023721$ | $0.041667$ |
| $3$ | $0.020833$ | $1.645833$ | $0.002888$ | $0.005208$ |
| $4$ | $0.002604$ | $1.648438$ | $0.000284$ | $0.000521$ |
| $5$ | $0.000260$ | $1.648698$ | $0.000023$ | $0.000043$ |

The exact value is $1.648721$. The bound is never more than twice the true error, and it was available before we knew the answer. To guarantee six correct decimals, increase $n$ until the bound falls below $5\times10^{-7}$; that happens at $n=7$.

![True error of the exponential polynomials against degree, with the remainder bound as a line, for x = 0.5, 1 and 4](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/3_differentiation/resources/plots/taylor_series_remainder.svg)

The lines are the bound with the sharpest constant, $M=e^x$. For $x=0.5$ and $x=1$ the error drops from the start and the curves bend downward, because the factorial grows faster than any power. For $x=4$ the bound first *rises*: while $n+1<4$, each step multiplies it by $4/(n+1)>1$. The factorial still wins, but it needs degree 20 to reach an error of $10^{-7}$, which $x=0.5$ reaches at degree 7. The practical moral is to stay close to the centre.

## Order notation and finite differences

In numerical methods we usually keep the degree fixed and let the distance $h=x-a$ shrink. The remainder bound then says that the error is at most a constant times $h^{n+1}$, abbreviated $O(h^{n+1})$. With $n=1$,

$$
f(a+h)=f(a)+hf'(a)+\frac{h^2}{2}f''(\xi).
$$

Solving this for $f'(a)$ is all it takes to derive the [forward difference](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/forward_difference.md) and its error. Subtracting the expansion of $f(a-h)$ from that of $f(a+h)$ gives the [central difference](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/central_difference.md).

These arguments use a *finite* expansion. They need only $n+1$ continuous derivatives. They do not need the infinite series to converge, which is a separate and more delicate question.

## When the infinite series fails

Letting $n\to\infty$ gives the **Taylor series**. For $e^x$, $\sin x$ and $\cos x$ it converges to the function for every $x$. The logarithm behaves differently. At the centre $a=0$,

$$
\ln(1+x)=x-\frac{x^2}{2}+\frac{x^3}{3}-\frac{x^4}{4}+\cdots
$$

Here the derivatives grow like factorials and cancel the $n!$ in the denominators, so nothing is left to tame the powers of $x$. The ratio of successive terms is

$$
\left\lvert\frac{x^{n+1}/(n+1)}{x^n/n}\right\rvert=\lvert x\rvert\frac{n}{n+1}\longrightarrow\lvert x\rvert.
$$

If $\lvert x\rvert<1$ the terms shrink geometrically and the series converges. If $\lvert x\rvert>1$ they eventually grow and it diverges. The number $1$ is the **radius of convergence**. Compare the error $P_n(x)-\ln(1+x)$ on either side of it:

| Degree | error at $x=0.5$ | error at $x=1$ | error at $x=1.2$ |
| --: | --: | --: | --: |
| $5$ | $1.8\times10^{-3}$ | $9.0\times10^{-2}$ | $0.25$ |
| $10$ | $-3.0\times10^{-5}$ | $-4.8\times10^{-2}$ | $-0.32$ |
| $20$ | $-1.5\times10^{-8}$ | $-2.4\times10^{-2}$ | $-1.02$ |
| $40$ | $-7.5\times10^{-15}$ | $-1.2\times10^{-2}$ | $-19.8$ |

Inside the radius, twenty more terms buy six more digits. At $x=1$, on the boundary, the series converges to $\ln2$ but painfully: a thousand terms still leave an error of $5\times10^{-4}$. At $x=1.2$ more work makes the answer worse.

![Taylor polynomials of ln(1+x) and 1/(1+x^2) match the function inside the shaded interval from -1 to 1 and diverge outside it](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/3_differentiation/resources/plots/taylor_series_radius.svg)

In the left panel the culprit is visible. $\ln(1+x)$ has a singularity at $x=-1$, and the series converges only up to that distance from the centre, on *both* sides. In the right panel $1/(1+x^2)$ is perfectly smooth on the whole real line, and still the polynomials turn away at $\pm1$. The obstacle is off the axis: in the complex plane the function is infinite at $x=\pm i$, which is also at distance $1$ from the origin. In general, the radius reaches to the nearest singularity, real or complex.

The remedy is to choose a better centre, or to rewrite the problem. For example $\ln2=-\ln\frac12$, and the series for $\ln(1-\frac12)$ converges geometrically.

Convergence is not even enough. The function

```math
f(x)=\begin{cases}e^{-1/x^2},&x\neq0,\\0,&x=0,\end{cases}
```

is so flat at the origin that all of its derivatives there are zero. Its Taylor series is $0+0+0+\cdots$. It converges everywhere, to the wrong function. A series represents $f$ at $x$ exactly when $R_n(x)\to0$. Functions for which this holds near every point are called *analytic*.

## When the arithmetic fails

The series for $e^x$ converges for every $x$, so $x=-20$ should be fine with enough terms. In double precision, 150 terms give about

$$
1.5\times10^{-8}\qquad\text{instead of}\qquad e^{-20}=2.06\times10^{-9}.
$$

The terms alternate in sign, and the largest is $20^{20}/20!\approx4.3\times10^7$. Storing a number of that size costs an absolute error of several times $10^{-9}$, already larger than the answer. The huge terms cancel each other, but their rounding errors stay behind. Computing $e^{20}$, where all terms are positive, and taking the reciprocal gives full accuracy. A small remainder is a statement about exact arithmetic only.

## In code

```python
def taylor_series(f, a, n, x, derivatives):
    k = np.arange(n)
    distance = np.float64(1) * np.asarray(x) - a
    factors = np.ones(np.shape(distance) + (n,), dtype=np.result_type(distance))
    factors[..., 1:] = distance[..., np.newaxis] / k[1:]
    terms = derivatives(k) * np.cumprod(factors, axis=-1)
    return np.sum(terms, axis=-1)
```

Three details are worth knowing. The argument `n` is the *number of terms*, so the polynomial has degree $n-1$. The function `derivatives` receives the whole array of orders $0,\dots,n-1$ and must return $f^{(k)}(a)$ for each; the argument `f` is accepted but not used. The weights $(x-a)^k/k!$ are built as a running product of $\frac{x-a}1,\frac{x-a}2,\frac{x-a}3,\dots$, just as we did by hand for $e^{0.5}$. Computing powers and factorials separately would fail for long series: $171!$ is already too large for double precision, while the quotient is small and harmless. The argument `x` may also be an array of points.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/3_derivatives/taylor_series/implementation/taylor_series.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/3_derivatives/taylor_series/examples/example.ipynb)

## When to use it

Use a Taylor polynomial when derivatives at one point are easy to get and you need accuracy near that point: small-angle approximations, starting values, and above all the analysis of other methods. If you need one approximation over a whole interval, spreading the information out does better than concentrating it at the centre. That is the subject of [interpolation](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/interpolation.md).
