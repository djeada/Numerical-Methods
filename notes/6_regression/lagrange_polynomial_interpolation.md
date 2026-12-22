# Lagrange Polynomial Interpolation

Through two points there is exactly one straight line, through three points exactly one parabola, and through $n+1$ points exactly one polynomial of degree at most $n$. The Lagrange form writes that polynomial down directly from the data, without solving any equations.

The idea is to split the job. For each node, build a polynomial that equals one at that node and zero at all the others. Multiply it by the data value there, and add everything up. At any node, all terms but one are switched off, so the sum has the right value.

## Building the switches

Let the nodes $x_0,x_1,\ldots,x_n$ be distinct, with data values $y_0,\ldots,y_n$. We want a polynomial $L_j$ with

$$
L_j(x_j)=1,\qquad L_j(x_i)=0\quad\text{for } i\ne j.
$$

To force zeros at the other nodes, multiply the factors $(x-x_m)$ for every $m\ne j$. At $x=x_j$ this product has some nonzero value, so divide by that value:

```math
L_j(x)=\prod_{\substack{m=0\\m\ne j}}^{n}\frac{x-x_m}{x_j-x_m}.
```

The interpolating polynomial is then

```math
p_n(x)=\sum_{j=0}^{n}y_j\,L_j(x).
```

It is also the only one. If two polynomials of degree at most $n$ both match the data, their difference has degree at most $n$ and is zero at $n+1$ points. A nonzero polynomial cannot have more roots than its degree, so the difference is zero everywhere.

## Worked example

Take the points $(0,1)$, $(1,3)$ and $(2,2)$, and estimate the value at $x=1.5$.

**Step 1: write the basis polynomials.**

$$
L_0(x)=\frac{(x-1)(x-2)}{(0-1)(0-2)}=\frac{(x-1)(x-2)}{2},
$$

$$
L_1(x)=\frac{x(x-2)}{(1-0)(1-2)}=-x(x-2),\qquad
L_2(x)=\frac{x(x-1)}{(2-0)(2-1)}=\frac{x(x-1)}{2}.
$$

**Step 2: evaluate them at the query.**

$$
L_0(1.5)=-0.125,\qquad L_1(1.5)=0.75,\qquad L_2(1.5)=0.375.
$$

They add up to $1$, a quick check on the arithmetic.

**Step 3: combine with the data.**

$$
p(1.5)=1(-0.125)+3(0.75)+2(0.375)=2.875.
$$

Expanding the sum gives the same parabola in ordinary form, $p(x)=1+\tfrac72x-\tfrac32x^2$, and $1+5.25-3.375=2.875$ confirms the result.

![Three quadratic basis polynomials, and their weighted sum passing through the data](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/lagrange_basis_and_sum.svg)

On the left, follow any one curve: it reaches height one at its own node and passes through zero at the other two. On the right, each curve is scaled by its data value, and the orange sum passes through all three points.

Look also at $L_0$ between $1$ and $2$, where it is negative. The first data value enters the answer at $1.5$ with weight $-0.125$, so raising $y_0$ *lowers* the curve there. Because weights can be negative, the interpolant is not confined to the range of the data. This parabola peaks at $3.04$, slightly above the largest value $3$. In longer tables the effect can be enormous, as we will see.

## How large is the error?

Suppose the values are samples $y_i=f(x_i)$ of a function with $n+1$ continuous derivatives. The error $f-p_n$ is zero at every node, so it is natural to compare it with the simplest polynomial that has those zeros, the *node polynomial*

$$
\omega(x)=(x-x_0)(x-x_1)\cdots(x-x_n).
$$

Fix a query $x$ that is not a node, and pick the constant $K$ so that $g(s)=f(s)-p_n(s)-K\omega(s)$ vanishes at $s=x$. Now $g$ has $n+2$ zeros: the $n+1$ nodes and the query. Between neighbouring zeros $g'$ must vanish, so $g'$ has at least $n+1$ zeros, $g''$ at least $n$, and so on until $g^{(n+1)}$ has at least one, at some $\xi$.

Differentiate $n+1$ times. The polynomial $p_n$ disappears because its degree is at most $n$, and $\omega$, which starts with $s^{n+1}$, becomes the constant $(n+1)!$. So $0=f^{(n+1)}(\xi)-K(n+1)!$, which gives $K$. Setting $s=x$ yields

```math
f(x)-p_n(x)=\frac{f^{(n+1)}(\xi)}{(n+1)!}\;\omega(x).
```

Two separate things control the error: how wild the function is, through its high derivatives, and where the nodes are, through $\omega$.

As a check, interpolate $\ln x$ at $2,3,4$ and evaluate at $2.5$. The parabola gives $0.910603$, an error of $0.005688$, compared with $0.020411$ for a straight line through $2$ and $3$. The formula has $f'''(x)=2/x^3$ and $\omega(2.5)=(0.5)(-0.5)(-1.5)=0.375$, so the error must lie between

$$
\frac{2/4^3}{6}(0.375)=0.00195\qquad\text{and}\qquad\frac{2/2^3}{6}(0.375)=0.01563,
$$

and it does.

## When more points make it worse

It is tempting to conclude that a higher degree is always better. Runge's example shows otherwise. The function $f(x)=1/(1+25x^2)$ is smooth on $[-1,1]$. Interpolate it at eleven points in two ways.

![Degree 10 interpolants of Runge's function: wild edges with equal spacing, small ripples with Chebyshev nodes](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/lagrange_runge_phenomenon.svg)

With equal spacing the interpolant matches all eleven points and still shoots up to almost $2$ near the ends, where the function is about $0.04$. On the right the degree is the same and only the positions of the nodes have changed.

The better positions are the *Chebyshev nodes*

$$
x_k=\cos\left(\frac{(2k+1)\pi}{2n+2}\right),\qquad k=0,\ldots,n.
$$

They are the horizontal positions of points spread evenly around a half circle, so they crowd toward the ends of the interval. The reason they work is in $\omega$. With $\theta=\arccos x$, the function $\cos((n+1)\theta)$ is a polynomial in $x$ with leading coefficient $2^n$, and its zeros are exactly these nodes. Therefore $\omega(x)=2^{-n}\cos((n+1)\arccos x)$, which never exceeds $2^{-n}$ on $[-1,1]$. No other choice of $n+1$ nodes achieves a smaller maximum.

![The node polynomial for both node sets, and the error against degree](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/lagrange_node_placement.svg)

The left panel shows $\omega$ for eleven nodes. Equal spacing makes it tiny in the middle and large near the ends, up to $0.0085$. The Chebyshev version shares the burden evenly, with every ripple reaching $2^{-10}=0.00098$. The right panel shows the consequence as the degree rises: one error grows without limit, the other shrinks steadily.

| degree | largest error, equal spacing | largest error, Chebyshev |
| --: | --: | --: |
| $4$ | $0.438$ | $0.402$ |
| $10$ | $1.916$ | $0.109$ |
| $20$ | $59.8$ | $0.0153$ |
| $40$ | $1.05\times10^{5}$ | $2.9\times10^{-4}$ |

### Errors in the data are amplified too

If each $y_j$ is off by at most $\delta$, the interpolant moves by at most

```math
\delta\;\sum_{j=0}^{n}\lvert L_j(x)\rvert .
```

The maximum of that sum is the *Lebesgue constant*. For degree $10$ it is $29.9$ with equal spacing and $2.49$ with Chebyshev nodes. For degree $20$ it is $10987$ against $2.90$. So with 21 equally spaced samples, an error of $0.01$ in a single middle reading can shift the curve near the ends by $18$. This has nothing to do with rounding in the computer. It is a property of the nodes, and no clever formula removes it.

## A faster way to evaluate

Each $L_j$ is a product of $n$ fractions and there are $n+1$ of them, so the direct formula costs $O(n^2)$ operations per query. A small rearrangement does the expensive part only once.

All the products in $L_j$ are $\omega(x)$ with one factor missing. Collect the parts that do not depend on $x$ into the *barycentric weights*

```math
w_j=\prod_{\substack{m=0\\m\ne j}}^{n}\frac{1}{x_j-x_m},\qquad\text{so that}\qquad L_j(x)=\omega(x)\,\frac{w_j}{x-x_j}.
```

The basis polynomials always add up to one, because the constant $1$ interpolates the data $1,1,\ldots,1$ and the interpolant is unique. Dividing $p_n(x)=\sum_j y_jL_j(x)$ by $1=\sum_jL_j(x)$ cancels $\omega(x)$:

```math
p_n(x)=\frac{\displaystyle\sum_{j=0}^{n}\frac{w_j}{x-x_j}\,y_j}{\displaystyle\sum_{j=0}^{n}\frac{w_j}{x-x_j}}.
```

In the worked example the weights are $\tfrac12,-1,\tfrac12$. At $x=1.5$ the quotients $w_j/(x-x_j)$ are $\tfrac13,-2,-1$, and

$$
p(1.5)=\frac{\tfrac13(1)-2(3)-1(2)}{\tfrac13-2-1}=\frac{-7.6667}{-2.6667}=2.875,
$$

as before. After an $O(n^2)$ setup each query costs $O(n)$. When $x$ is itself a node, return the stored value instead of dividing by zero. This is what SciPy's `BarycentricInterpolator` does, and with Chebyshev nodes it works happily at degrees in the hundreds.

Avoid the seemingly obvious alternative of solving for the coefficients of $1,x,x^2,\ldots$ directly. For the integer nodes $2000,2001,\ldots,2005$ the matrix of that linear system has a condition number far beyond $10^{16}$, so double precision cannot be trusted to keep a single correct digit in the coefficients.

## In code

The repository evaluates the definition as it stands, which makes it easy to read next to the formula:

```python
P = 0.0
for i in range(n):
    L_i = 1.0
    for j in range(n):
        if j != i:
            L_i *= (point - x_data[j]) / (x_data[i] - x_data[j])
    P += y_data[i] * L_i
return P
```

Here `n` is the number of points, not the degree. Repeated nodes are rejected. Queries outside the data are accepted, so watching for extrapolation is up to you, and the growth of $\omega$ outside the nodes is even faster than near the ends.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/lagrange_polynomial/implementation/lagrange_polynomial.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/lagrange_polynomial/examples/example.ipynb)

## When to use it

The Lagrange form is the natural tool for deriving other methods. Integrating the $L_j$ gives quadrature weights, and differentiating them gives finite-difference formulas. For computing, use it in barycentric form when you may choose the nodes yourself, and choose them Chebyshev-like: for smooth functions very few methods converge faster.

If points arrive one at a time, the [Newton form](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/newton_polynomial.md) of the same polynomial is easier to extend. If the data come on a fixed equally spaced grid with more than about ten points, do not use a single polynomial at all. A [cubic spline](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/cubic_spline_interpolation.md) keeps the smoothness and avoids the oscillations.
