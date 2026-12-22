# Newton Polynomial Interpolation

Suppose you have interpolated four measurements with a cubic and a fifth measurement arrives. Must you start again? With the Newton form you add one term and keep everything else.

The polynomial itself is not new. Only one polynomial of degree at most $n$ passes through $n+1$ points, and it is the same one that the [Lagrange form](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/lagrange_polynomial_interpolation.md) describes. What Newton's form changes is how it is built: point by point, each step correcting what the previous one got wrong. As a bonus, the size of the last correction tells you roughly how accurate the result is.

## Correcting one point at a time

Start with a single point $(x_0,y_0)$. The simplest interpolant is the constant $P_0(x)=y_0$.

Now add $(x_1,y_1)$. The constant misses it by $y_1-y_0$. We want to repair that without disturbing the value at $x_0$, so the repair must vanish at $x_0$. The simplest such function is a multiple of $(x-x_0)$. For the third point the repair must vanish at both $x_0$ and $x_1$, so it is a multiple of $(x-x_0)(x-x_1)$, and so on:

$$
P_n(x)=a_0+a_1(x-x_0)+a_2(x-x_0)(x-x_1)+\cdots+a_n(x-x_0)\cdots(x-x_{n-1}).
$$

Each coefficient follows from the requirement that the new point is hit. If $P_{k-1}$ matches the first $k$ points, then

$$
a_k=\frac{y_k-P_{k-1}(x_k)}{(x_k-x_0)(x_k-x_1)\cdots(x_k-x_{k-1})},
$$

the discrepancy at the new point divided by the value of the new product there. The denominator is not zero as long as the nodes are distinct.

![Three steps of Newton interpolation, each new term removing the discrepancy at one new point](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/newton_appending_points.svg)

In each panel the dashed curve is the interpolant before the red point arrives, and the red bar is what it misses by. The orange curve is the corrected one. Check that orange and dashed always cross at the black points: the old conditions are untouched.

## The divided-difference table

There is a tidier way to get the coefficients. Write $f[x_i]=y_i$, and define *divided differences* recursively:

$$
f[x_i,\ldots,x_{i+k}]=\frac{f[x_{i+1},\ldots,x_{i+k}]-f[x_i,\ldots,x_{i+k-1}]}{x_{i+k}-x_i}.
$$

With two arguments this is the slope of a secant. With three it is a change of slope divided by a distance, a measure of curvature, and so on. The coefficients we need are the ones that start at $x_0$: $a_k=f[x_0,\ldots,x_k]$.

To see why, call $p$ the interpolant through $x_0,\ldots,x_{k-1}$ and $q$ the one through $x_1,\ldots,x_k$. The combination

```math
\frac{(x-x_0)\,q(x)+(x_k-x)\,p(x)}{x_k-x_0}
```

matches all $k+1$ points. At $x_0$ only $p$ survives, at $x_k$ only $q$ survives, and at any node in between both agree and the weights add up to one. By uniqueness it is $P_k$. Compare the coefficients of $x^k$: on the left-hand side we have the difference of the leading coefficients of $q$ and $p$ divided by $x_k-x_0$, and the leading coefficient of $P_k$ is $a_k$. That is exactly the recursion.

## Worked example by hand

Take $(0,1)$, $(1,3)$, $(2,2)$ and $(4,5)$. Write the data in the second column and compute each further column from the one before it.

| $x_i$ | $f[x_i]$ | first | second | third |
| --: | --: | --: | --: | --: |
| $0$ | $\mathbf{1}$ | | | |
| $1$ | $3$ | $\mathbf{2}$ | | |
| $2$ | $2$ | $-1$ | $\mathbf{-1.5}$ | |
| $4$ | $5$ | $1.5$ | $0.8333$ | $\mathbf{0.5833}$ |

The first differences are $\frac{3-1}{1-0}=2$, $\frac{2-3}{2-1}=-1$ and $\frac{5-2}{4-2}=1.5$. The second ones divide by the distance between the *outer* nodes:

$$
\frac{-1-2}{2-0}=-1.5,\qquad \frac{1.5-(-1)}{4-1}=0.8333,
$$

and the third is $\frac{0.8333-(-1.5)}{4-0}=0.5833$. The coefficients are the bold entries on the diagonal, so

```math
P_3(x)=1+2x-1.5\,x(x-1)+0.5833\,x(x-1)(x-2).
```

At $x=1.5$ the terms are

$$
1+3-1.125-0.21875=2.65625.
$$

Stop after three terms and you have $2.875$, the value found from the first three points in the Lagrange note. The fourth point only added the final $-0.21875$. The correction formula agrees with the table: the parabola gives $P_2(4)=-9$, the discrepancy is $5-(-9)=14$, the product is $4\cdot3\cdot2=24$, and $14/24=0.5833$.

## The error, and how to estimate it

Treat the query $x$ itself as one more node with the true value $f(x)$. The Newton form through all $n+2$ points passes through $f(x)$, so

```math
f(x)-P_n(x)=f[x_0,\ldots,x_n,x]\;(x-x_0)\cdots(x-x_n).
```

This is exact, with no assumption on smoothness. If $f$ has $n+1$ continuous derivatives, comparison with the error formula in the Lagrange note shows that

$$
f[x_0,\ldots,x_n,x]=\frac{f^{(n+1)}(\xi)}{(n+1)!}
$$

for some $\xi$ among the nodes and $x$. Divided differences are scaled derivatives.

We cannot compute the divided difference that contains $f(x)$. But if we add a real node $x_{n+1}$, its term uses $f[x_0,\ldots,x_n,x_{n+1}]$ in place of $f[x_0,\ldots,x_n,x]$, and for a smooth function the two are similar. So **the next term estimates the current error**.

Here is $\ln 2.5=0.916291$, computed from a table of logarithms by adding the nodes $2,3,4,1,5$ in that order:

| points used | $P(2.5)$ | true error | next term |
| --: | --: | --: | --: |
| $1$ | $0.693147$ | $0.223144$ | $0.202733$ |
| $2$ | $0.895880$ | $0.020411$ | $0.014723$ |
| $3$ | $0.910603$ | $0.005688$ | $0.010619$ |
| $4$ | $0.921221$ | $-0.004931$ | $-0.002734$ |
| $5$ | $0.918487$ | $-0.002196$ | $-0.001021$ |

The estimate has the right sign every time and is within a factor of about two. That is good enough for a stopping rule: keep adding points until the next term is below the tolerance.

![True error and next Newton term for ln 2.5 as points are added](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/newton_error_estimate.svg)

With more points the two curves continue to fall together, though they drift apart slowly. By seven points the estimate is almost three times too optimistic, because the new nodes lie far from $2.5$ and the logarithm's higher derivatives differ a lot between there and here. Treat the next term as an order of magnitude, not as a guarantee.

## The order of the nodes matters

On paper the nodes may be taken in any order. In floating-point arithmetic the order can decide between sixteen correct digits and none.

![Interpolating the exponential at Chebyshev nodes: left-to-right order fails beyond 45 nodes, Leja order does not](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/newton_node_order.svg)

Both curves interpolate $e^x$ on $[-1,1]$ at the same Chebyshev nodes, so in exact arithmetic they are the same polynomial. Sorted from left to right, the first terms describe only the left end of the interval, extrapolate badly to the right, and must be cancelled by huge later terms. With $61$ nodes the largest coefficient is about $2.8\times10^5$ and the error is $10^{-4}$. With $81$ nodes the error is near $7\times10^4$.

The *Leja order* starts with the node farthest from zero and then always picks the node whose product of distances to the chosen ones is largest. The nodes jump around the interval and cover it evenly at every stage, and the error stays near $10^{-15}$. If you need a rule of thumb without computing products, avoid adding neighbours one after another.

Ordering does not cure bad *positions*. With equally spaced nodes and high degree, Newton's polynomial shows the same Runge oscillations as Lagrange's, because it is the same polynomial. Nodes that nearly coincide are also dangerous when the data are noisy: with errors up to $\delta$, a first difference over a distance $h$ can be off by $2\delta/h$, and for $\delta=10^{-4}$ and $h=10^{-3}$ that is already $0.2$.

## Equally spaced nodes

When $x_i=x_0+ih$, all the denominators are multiples of $h$. With forward differences $\Delta y_i=y_{i+1}-y_i$, applied repeatedly, the recursion collapses to

```math
f[x_i,\ldots,x_{i+k}]=\frac{\Delta^ky_i}{k!\,h^k},
```

and in the variable $s=(x-x_0)/h$ the powers of $h$ cancel:

```math
P_n(x)=y_0+s\,\Delta y_0+\frac{s(s-1)}{2!}\Delta^2y_0+\frac{s(s-1)(s-2)}{3!}\Delta^3y_0+\cdots.
```

For $(0,1),(1,3),(2,2)$ this reads $1+2s-\tfrac32s(s-1)$, as in the table.

Gauss preferred to start from the middle of the table and work outward, for the same reason that Leja order works: terms that use nearby data first are small sooner. If $m$ is the central index and $t=(x-x_m)/h$, his backward formula takes the nodes in the order $m,m-1,m+1,m-2,m+2,\ldots$:

```math
P(x)=y_m+t\,\Delta y_{m-1}+\frac{(t+1)t}{2!}\Delta^2y_{m-1}+\frac{(t+1)t(t-1)}{3!}\Delta^3y_{m-2}+\cdots.
```

For the values $2,\thinspace3.5,\thinspace5,\thinspace5.8,\thinspace6$ at $x=0,1,2,3,4$ and the query $1.5$ we have $m=2$, $t=-0.5$, and the terms

$$
5-0.75+0.0875-0.04375+0.01875=4.3125.
$$

Already the second partial sum, $4.25$, is close. The repository implements Gauss's formulas in [gaussian_interpolation.py](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/gaussian_interpolation/implementation/gaussian_interpolation.py). Despite the name they have nothing to do with Gaussian bell curves.

## In code

The table needs only one array. Each pass overwrites a column with the next one:

```python
divided_diff = y_data.astype(np.result_type(y_data.dtype, float))
for j in range(1, n):
    divided_diff[j:n] = (divided_diff[j:n] - divided_diff[j - 1 : n - 1]) / (
        x_data[j:n] - x_data[0 : n - j]
    )

result = divided_diff[0]
product = 1.0
for i in range(1, n):
    product *= point - x_data[i - 1]
    result += divided_diff[i] * product
```

NumPy evaluates the whole right-hand side before storing anything. If you write the inner update as an explicit loop, run it from the last index down to $j$, or you will overwrite values that are still needed.

Building the coefficients takes $O(n^2)$ operations and evaluating takes $O(n)$. The function rebuilds the table on every call, which is fine for a demonstration but wasteful for many queries: keep the coefficients instead. Appending a point to stored coefficients costs only $O(n)$. The evaluation can also be nested, starting from the last coefficient and repeating `value = a[k] + (x - x_data[k]) * value`, which needs one multiplication per node instead of two.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/newton_polynomial/implementation/newton_polynomial.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/newton_polynomial/examples/example.ipynb)

## When to use it

Choose Newton's form when points arrive one by one, when you want to raise the degree until the answer settles, or when you work by hand. Its divided differences also turn up elsewhere: the [secant method](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/secant_method.md) follows a first divided difference to a root, for instance.

For a fixed set of well-placed nodes and many queries, the barycentric Lagrange formula is just as fast and does not depend on the order of the nodes. For a long table on a regular grid, use a [cubic spline](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/cubic_spline_interpolation.md).
