# Cubic Spline Interpolation

Before computers, ship designers drew smooth hull lines with a thin flexible strip of wood called a spline. They pinned it at a few points and let it settle. The strip passes through every pin, and between the pins it bends as little as it can.

A cubic spline is the mathematical version of that strip. It uses a separate cubic on each interval and joins them so well that the eye cannot find the seams. It avoids the corners of [linear interpolation](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/linear_interpolation.md) and the wild swings of a [single high-degree polynomial](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/lagrange_polynomial_interpolation.md), and it costs hardly more than either.

## What we ask for

Let $x_0<x_1<\cdots<x_n$ be the *knots* with values $y_i$, and let $h_i=x_{i+1}-x_i$ be the interval widths. On each of the $n$ intervals we use a cubic $S_i(x)$, which has four coefficients, so there are $4n$ unknowns in total. We require that

- each piece hits the data at both of its ends, which gives $2n$ equations;
- neighbouring pieces have equal slopes at the $n-1$ interior knots;
- neighbouring pieces have equal second derivatives there as well.

That is $2n+2(n-1)=4n-2$ equations, two fewer than needed. The missing two are a choice about the ends. The *natural* spline sets $S''(x_0)=S''(x_n)=0$. This is what a wooden strip does beyond its last pin: nothing bends it there, so it runs straight. Note that the *curvature* is zero at the ends, not the slope.

## From $4n$ unknowns to a small linear system

Solving for $4n$ coefficients at once would work, but there is a neater route. Take as unknowns the second derivatives at the knots,

$$
M_i=S''(x_i).
$$

A cubic has a straight line as its second derivative, so once we know $M_i$ and $M_{i+1}$ we know $S''$ on the whole interval by linear interpolation:

```math
S_i''(x)=M_i\,\frac{x_{i+1}-x}{h_i}+M_{i+1}\,\frac{x-x_i}{h_i}.
```

This already makes the second derivatives agree at the knots. Integrate twice. The two integration constants are fixed by the two end values $y_i$ and $y_{i+1}$, and the result is

```math
\begin{aligned}
S_i(x)={}&\frac{M_i}{6h_i}(x_{i+1}-x)^3+\frac{M_{i+1}}{6h_i}(x-x_i)^3\\
&+\Bigl(y_i-\frac{M_ih_i^2}{6}\Bigr)\frac{x_{i+1}-x}{h_i}+\Bigl(y_{i+1}-\frac{M_{i+1}h_i^2}{6}\Bigr)\frac{x-x_i}{h_i}.
\end{aligned}
```

To check the value at $x=x_i$, note that the first cubic term equals $M_ih_i^2/6$, which cancels the correction next to $y_i$ and leaves $y_i$.

Only the slopes remain. Let $d_i=(y_{i+1}-y_i)/h_i$ be the slope of the chord. Differentiating at the two ends gives

$$
S_i'(x_i)=d_i-\frac{h_i}{6}(2M_i+M_{i+1}),\qquad
S_i'(x_{i+1})=d_i+\frac{h_i}{6}(M_i+2M_{i+1}).
$$

At knot $x_i$ the piece on the left ends with slope $S_{i-1}'(x_i)$ and the piece on the right starts with $S_i'(x_i)$. Set them equal, collect the $M$ terms and multiply by six:

```math
h_{i-1}M_{i-1}+2(h_{i-1}+h_i)M_i+h_iM_{i+1}=6\,(d_i-d_{i-1}),\qquad i=1,\ldots,n-1.
```

The right-hand side is the change in chord slope at the knot. Where the data run straight it is zero and nothing forces the curve to bend.

Each equation involves only three neighbouring unknowns, so the matrix is *tridiagonal*. Its diagonal entry $2(h_{i-1}+h_i)$ is twice the sum of the other two in the row. This diagonal dominance guarantees a unique solution, and it lets elimination run without row exchanges.

## Worked example

Fit a natural spline to

| $x$ | $0$ | $1$ | $2$ | $4$ | $5$ |
| --- | --: | --: | --: | --: | --: |
| $y$ | $0$ | $2$ | $1$ | $3$ | $2$ |

**Step 1: widths and chord slopes.** The widths are $h=(1,1,2,1)$ and the slopes are $d=(2,-1,1,-1)$.

**Step 2: set up the system.** With $M_0=M_4=0$, the three interior equations are

```math
\begin{bmatrix}4&1&0\\1&6&2\\0&2&6\end{bmatrix}
\begin{bmatrix}M_1\\M_2\\M_3\end{bmatrix}
=6\begin{bmatrix}-1-2\\1-(-1)\\-1-1\end{bmatrix}
=\begin{bmatrix}-18\\12\\-12\end{bmatrix}.
```

**Step 3: eliminate downward.** Subtract $\tfrac14$ of row 1 from row 2, which becomes $5.75M_2+2M_3=16.5$. Subtract $2/5.75$ of this from row 3, which becomes $5.304348M_3=-17.739130$.

**Step 4: substitute back.**

$$
M_3=-3.344262,\qquad M_2=\frac{16.5-2M_3}{5.75}=4.032787,\qquad M_1=\frac{-18-M_2}{4}=-5.508197.
$$

**Step 5: evaluate.** For $x=3$, the middle of the third interval, $h_2=2$ and all distances to the knots are $1$, so

$$
S(3)=\frac{M_2+M_3}{12}+\frac12\Bigl(1-\frac{4M_2}{6}\Bigr)+\frac12\Bigl(3-\frac{4M_3}{6}\Bigr)=1.827869.
$$

A straight line between the two knots would give $2$. SciPy's `CubicSpline` with `bc_type="natural"` returns the same $M_i$ and the same value.

![The worked spline with its slope and piecewise linear curvature](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/cubic_spline_joins.svg)

The colours alternate between the four cubics. In the top two panels the joins cannot be seen. In the bottom panel the curvature is visibly a chain of straight segments through the $M_i$ we just computed, zero at both ends. The third derivative therefore jumps at the knots. That jump is the only trace of the seams.

## The least bent curve

The claim about the wooden strip can be proved. Among all twice-differentiable curves through the data, the natural spline has the smallest value of $\int (g'')^2\thinspace dx$, a measure of total bending.

Let $g$ be any other such curve and write $g=S+e$, where $e$ is zero at every knot. Then

$$
\int (g'')^2=\int (S'')^2+2\int S''e''+\int (e'')^2 .
$$

Integrate the middle term by parts. The boundary part $S''e'$ vanishes because $S''=0$ at both ends, which leaves $-2\int S'''e'$. On each interval $S'''$ is constant, and $\int e'$ over the interval is the change in $e$ between two knots, which is zero. So the middle term disappears and $\int(g'')^2\ge\int(S'')^2$.

For the worked example the spline has bending $31.3$. The polynomial of degree four through the same five points has $99.8$.

## How accurate is it?

If the data are samples of a smooth function, the error away from the ends shrinks like $h^4$: halve the spacing and the error drops by a factor of sixteen. At the ends the boundary condition matters. Setting $S''=0$ where the true function has $f''\ne0$ is a small lie, and near the ends it costs two orders.

![Largest spline error against knot spacing for three end conditions](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/cubic_spline_convergence.svg)

For $\sin2\pi x$ the second derivative really is zero at $0$ and $1$, and the natural spline (orange) converges with slope four. For $e^x$ it is not, and the red line has slope two. Supplying the true end slopes instead (aqua) restores fourth order for the same function. With $16$ intervals the largest error for $e^x$ is $5.2\times10^{-4}$ with natural ends and $1.1\times10^{-7}$ with the right slopes, almost five thousand times smaller. In the middle half of the interval the natural spline is accurate as well: its error there is only $2.6\times10^{-6}$.

A tiny example makes the point by hand. Sample $f(x)=x^2$ at $0,1,2$. A cubic can represent $x^2$ exactly, yet the natural spline returns $S(0.5)=0.3125$ instead of $0.25$, because it insists on zero curvature where the parabola has $f''=2$.

If you know the end slopes, use them; this is the *clamped* spline. If you know nothing about the ends, the *not-a-knot* condition is usually better than the natural one. It asks the first two pieces to be the same cubic, and likewise the last two. It is SciPy's default, so remember to match conditions when comparing programs. For data that repeat, use a *periodic* spline.

## Overshoot, and how far a change travels

A smooth curve cannot turn sharply, so near a jump in the data a spline swings past it.

![A spline ringing around a step, and the fading influence of one raised value](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/cubic_spline_overshoot.svg)

On the left the data only take the values $0$ and $1$, but the spline dips to $-0.108$ and rises to $1.108$. If $y$ is a concentration or a probability, that is an impossible result. The dashed curve is a monotone interpolant, `PchipInterpolator` in SciPy. It gives up continuity of the second derivative and in return never leaves the range of neighbouring data.

The right panel answers a different question. All the $M_i$ come from one linear system, so changing one value changes the whole curve. How much? Raise a single value by one and the disturbance changes sign at every knot. Far from the boundary the equation $M_{i-1}+4M_i+M_{i+1}=0$ has solutions $M_i=r^i$ with $r^2+4r+1=0$, so $r=-2+\sqrt3\approx-0.268$. The effect shrinks by a factor of nearly four per interval, and ten intervals away it is a few millionths. In practice a spline is local.

## In code

The repository solves the tridiagonal system with the Thomas algorithm, which is the elimination from Steps 3 and 4 in loop form:

```python
for i in range(1, n - 1):
    l[i] = 2 * (x_data[i + 1] - x_data[i - 1]) - h[i - 1] * mu[i - 1]
    mu[i] = h[i] / l[i]
    z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i]

M = np.zeros(n)
for j in range(n - 2, 0, -1):
    M[j] = z[j] - mu[j] * M[j + 1]
```

Here `n` counts the points and `alpha` holds the right-hand sides. Both loops touch each knot once, so building the spline takes $O(n)$ time and memory. `cubic_spline(x, y)` returns a function. Each call finds the interval by binary search and evaluates one cubic. It needs at least three points with strictly increasing $x$, always uses natural ends, and raises an error outside the data instead of extrapolating.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/cubic_spline/implementation/cubic_spline.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/cubic_spline/examples/example.ipynb)

## When to use it

A cubic spline is the sensible default for one-dimensional data that are accurate and come from something smooth: tabulated functions, trajectories, calibration curves. It also gives usable first derivatives, and second derivatives of moderate quality.

Use linear interpolation or PCHIP when overshoot is not allowed. Use a smoothing spline or [least squares](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/least_squares.md) when the data are noisy, since an interpolating spline bends itself to hit every error. For scattered points in the plane, the same least-bending idea leads to the [thin-plate spline](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/thin_plate_spline_interpolation.md).
