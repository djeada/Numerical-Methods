# Least Squares

Four measurements lie almost on a line, but not quite. No line passes through all of them, so which line should we draw? Least squares gives a definite answer: the one for which the *squares* of the vertical misses add up to the least.

The same idea fits any model whose unknowns enter linearly, whether a parabola, a sum of sines, or a formula with fifty predictors. In every case the answer comes from one small linear system. This note derives that system twice, once with calculus and once with geometry, and then looks at two things that go wrong in practice: lost digits and bad data points.

## The problem in matrix form

Suppose we model $y\approx\beta_0+\beta_1x$ and have $N$ observations $(x_i,y_i)$. Each observation asks for one equation $\beta_0+\beta_1x_i=y_i$. Written together,

```math
\underbrace{\begin{bmatrix}1&x_1\\1&x_2\\\vdots&\vdots\\1&x_N\end{bmatrix}}_{X}
\underbrace{\begin{bmatrix}\beta_0\\\beta_1\end{bmatrix}}_{\boldsymbol\beta}
\approx
\underbrace{\begin{bmatrix}y_1\\y_2\\\vdots\\y_N\end{bmatrix}}_{\mathbf y}.
```

There are more equations than unknowns, so in general they cannot all hold. The *design matrix* $X$ has one row per observation and one column per unknown. For a parabola add a column of $x_i^2$. The model is then curved in $x$ but still linear in $\boldsymbol\beta$, which is all that matters here. Let $p$ be the number of columns.

What each equation misses by is its *residual*, $r_i=y_i-(X\boldsymbol\beta)_i$. We choose $\boldsymbol\beta$ to minimize the *residual sum of squares*

$$
\mathrm{RSS}(\boldsymbol\beta)=\sum_{i=1}^Nr_i^2=\lVert\mathbf y-X\boldsymbol\beta\rVert^2 .
$$

![Two candidate lines with their squared residuals drawn as squares, and the bowl of RSS over all lines](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/least_squares_squares_and_bowl.svg)

In the first two panels each red square is one squared residual, and RSS is the total red area. The right panel shows all lines at once: every pair (intercept, slope) is a point, and the curves connect lines with equal RSS. RSS is a quadratic function of $\boldsymbol\beta$, so its graph is a bowl with a single lowest point. The ellipses are tilted because a larger intercept can partly be compensated by a smaller slope.

## The normal equations, by calculus

Multiply out the square:

$$
\mathrm{RSS}(\boldsymbol\beta)=\mathbf y^\top\mathbf y-2\boldsymbol\beta^\top X^\top\mathbf y+\boldsymbol\beta^\top X^\top X\boldsymbol\beta .
$$

At the bottom of the bowl all partial derivatives vanish. The gradient is $-2X^\top\mathbf y+2X^\top X\boldsymbol\beta$, so the minimizer $\hat{\boldsymbol\beta}$ satisfies the **normal equations**

```math
X^\top X\,\hat{\boldsymbol\beta}=X^\top\mathbf y .
```

However many observations there are, this is a system of only $p$ equations in $p$ unknowns.

## The same equations, by geometry

Think of $\mathbf y$ as one point in $N$-dimensional space. Every vector $X\boldsymbol\beta$ is a combination of the columns of $X$, and together these vectors form a flat subspace, the *column space*. Those are the only predictions the model can make. The best one is the point of the subspace closest to $\mathbf y$, and we find the closest point on a plane by dropping a perpendicular.

![The data vector, its projection onto the column space, and the perpendicular residual](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/least_squares_projection.svg)

With three observations we can draw it. Here the data $1,3,2$ at $x=0,1,2$ form the black vector. The blue sheet contains all straight-line predictions, and the nearest one is $(1.5,2,2.5)$, the line $1.5+0.5x$. The residual $(-0.5,1,-0.5)$ meets the sheet at a right angle.

Perpendicular to the subspace means perpendicular to every column of $X$:

$$
X^\top\mathbf r=X^\top(\mathbf y-X\hat{\boldsymbol\beta})=\mathbf 0 ,
$$

which is the normal equations again, and the reason for their name.

This view also proves that we have found a minimum, and when it is unique. For any other coefficients $\hat{\boldsymbol\beta}+\mathbf d$, Pythagoras gives

$$
\lVert\mathbf y-X(\hat{\boldsymbol\beta}+\mathbf d)\rVert^2=\lVert\mathbf r\rVert^2+\lVert X\mathbf d\rVert^2\ge\lVert\mathbf r\rVert^2 .
$$

Equality requires $X\mathbf d=\mathbf 0$. If the columns of $X$ are linearly independent, that forces $\mathbf d=\mathbf 0$ and the solution is unique. If they are dependent, several coefficient vectors give the same, still unique, fitted values.

## Worked example

Fit a line to $(0,1)$, $(1,2)$, $(2,2)$, $(3,4)$.

**Step 1: collect the sums.** For a line, the entries of $X^\top X$ and $X^\top\mathbf y$ are familiar sums:

```math
\begin{bmatrix}N&\sum x_i\\\sum x_i&\sum x_i^2\end{bmatrix}
=\begin{bmatrix}4&6\\6&14\end{bmatrix},\qquad
\begin{bmatrix}\sum y_i\\\sum x_iy_i\end{bmatrix}=\begin{bmatrix}9\\18\end{bmatrix}.
```

**Step 2: solve.** The determinant is $4\cdot14-6\cdot6=20$, so

$$
\hat\beta_0=\frac{14\cdot9-6\cdot18}{20}=0.9,\qquad \hat\beta_1=\frac{4\cdot18-6\cdot9}{20}=0.9 .
$$

**Step 3: check the residuals.**

| $x$ | $y$ | fitted $0.9+0.9x$ | residual | $x\cdot$ residual |
| --: | --: | --: | --: | --: |
| $0$ | $1$ | $0.9$ | $0.1$ | $0$ |
| $1$ | $2$ | $1.8$ | $0.2$ | $0.2$ |
| $2$ | $2$ | $2.7$ | $-0.7$ | $-1.4$ |
| $3$ | $4$ | $3.6$ | $0.4$ | $1.2$ |
| sum | | | $0$ | $0$ |

Both sums vanish: the residual is orthogonal to the column of ones and to the column of $x$ values. This is the best test of a least-squares code, because it needs no reference solution. The minimum is $\mathrm{RSS}=0.01+0.04+0.49+0.16=0.70$. The poor line in the figure, $1.7+0.35x$, has $2.21$.

### How certain are the coefficients?

If the observations carry independent random errors with standard deviation $\sigma$, repeating the experiment would scatter the coefficients with covariance matrix $\sigma^2(X^\top X)^{-1}$. We estimate $\sigma^2$ by $\mathrm{RSS}/(N-p)$, dividing by $N-p$ because $p$ degrees of freedom were spent on fitting. Here that is $0.70/2=0.35$, and the slope has standard error

$$
\sqrt{0.35\cdot\tfrac{4}{20}}=0.26 .
$$

So the slope is $0.9\pm0.26$. Four points do not determine it well, however cleanly the arithmetic worked out.

## Losing digits: normal equations against QR

The normal equations are right on paper, but forming $X^\top X$ is hard on the arithmetic. The condition number $\kappa$ of a matrix says by how much relative errors can be magnified, and

$$
\kappa(X^\top X)=\kappa(X)^2 .
$$

If $\kappa(X)=10^6$, solving with $X$ can lose about six of sixteen digits. Solving with $X^\top X$ can lose twelve.

The alternative is to factor $X=QR$, where $Q$ has orthonormal columns and $R$ is square and upper triangular. Since $Q^\top Q=I$, the normal equations $R^\top R\hat{\boldsymbol\beta}=R^\top Q^\top\mathbf y$ simplify to

```math
R\,\hat{\boldsymbol\beta}=Q^\top\mathbf y ,
```

and $X^\top X$ is never formed. For the worked example,

```math
R=\begin{bmatrix}2&3\\0&\sqrt5\end{bmatrix},\qquad Q^\top\mathbf y=\begin{bmatrix}4.5\\4.5/\sqrt5\end{bmatrix},
```

so $\hat\beta_1=4.5/5=0.9$ and $\hat\beta_0=(4.5-2.7)/2=0.9$, as before.

![Coefficient error of the normal equations and of QR against the condition number](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/least_squares_conditioning.svg)

To produce this plot, 50 samples of a polynomial with all coefficients equal to $1$ were fitted with degrees $1$ to $13$, so the exact answer is known. The powers $1,x,x^2,\ldots$ on $[0,1]$ look increasingly alike, and $\kappa(X)$ grows about sixfold with each degree. The QR errors follow $\varepsilon\kappa$. Those of the normal equations climb roughly like $\varepsilon\kappa^2$. At degree $10$ the coefficients from the normal equations are off by about $10^{-2}$, those from QR by about $10^{-9}$.

Better columns help as much as a better algorithm. Shift and scale $x$ so that it runs from $-1$ to $1$, and for high degrees use Chebyshev or Legendre polynomials in place of powers.

When columns are exactly or nearly dependent, use the singular value decomposition. It reveals the numerical rank and can return the shortest of all minimizing coefficient vectors. This is how `numpy.linalg.lstsq` works.

## Bad data points

Squaring makes large residuals very influential. In the worked example, suppose the last reading was mistyped as $14$ instead of $4$. The fitted line changes from $0.9+0.9x$ to $-1.1+3.9x$.

The effect can be computed directly. Raising $y_i$ by $\delta$ changes the slope by

```math
\delta\,\frac{x_i-\bar x}{\sum_j(x_j-\bar x)^2},
```

where $\bar x$ is the mean of the $x_j$. For $\delta=10$ at $x=3$ this is $10\cdot1.5/5=3$. The same mistake at $x=1$ would have changed the slope by only $-1$. Points far from the centre have *leverage*.

![A single wrong reading tilts the least-squares line, while the Huber fit stays with the other points](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/least_squares_outlier.svg)

The nine black points follow a line of slope $0.46$. The red one, at the far end, doubles the slope to $0.94$, and the orange line then fits none of the points well. The aqua line minimizes the *Huber loss* instead, which is quadratic for small residuals and only linear for large ones. Its slope is $0.50$. A common way to compute it is to solve a sequence of weighted least-squares problems in which points with large residuals get smaller weights.

Always plot the residuals. A single huge one means a suspicious reading, a bend means a missing term in the model, and a widening funnel means that the errors are not equally large.

### When some readings are known to be worse

If observation $i$ has a known standard deviation $\sigma_i$, minimize $\sum_iw_ir_i^2$ with $w_i=1/\sigma_i^2$. Multiply each row of $X$ and each $y_i$ by $\sqrt{w_i}$ and solve the ordinary problem with QR. In the mistyped example, declaring the last reading ten times less precise ($w_4=0.01$) gives the line $1.09+0.61x$. The bad value still pulls, but gently.

## In code

The repository function solves the normal equations openly. It first divides every column by its largest entry, so that the units of the columns play no role, and undoes the scaling at the end:

```python
A = A / scale
At = A.conj().T  # the plain transpose for real data
AtA = At @ A
Atb = At @ b
if not np.linalg.cond(AtA) <= MAX_CONDITION:
    raise ValueError(...)
x = np.linalg.solve(AtA, Atb)
return (x.T / scale).T
```

Here `A` is the design matrix $X$. It must have at least as many rows as columns, and independent columns. A row of zeros is allowed, since it adds nothing to either product.

The test in the middle guards against the loss of digits described above. An extreme case shows why it is needed:

```math
X=\begin{bmatrix}1&1\\1&1+10^{-8}\\1&1-10^{-8}\end{bmatrix},\qquad \mathbf y=X\begin{bmatrix}1\\2\end{bmatrix}.
```

The columns are independent, and $\kappa(X)=2.4\times10^8$ is still within reach of an SVD: `numpy.linalg.lstsq` returns $(1,2)$ to about seven digits. But the squares of $10^{-8}$ disappear in the rounding of $X^\top X$, whose four entries all equal $3$ to the last digit or two. That matrix is singular to working precision. It fits $(1,2)$, $(1.5,1.5)$ and $(3,0)$ equally well, so no method that starts from $X^\top X$ can find the right answer. The function therefore raises a `ValueError` when the condition number of the scaled $X^\top X$ exceeds $10^{12}$, which leaves about four correct digits in the worst accepted case. The message recommends a QR or SVD solver. For real work, start with one.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/least_squares/implementation/least_squares.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/least_squares/examples/example.ipynb)

## When to use it

Use least squares whenever you have more data than unknowns, the model is linear in its coefficients, and the errors are of similar size with no gross mistakes. It is fast, has a unique answer, and comes with error bars.

If the data are exact and you need a curve through every point, use [interpolation](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/interpolation.md) instead. How to decide which columns belong in the model at all is a different question, treated in the [regression overview](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/regression.md).
