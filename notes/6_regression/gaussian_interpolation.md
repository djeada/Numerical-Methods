# Gaussian Radial Basis Function Interpolation

Imagine placing a soft, bell-shaped bump on every data site. By choosing the height of each bump, positive or negative, you can make their sum pass through all the measurements. That is Gaussian radial basis function (RBF) interpolation.

The recipe never asks how the sites are arranged. They need no order, no grid, and no particular spacing, and the same formula works in one dimension or ten, because a bump only needs to know its *distance* from the query. What you must supply is the width of the bumps. That single number decides whether the method works superbly or fails, and most of this note is about it.

One warning about names: the folder of this method in the repository also contains *Gauss's central-difference formulas*, a polynomial method for equally spaced nodes. It is unrelated, and is explained in the [Newton note](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/newton_polynomial.md).

## A sum of bells

The bump is the Gaussian kernel

$$
\phi(r)=e^{-(\varepsilon r)^2},
$$

where $r$ is the distance from the centre and $\varepsilon>0$ is the *shape parameter*. A large $\varepsilon$ gives a narrow spike and a small one a broad hill. Statisticians write the same curve as $e^{-r^2/(2\sigma^2)}$; the two agree when $\varepsilon=1/(\sqrt2\thinspace\sigma)$, so check which convention a program uses.

With one bump on each of the sites $x_1,\ldots,x_N$, the interpolant is

```math
s(x)=\sum_{j=1}^{N}\lambda_j\,e^{-\varepsilon^2(x-x_j)^2}.
```

The weights $\lambda_j$ follow from the requirement $s(x_i)=y_i$ at every site. That is a linear system

$$
A\boldsymbol\lambda=\mathbf y,\qquad A_{ij}=e^{-\varepsilon^2(x_i-x_j)^2}.
$$

In several dimensions replace $(x_i-x_j)^2$ by the squared distance $\lVert\mathbf x_i-\mathbf x_j\rVert^2$. Nothing else changes.

## Worked example

Take the data $(0,0)$, $(1,0.5)$, $(2,0)$ and $\varepsilon=1$.

**Step 1: fill the matrix.** Neighbours are at distance $1$ and the outer sites at distance $2$, so the entries are $a=e^{-1}=0.367879$ and $b=e^{-4}=0.018316$:

```math
A=\begin{bmatrix}1&a&b\\a&1&a\\b&a&1\end{bmatrix}.
```

**Step 2: solve.** The data are symmetric, so the outer weights are equal. Call them $u$ and the middle one $v$. The first two equations become

$$
(1+b)u+av=0,\qquad 2au+v=\tfrac12.
$$

The first gives $u=-\frac{a}{1+b}v=-0.361263\thinspace v$. Substituting into the second gives $v\thinspace(1-0.265802)=0.5$, hence

$$
v=0.681015,\qquad u=-0.246025.
$$

**Step 3: evaluate.** At $x=0.5$ the distances are $0.5,\thinspace0.5,\thinspace1.5$:

$$
s(0.5)=(-0.246025+0.681015)(0.778801)-0.246025(0.105399)=0.312840.
$$

![Three bells, and the weighted sum that passes through the data](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/gaussian_rbf_sum_of_bells.svg)

The right panel explains the negative weights. The middle bump must be taller than $0.5$, and its skirts reach over the outer sites, where the data say zero. The outer bumps have to pull the curve back down. A weight is not a data value; it is whatever makes the sum come out right.

Look also at the far left and right: the sum returns to zero. Away from the data, a Gaussian interpolant always does, whatever the trend was. At $x=5$ this one returns $-0.00003$. It is not a tool for extrapolation.

It does not reproduce constants either. For data equal to $1$ at all three sites, $\varepsilon=1$ gives $s(0.5)=1.0419$. If the data have an offset or trend, subtract it first, or add a low-degree polynomial to the model as the [thin-plate spline](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/thin_plate_spline_interpolation.md) does.

## Why the system can always be solved

For distinct sites and any $\varepsilon>0$, the matrix $A$ is symmetric and *positive definite*, which means $\mathbf v^\top A\mathbf v>0$ for every nonzero vector $\mathbf v$. The proof uses the fact that a Gaussian is itself a mix of waves with positive amplitudes:

```math
e^{-\varepsilon^2r^2}=\int_{-\infty}^{\infty}g(k)\,e^{ikr}\,dk,\qquad g(k)=\frac{1}{2\varepsilon\sqrt\pi}\,e^{-k^2/(4\varepsilon^2)}>0.
```

Insert $r=x_i-x_j$ and the double sum turns into a square:

```math
\mathbf v^\top A\mathbf v=\sum_{i,j}v_iv_j\,e^{-\varepsilon^2(x_i-x_j)^2}=\int_{-\infty}^{\infty}g(k)\,\Bigl\lvert\sum_jv_je^{ikx_j}\Bigr\rvert^2dk .
```

This cannot be negative, and it is zero only if the sum of waves is zero for all $k$, which for distinct $x_j$ requires every $v_j=0$. So there is always exactly one solution, and Cholesky factorization can find it. Do not compute $A^{-1}$ to get the weights; solving the system is cheaper and more accurate.

This guarantee holds on paper. In floating-point arithmetic there is a catch.

## Choosing the width

Here is the same data set, eleven samples of $1/(1+25x^2)$, interpolated with three widths.

![Gaussian interpolants with a shape parameter that is too small, about right, and too large](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/gaussian_rbf_three_widths.svg)

With $\varepsilon=30$ the bells are so narrow that they do not reach each other. The interpolant is a bed of nails: right at the sites, near zero in between. With $\varepsilon=5$ neighbouring bells overlap and the curve is good, with a largest error of $0.026$. With $\varepsilon=1$ all the bells are nearly alike and the curve oscillates near the ends with an error of $0.81$. This looks like the Runge phenomenon, and it is: as $\varepsilon\to0$ in one dimension, the Gaussian interpolant tends to the ordinary interpolating polynomial. In the worked example the value $s(0.5)$ climbs from $0.3128$ at $\varepsilon=1$ to $0.3741$ at $\varepsilon=0.1$, heading for $0.375$, the value of the parabola through the three points.

A quick orientation is the product of $\varepsilon$ and the spacing of the sites, because only distances multiplied by $\varepsilon$ enter the formula. In the three panels it is $0.2$, $1$ and $6$. If you change units, $\varepsilon$ must change with them.

### Accuracy against conditioning

For a very smooth function, wide bells are not a danger but an opportunity. The next figure uses $e^x\sin3x$ at 15 equally spaced sites on $[-1,1]$.

![Error and condition number against the shape parameter](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/gaussian_rbf_trade_off.svg)

Read both panels from right to left. As the bells widen, the red error falls by five orders of magnitude. Meanwhile the rows of $A$ become more and more alike, since every entry approaches $1$, and the condition number climbs steeply.

| $\varepsilon$ | largest error | condition number of $A$ | largest weight |
| --: | --: | --: | --: |
| $10$ | $1.0\times10^{-1}$ | $1.7$ | $1.4$ |
| $5$ | $5.3\times10^{-2}$ | $52$ | $1.0$ |
| $3$ | $1.5\times10^{-2}$ | $6.2\times10^{4}$ | $19$ |
| $2$ | $1.1\times10^{-3}$ | $7.0\times10^{8}$ | $5.5\times10^{3}$ |
| $1.5$ | $2.9\times10^{-5}$ | $1.6\times10^{12}$ | $2.9\times10^{5}$ |

Near $\varepsilon=1$ the condition number passes $10^{16}$ and the computed weights carry no reliable digits. The error then stops falling, becomes jagged, and finally grows. (The left end of the figure was computed with the bare formula, because the repository class refuses the smallest widths, as explained below.) The weights explain it: at $\varepsilon=1.5$ numbers of size $10^5$ must cancel to produce values of size one. In exact arithmetic the interpolant would stay excellent; it is the *representation* by nearly identical bells that has run out of digits. A sensible target is a condition number no larger than about $10^{12}$.

### Letting the data choose

The red curve is unavailable in practice, since it needs the true function. A substitute is *leave-one-out* error: remove site $k$, interpolate the rest, and see how badly $y_k$ is predicted. Doing this $N$ times sounds expensive, but one solve is enough.

Let $r_k$ be the prediction error at the removed site, and let $\boldsymbol\mu$ hold the weights of the reduced interpolant, with a zero in position $k$. Then $A\boldsymbol\mu$ equals $\mathbf y$ except in row $k$, where it is $y_k-r_k$. Therefore $\boldsymbol\mu=\boldsymbol\lambda-r_kA^{-1}\mathbf e_k$, where $\mathbf e_k$ is the $k$-th unit vector. The $k$-th component must be zero, so

$$
r_k=\frac{\lambda_k}{(A^{-1})_{kk}}.
$$

The root mean square of the $r_k$ is the violet dashed line in the figure. It overestimates the true error, but it falls and rises in the same places. Compute it for a range of $\varepsilon$ and take the minimum among those with an acceptable condition number.

## Noise

Exact interpolation reproduces measurement errors along with the signal. The usual remedy is to solve $(A+\alpha I)\boldsymbol\lambda=\mathbf y$ with a small $\alpha>0$. The curve then misses the data by $\mathbf y-A\boldsymbol\lambda=\alpha\boldsymbol\lambda$, so large weights are discouraged. The added diagonal also bounds the condition number, which is why a tiny $\alpha$ is sometimes used even for clean data. In statistics the same formula is called kernel ridge regression or the mean of a Gaussian process.

## In code

The class solves once and keeps the weights:

```python
differences = self.nodes[:, None] - self.nodes[None, :]
kernel = np.exp(-np.square(self.epsilon * differences))
self.weights = np.linalg.solve(kernel, values)
```

Calling the object evaluates the sum for one query or a whole array. The code is one-dimensional and uses a general solver.

The constructor raises `ValueError` when rounding errors have ruined the result. Large weights alone are no reason to refuse, as the figure shows: near $\varepsilon=1$ they are unreliable one by one, but their sum is still accurate. The test is therefore the promise that defines interpolation. The interpolant is evaluated at the sites, and if it misses the data by more than $10^{-5}$ of their size, the solution is rejected. Two sites closer than $10^{-7}/\varepsilon$ are rejected as well. For them $1-(\varepsilon r)^2$ rounds to nearly the same number as $1$, and the matrix can no longer tell them apart. In both cases a larger $\varepsilon$ or fewer sites will help.

For several dimensions and optional smoothing use SciPy's `RBFInterpolator` with `kernel="gaussian"`.

A dense solve costs $O(N^3)$ operations and $O(N^2)$ memory, and each query costs $O(N)$. A few thousand sites are comfortable. Beyond that, build each value from the nearest few dozen sites only, which `RBFInterpolator` does through its `neighbors` argument.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/gaussian_interpolation/implementation/gaussian_rbf.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/gaussian_interpolation/examples/example.ipynb)

## When to use it

Gaussian RBFs are at their best for smooth functions sampled at a moderate number of scattered sites, especially in more than one dimension, and when derivatives are wanted: the interpolant can be differentiated as often as you like by differentiating the bells.

In one dimension with ordered data a [cubic spline](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/cubic_spline_interpolation.md) is simpler, faster, and has no parameter to tune. In two dimensions the [thin-plate spline](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/thin_plate_spline_interpolation.md) also has no shape parameter. It is less accurate for very smooth functions, and much harder to misuse.
