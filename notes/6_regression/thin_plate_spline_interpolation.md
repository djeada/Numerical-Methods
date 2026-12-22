# Thin-Plate Spline Interpolation

You have rainfall at forty weather stations and want a map. The stations are wherever the hills and roads allowed, so there is no grid, no left neighbour and right neighbour, and no order in which to join the dots.

Picture a thin sheet of metal, flat at first. Push it at each station to the measured height and let it settle. The sheet bends no more than it has to. The thin-plate spline is a formula for its shape, the two-dimensional relative of the [cubic spline](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/cubic_spline_interpolation.md), and like the cubic spline it has no parameter to tune.

## Least bending in the plane

For a curve we measured bending by $\int (s'')^2dx$. A surface $s(x,y)$ can bend along $x$, along $y$, and can twist, and the corresponding *bending energy* is

```math
J[s]=\iint_{\mathbb R^2}\left(s_{xx}^2+2s_{xy}^2+s_{yy}^2\right)dx\,dy .
```

The factor $2$ makes the value independent of how the axes are rotated. Among all surfaces with $s(x_i,y_i)=z_i$ at the sites, we want the one with the smallest $J$.

A plane $a_0+a_1x+a_2y$ has $J=0$: tilting costs nothing. Everything else has a price.

### Where $r^2\ln r$ comes from

In one dimension the minimizer had zero fourth derivative between the knots. In the plane the same argument gives $\Delta^2s=0$ away from the sites, where $\Delta=\partial_x^2+\partial_y^2$ is the Laplacian. So we look for a function of the distance $r$ from one site that satisfies this equation everywhere except at that site. For such a function $\Delta\phi=\frac1r(r\phi')'$. Try $\phi(r)=r^2\ln r$:

$$
r\phi'=2r^2\ln r+r^2,\qquad \Delta\phi=\frac1r\left(4r\ln r+4r\right)=4\ln r+4 .
$$

Apply the Laplacian again. For $\ln r$ we have $r(\ln r)'=1$, whose derivative is zero, so $\Delta^2\phi=0$ for $r>0$. This $\phi$ is the shape of a plate loaded at one point.

The spline adds up one such shape per site, plus a plane that costs nothing:

```math
s(\mathbf x)=a_0+a_1x+a_2y+\sum_{j=1}^{N}w_j\,\phi(\lVert\mathbf x-\mathbf x_j\rVert),\qquad \phi(r)=r^2\ln r,\quad\phi(0)=0.
```

![The kernel r squared ln r, and the surface held at four corners](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/thin_plate_spline_kernel_and_saddle.svg)

The kernel on the left is unlike the bells of [Gaussian interpolation](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/gaussian_interpolation.md). It is zero at the site, dips slightly, and then grows without bound. A single term would have infinite energy, so the weights must be balanced for the growth to cancel far away.

## The linear system

That balance is expressed by three conditions:

$$
\sum_jw_j=0,\qquad\sum_jw_jx_j=0,\qquad\sum_jw_jy_j=0.
$$

In mechanical terms, the forces on the plate add up to zero and produce no net turning moment. A free plate could not stay at rest otherwise.

Together with the $N$ interpolation conditions we have $N+3$ equations for $N$ weights and three plane coefficients. With $K_{ij}=\phi(\lVert\mathbf x_i-\mathbf x_j\rVert)$ and a matrix $P$ whose $i$-th row is $(1,x_i,y_i)$, they read

```math
\begin{bmatrix}K&P\\P^\top&0\end{bmatrix}
\begin{bmatrix}\mathbf w\\\mathbf a\end{bmatrix}
=\begin{bmatrix}\mathbf z\\\mathbf 0\end{bmatrix}.
```

There is exactly one solution if the sites are distinct and do not all lie on one straight line. The key fact is that for balanced weights the bending energy equals

```math
J[s]=8\pi\,\mathbf w^\top K\mathbf w,
```

which is positive unless $\mathbf w=0$. Suppose now that $\mathbf z=0$. Multiply the first block row by $\mathbf w^\top$ and use $\mathbf w^\top P=0$. What remains is $\mathbf w^\top K\mathbf w=0$, so $\mathbf w=0$ and then $P\mathbf a=0$. If the sites are not collinear, the columns of $P$ are independent and $\mathbf a=0$. Zero data have only the zero solution, so the matrix is nonsingular.

If the sites do lie on one line, the plane can swing around that line like a door on its hinge without touching the data, and no unique answer exists.

The full matrix has zeros on its diagonal and is not positive definite, so Cholesky factorization does not apply. Use a general solver with pivoting.

## Worked example

Hold the corners of the unit square at $s(0,0)=1$, $s(1,0)=0$, $s(0,1)=0$ and $s(1,1)=1$.

**Step 1: the kernel values.** Along the sides $r=1$ and $\phi(1)=0$. Across the diagonals $r=\sqrt2$ and $\phi(\sqrt2)=2\ln\sqrt2=\ln2$.

**Step 2: use the balance conditions.** Write the weights in the order of the corners above. The conditions are

$$
w_1+w_2+w_3+w_4=0,\qquad w_2+w_4=0,\qquad w_3+w_4=0,
$$

so $w_2=w_3=-w_4$ and $w_1=w_4$. All the weights are $\pm w$, in the pattern $(w,-w,-w,w)$.

**Step 3: use the data.** Each corner feels only the corner diagonally opposite, because $\phi(1)=0$:

```math
\begin{aligned}
(0,0):&\quad a_0+w\ln2=1, & (1,0):&\quad a_0+a_1-w\ln2=0,\\
(0,1):&\quad a_0+a_2-w\ln2=0, & (1,1):&\quad a_0+a_1+a_2+w\ln2=1.
\end{aligned}
```

Subtracting the first from the last gives $a_1+a_2=0$, and the middle two give $a_1=a_2$, so both are zero. Then $a_0=w\ln2=\tfrac12$, and

$$
w=\frac{1}{2\ln2}=0.721348.
$$

**Step 4: evaluate.** At the centre all four distances are equal, the weighted sum cancels, and $s=a_0=0.5$. At $(0.25,0.25)$ it gives $0.665939$. For comparison, the simplest saddle through the same corners, $1-x-y+2xy$, gives $0.625$ there. That saddle is a fine fit inside the square but continues to steepen outside it, and over the whole plane its bending energy is infinite. The thin-plate spline has $J=8\pi\thinspace\mathbf w^\top K\mathbf w=8\pi/\ln2=36.26$, and integrating the squared second derivatives numerically over the plane gives the same number.

If the four values had been $0,1,1,2$, which lie on the plane $x+y$, the same steps would give $w=0$. A thin-plate spline reproduces planes exactly, something Gaussian bells cannot do.

## Rebuilding a surface from scattered samples

Take $f(x,y)=\sin3x\cos2y+x$ and sample it at random places in the unit square.

![True contours, splines from 25 and 100 random sites, and the remaining error](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/thin_plate_spline_reconstruction.svg)

With 25 sites the general shape is there. With 100 it is hard to tell from the original. The last panel shows where the remaining error lives: in the corners, beyond the outermost sites, where the plate is held from one side only. Inside the cloud of sites the error is much smaller.

| sites | root-mean-square error | largest error |
| --: | --: | --: |
| $25$ | $0.118$ | $0.667$ |
| $100$ | $0.026$ | $0.210$ |
| $400$ | $0.0030$ | $0.067$ |

Each fourfold increase in sites, which halves the typical spacing, divides the root-mean-square error first by $4.6$ and then by $8.6$. The largest error, always in a corner, falls more slowly.

## Mind the units

The method sees only distances. If $x$ is recorded in millimetres and $y$ in metres, two stations one metre apart in $y$ look a thousand times closer than two stations one metre apart in $x$.

![The same 50 sites interpolated in consistent units and with x a thousand times larger](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/thin_plate_spline_units.svg)

Both maps pass exactly through the same fifty measurements. On the right the spline believes that sites with similar $x$ are close neighbours whatever their $y$, and vertical streaks appear. The error rises from $0.050$ to $0.175$. If the coordinates are of the same kind, use the same unit. If they are different in nature, say position and temperature, scale each by a distance over which the result changes noticeably.

## Noisy data

If the measurements contain errors, forcing the plate through every one of them makes it lumpy. Replace the pins by springs: minimize

```math
\sum_{i=1}^{N}\bigl(z_i-s(\mathbf x_i)\bigr)^2+\lambda\,\mathbf w^\top K\mathbf w,
```

which trades misfit against bending energy (up to the constant $8\pi$). The solution has the same form as before. The only change in the linear system is that $K$ becomes $K+\lambda I$.

![Misfit and true error against the smoothing parameter](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/thin_plate_spline_smoothing.svg)

Here the 100 samples carry random errors with standard deviation $0.15$. The exact fit, at the far left, matches the data perfectly and has an error of $0.154$ against the true surface: it has faithfully copied the noise. At $\lambda=0.1$ the true error is less than half of that, $0.066$, while the misfit to the data is $0.125$, about the size of the noise. For large $\lambda$ bending becomes so expensive that only a plane is left, the ordinary least-squares plane.

In practice the red curve is unknown, so choose $\lambda$ by cross-validation, or so that the misfit matches the known measurement error.

## In code

The repository function builds the block system directly and then evaluates one point:

```python
P = np.vstack((np.ones(N), x_data, y_data)).T
system = np.vstack((np.hstack((K, P)), np.hstack((P.T, np.zeros((3, 3))))))
b = np.hstack((z_data, np.zeros(3)))
coefficients = np.linalg.solve(system, b)
```

It raises `ValueError` for fewer than three sites, repeated sites, and sites that are collinear to within $10^{-8}$ of their extent, where rounding errors would decide how the surface tilts. After solving it checks that the equations are satisfied, and refuses if the surface misses its own data, which can happen when two sites nearly coincide. Because it assembles and solves the system again for every query, at $O(N^3)$ cost, it is meant for learning. To draw a map, solve once and reuse the coefficients, as SciPy's `RBFInterpolator(..., kernel="thin_plate_spline")` does; its `smoothing` argument is the $\lambda$ above. For more than a few thousand sites, its `neighbors` argument switches to local splines.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/thin_plate_spline_interpolation/implementation/thin_plate_spline_interpolation.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/thin_plate_spline_interpolation/examples/example.ipynb)

## When to use it

Thin-plate splines are a dependable first choice for scattered data in the plane: maps, terrain, and image warping, where two splines carry the $x$ and $y$ displacements of a set of landmarks. If the function is known to be very smooth and you are willing to tune a width, Gaussian RBFs can be more accurate. If the data already lie on a rectangular grid, tensor-product splines are far cheaper.

Do not trust the surface outside the cloud of sites. In the worked example the spline at $(2,2)$ returns $1.195$, while the saddle that agrees with it at every corner returns $5$. The data cannot tell you which is right. In three dimensions the least-bending kernel is no longer $r^2\ln r$ but $r$, so do not carry this formula over unchanged.
