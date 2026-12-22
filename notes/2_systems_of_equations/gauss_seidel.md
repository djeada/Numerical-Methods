# Gauss-Seidel Method

Gauss-Seidel is an iterative method for $A\mathbf{x}=\mathbf{b}$ built on one observation about the [Jacobi method](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/jacobi_method.md). In a Jacobi sweep, every unknown is recomputed from the old values. But by the time we reach the second unknown, we already have a newer value for the first. Why not use it?

So Gauss-Seidel works through the equations in order, solves each for its own unknown, and overwrites the old value immediately. The work per sweep is the same as for Jacobi. The number of sweeps is often about half.

## The update

Solve equation $i$ for $x_i$. When its turn comes in sweep $k+1$, the unknowns before it have already been renewed and those after it have not:

$$
x_i^{(k+1)}=\frac{1}{a_{ii}}\Bigl(b_i-\underbrace{\sum_{j<i}a_{ij}x_j^{(k+1)}}_{\text{already new}}-\underbrace{\sum_{j>i}a_{ij}x_j^{(k)}}_{\text{still old}}\Bigr).
$$

All diagonal entries $a_{ii}$ must be nonzero.

## Worked example

Take

```math
\begin{aligned}5x-y&=6,\\7x+8y&=20,\end{aligned}
\qquad\text{so}\qquad
x\leftarrow\frac{6+y}{5},\quad y\leftarrow\frac{20-7x}{8}.
```

Start from $(0,0)$.

**Sweep 1.** $x=6/5=1.2$. Use it at once: $y=(20-8.4)/8=1.45$.

**Sweep 2.** $x=(6+1.45)/5=1.49$, then $y=(20-10.43)/8=1.19625$.

**Sweep 3.** $x=(6+1.19625)/5=1.43925$, then $y=(20-10.07475)/8=1.240656$.

The exact solution is $x=\frac{68}{47}\approx1.446809$, $y=\frac{58}{47}\approx1.234043$. For comparison, the last column shows the error of Jacobi on the same system.

| sweep | $x$ | $y$ | largest error | Jacobi's error |
| --: | --: | --: | --: | --: |
| 0 | 0.000000 | 0.000000 | 1.446809 | 1.446809 |
| 1 | 1.200000 | 1.450000 | 0.246809 | 1.265957 |
| 2 | 1.490000 | 1.196250 | 0.043191 | 0.253191 |
| 3 | 1.439250 | 1.240656 | 0.007559 | 0.221543 |
| 4 | 1.448131 | 1.232885 | 0.001323 | 0.044309 |
| 5 | 1.446577 | 1.234245 | 0.000231 | 0.038770 |

After the first sweep, each Gauss-Seidel error is $0.175$ times the previous one. Jacobi needs two sweeps for the same reduction.

![Gauss-Seidel moves along one axis at a time and lands on a line each time; Jacobi moves diagonally](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/gauss_seidel_path.svg)

The geometry is easy to read. Updating $x$ means sliding horizontally until equation 1 holds, that is, until we hit its line. Updating $y$ means sliding vertically onto the line of equation 2. The path is a sequence of right angles around the crossing point. Jacobi computes both slides from the same corner and applies them together, so it generally lands on neither line.

## How the error evolves

Split the matrix as $A=D+L+U$, with $D$ its diagonal, $L$ the part strictly below and $U$ the part strictly above. (These are pieces of $A$ itself, not the factors of an LU decomposition.) The update, with all new values collected on the left, reads

```math
(D+L)\,\mathbf{x}^{(k+1)}=\mathbf{b}-U\mathbf{x}^{(k)} .
```

The exact solution satisfies the same equation with $\mathbf{x}^\ast$ in both places. Subtracting removes $\mathbf{b}$, and the error $\mathbf{e}^{(k)}=\mathbf{x}^{(k)}-\mathbf{x}^\ast$ obeys

```math
\mathbf{e}^{(k+1)}=T_{GS}\,\mathbf{e}^{(k)},\qquad T_{GS}=-(D+L)^{-1}U .
```

As for Jacobi, the iteration converges from every start exactly when the spectral radius $\rho(T_{GS})$, the largest eigenvalue magnitude, is below one. The inverse here is only notation; a sweep solves the triangular system by forward substitution without ever forming it. In the example,

```math
T_{GS}=\begin{bmatrix}0&\frac15\\0&-\frac{7}{40}\end{bmatrix},\qquad \rho(T_{GS})=\frac{7}{40}=0.175 .
```

That is the factor we found in the table. The eigenvalue is negative, which is why the iterates land alternately on either side of the solution.

For any $2\times2$ system the two methods can be compared exactly. The Jacobi matrix has eigenvalues $\pm\sqrt{p}$ and the Gauss-Seidel matrix has eigenvalues $0$ and $p$, with

$$
p=\frac{a_{12}a_{21}}{a_{11}a_{22}}\quad\Longrightarrow\quad \rho(T_{GS})=\rho(T_J)^2 .
$$

One Gauss-Seidel sweep is worth two Jacobi sweeps, and either both methods converge or both diverge. The same square relation holds for tridiagonal matrices and for the standard grids used in heat and potential problems. It does not hold in general, as we shall see.

## When convergence is guaranteed

**Strict diagonal dominance.** Suppose in every row the diagonal outweighs the rest, and let $q<1$ be the largest ratio $\sum_{j\ne i}\lvert a_{ij}\rvert/\lvert a_{ii}\rvert$. If the old error components are at most $E$, the first new one is at most $qE$, which is less than $E$. The second new component mixes the first new error and old errors, all at most $E$, so it too is at most $qE$. Continuing down the rows, every component shrinks at least by the factor $q$ per sweep. This is the bound we had for Jacobi.

**Symmetric positive definite matrices.** These satisfy $A=A^\top$ and $\mathbf{v}^\top A\mathbf{v}>0$ for every nonzero $\mathbf{v}$. No dominance is needed. The reason is that solving the system is the same as finding the lowest point of the bowl

$$
\varphi(\mathbf{x})=\tfrac12\mathbf{x}^\top A\mathbf{x}-\mathbf{b}^\top\mathbf{x},
$$

because the partial derivative of $\varphi$ with respect to $x_i$ is exactly component $i$ of $A\mathbf{x}-\mathbf{b}$. Solving equation $i$ for $x_i$ makes that derivative zero, so each update moves to the lowest point along axis $i$. If the update changes $x_i$ by $\delta$, the height drops by $\frac12a_{ii}\delta^2$, and $a_{ii}>0$.

The bowl has a bottom, so the total drop is finite and the changes $\delta$ must tend to zero. After a sweep, the only reason equation $i$ is not satisfied exactly is that later unknowns moved after its turn. Those moves tend to zero, hence so does the residual $\mathbf{b}-A\mathbf{x}^{(k)}$, and $\mathbf{x}^{(k)}$ approaches the solution.

![Gauss-Seidel descending a quadratic bowl by axis-parallel steps](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/gauss_seidel_energy.svg)

The contours belong to $\varphi$ for the matrix with rows $(3,2)$ and $(2,3)$. Every segment ends where it touches a contour, the lowest point along that direction. The picture also explains slow convergence: if the valley is long, narrow and diagonal, axis-parallel steps have to be short.

## Three races

![Error against sweeps for a rod, a positive definite matrix and an unusual third matrix](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/gauss_seidel_three_races.svg)

**The rod (left).** This is the temperature problem from the Jacobi note, $-T_{i-1}+2T_i-T_{i+1}=0$ with $20$ interior points. The spectral radii are $0.98883$ and $0.98883^2=0.97779$, so the Gauss-Seidel line is twice as steep. One decimal digit takes $103$ sweeps instead of $205$. That is better, but still slow, and it keeps getting worse as the grid is refined.

**Ones and 0.9s (middle).** The $3\times3$ matrix with $1$ on the diagonal and $0.9$ elsewhere is symmetric positive definite but far from diagonally dominant. Jacobi has $\rho=1.8$ and diverges. Gauss-Seidel has $\rho=0.854$ and converges, as the bowl argument promises.

**An odd one (right).** For

```math
A=\begin{bmatrix}1&2&-2\\1&1&1\\2&2&1\end{bmatrix}
```

the roles are reversed. All eigenvalues of the Jacobi matrix are zero, and Jacobi reaches the exact solution in three sweeps. Gauss-Seidel has $\rho=2$ and diverges. Using newer values is a good habit, not a theorem.

## In code

```python
for _ in range(max_iterations):
    step = 0.0
    for i in range(n):
        new = (b[i] - A[i, :i] @ x[:i] - A[i, i + 1 :] @ x[i + 1 :]) / A[i, i]
        step = np.maximum(step, np.abs(new - x[i]))
        x[i] = new
    steps.append(step)
    ...                       # return x if the estimated error is small enough
```

A single vector is enough. When equation $i$ is reached, `x[:i]` already holds new values and `x[i + 1:]` still holds old ones, exactly as in the formula. Along the way the loop records the largest change made in the sweep.

A small change does not prove a small error when $\rho$ is near one. As the [Jacobi note](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/jacobi_method.md) explains, the implementation compares the changes of successive sweeps, estimates how much is still to come, and stops when that estimate is below `epsilon=1e-8` times the largest component of $\mathbf{x}$. For the rod above, with its hot end at $100$ degrees, this takes $798$ sweeps and leaves an error of $9.4\times10^{-7}$ degrees. After `max_iterations=1000` sweeps, or earlier if the iteration clearly diverges, a `ValueError` is raised. The older argument name `max_iter` still works but is deprecated.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/2_systems_of_equations/gauss_seidel/implementation/gauss_seidel.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/2_systems_of_equations/gauss_seidel/examples/example.ipynb)

## When to use it

Choose Gauss-Seidel over Jacobi on a single processor when the matrix is symmetric positive definite or diagonally dominant. It suits large sparse matrices, because a sweep touches only the nonzero entries. For small or dense systems, [LU decomposition](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/lu_decomposition.md) is faster and has no convergence question.

The price of using new values is that the updates must wait for each other. On a grid this can be mended by colouring the points like a chessboard: red points depend only on black ones, so all red points can be updated in parallel, then all black ones. The order of the unknowns changes the iteration matrix, so different orderings can converge at different speeds.

If Gauss-Seidel converges but too slowly, two improvements are natural. *Successive over-relaxation* moves a little further than each equation asks, by a factor between one and two, and can be dramatically faster on grid problems. For symmetric positive definite systems, the conjugate gradient method replaces the axis-parallel steps by better chosen directions.
