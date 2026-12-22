# Linear Systems of Equations

Many problems turn into the same question: which numbers make several linear relations true at once? The currents in a circuit, the forces in a truss, the temperatures along a rod and the coefficients of a fitted curve are all found this way. Even nonlinear problems are commonly solved as a sequence of linear ones.

Written out, a system of $n$ equations in $n$ unknowns is

```math
\begin{aligned}
a_{11}x_1+a_{12}x_2+\cdots+a_{1n}x_n&=b_1\\
&\;\;\vdots\\
a_{n1}x_1+a_{n2}x_2+\cdots+a_{nn}x_n&=b_n
\end{aligned}
\qquad\text{or, in short,}\qquad A\mathbf{x}=\mathbf{b}.
```

The matrix $A$ holds the known coefficients, $\mathbf{b}$ the known right-hand sides, and $\mathbf{x}$ the unknowns. This chapter covers five ways to deal with it. This page explains what a solution looks like, how far a computed one can be trusted, and which method to choose.

## Two pictures of one system

Take

```math
\begin{aligned}2x_1+x_2&=5,\\x_1+3x_2&=5.\end{aligned}
```

![The system as two crossing lines, and as a combination of two column vectors that reaches b](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/systems_of_equations_rows_and_columns.svg)

Read by **rows**, each equation is a line, and the solution $(2,1)$ is the point where they cross. With three unknowns the lines become planes.

Read by **columns**, the same system asks how much of each column is needed to build $\mathbf{b}$:

```math
2\begin{bmatrix}2\\1\end{bmatrix}+1\begin{bmatrix}1\\3\end{bmatrix}=\begin{bmatrix}5\\5\end{bmatrix}.
```

The row picture makes elimination and the iterative methods easy to visualize. The column picture is better for deciding whether a solution exists.

## One solution, none, or infinitely many

If the columns point in genuinely different directions, every $\mathbf{b}$ can be reached in exactly one way. For a square matrix the following statements all mean the same thing: the columns are linearly independent, the rows are linearly independent, $\det A\ne0$, and $A$ has an [inverse](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/inverse_matrix.md). Such a matrix is called *nonsingular*.

If the matrix is singular, the right-hand side decides. The equations $x_1+2x_2=3$ and $2x_1+4x_2=6$ describe the same line twice, so every point on it is a solution. Replace the $6$ by $5$ and the lines are parallel, so there is none.

For a system of any shape the test uses the **rank**, the number of independent columns. A solution exists when appending $\mathbf{b}$ to $A$ as an extra column does not raise the rank. It is unique when the rank also equals the number of unknowns. When there are more equations than unknowns and no exact solution, look for the best compromise with [least squares](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/least_squares.md).

## How sensitive is the answer?

Between "nonsingular" and "singular" lies a gray zone that matters a great deal in practice. Compare two systems whose solution is $(1,1)$, and lower the second right-hand side by $0.1$ in each.

![The same change of 0.1 barely moves one crossing point and moves the other by a full unit](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/systems_of_equations_conditioning.svg)

On the left the lines cross at a right angle and the solution moves by $0.05$. On the right they are nearly parallel, and the crossing point slides all the way to $(2,0)$. The right-hand system is

```math
A=\begin{bmatrix}1&1\\1&1.1\end{bmatrix},\quad \mathbf{b}=\begin{bmatrix}2\\2.1\end{bmatrix},
\qquad
A^{-1}=\begin{bmatrix}11&-10\\-10&10\end{bmatrix}.
```

The large entries of $A^{-1}$ are the culprit. If $\mathbf{b}$ changes by $\Delta\mathbf{b}$, the solution changes by $\Delta\mathbf{x}=A^{-1}\Delta\mathbf{b}$.

To turn this into a general statement, measure a vector by its largest component, $\lVert\mathbf{v}\rVert=\max_i\lvert v_i\rvert$, and a matrix by the most it can stretch a vector, which for this choice is the largest row sum of absolute values. Then

```math
\lVert\Delta\mathbf{x}\rVert\le\lVert A^{-1}\rVert\,\lVert\Delta\mathbf{b}\rVert
\qquad\text{and}\qquad
\lVert\mathbf{b}\rVert=\lVert A\mathbf{x}\rVert\le\lVert A\rVert\,\lVert\mathbf{x}\rVert .
```

Multiply the two inequalities and divide by $\lVert\mathbf{b}\rVert\thinspace\lVert\mathbf{x}\rVert$ to compare *relative* changes:

```math
\frac{\lVert\Delta\mathbf{x}\rVert}{\lVert\mathbf{x}\rVert}\le\kappa(A)\,\frac{\lVert\Delta\mathbf{b}\rVert}{\lVert\mathbf{b}\rVert},
\qquad \kappa(A)=\lVert A\rVert\,\lVert A^{-1}\rVert .
```

The **condition number** $\kappa(A)$ is the worst possible amplification of a relative error. In our example $\lVert A\rVert=2.1$ and $\lVert A^{-1}\rVert=21$, so $\kappa=44.1$. The change of $0.1$ in $2.1$ is 4.8%, and it changed the solution by 100%, an amplification of $21$. For the left-hand system, with rows $(1,1)$ and $(1,-1)$, $\kappa=2$.

Replace the $1.1$ by $1+\eta$ and $\kappa=(2+\eta)^2/\eta$, which grows without limit as the lines become parallel. A useful rule of thumb: with $\kappa\approx10^{p}$, expect to lose about $p$ of the sixteen digits that double precision offers. At $\eta=10^{-8}$, $\kappa=4\times10^{8}$ and only seven or eight digits survive.

### A small residual is not a small error

The natural check of a computed solution $\widehat{\mathbf{x}}$ is the **residual** $\mathbf{r}=\mathbf{b}-A\widehat{\mathbf{x}}$. Test the wrong answer $(2,0)$ in the nearly parallel system. The residual is $(0,\thinspace0.1)$, which looks acceptable, although the error is a full unit in each component.

The bound above explains it. The vector $\widehat{\mathbf{x}}$ is the exact solution for the right-hand side $\mathbf{b}-\mathbf{r}$, so its relative error can be $\kappa(A)$ times larger than its relative residual.

It helps to keep two ideas apart. **Conditioning** belongs to the problem: no algorithm can remove it, and if $\mathbf{b}$ comes from measurements, neither can extra precision. **Stability** belongs to the algorithm: a stable one adds no significant error beyond what the conditioning makes unavoidable. The size of $\det A$ says little about either, because it changes whenever the equations are rescaled.

## Two families of methods

**Direct methods** transform the system until the answer can be read off, in a number of steps known beforehand.

- [Gaussian elimination](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/gaussian_elimination.md) removes unknowns one by one and then substitutes backwards.
- [LU decomposition](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/lu_decomposition.md) is the same calculation, stored so that it can be reused for further right-hand sides.
- The [matrix inverse](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/inverse_matrix.md) solves for all right-hand sides at once, which is usually more than anyone needs.

**Iterative methods** start from a guess and improve it, sweep by sweep.

- The [Jacobi method](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/jacobi_method.md) lets each equation correct its own unknown, all at the same time.
- The [Gauss-Seidel method](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/gauss_seidel.md) does so one after another, using each new value immediately.

## All five on one problem

A metal rod has both ends held at $100$ degrees and leaks heat into air at $20$ degrees. Mark $50$ points along it. In the steady state, the heat a point receives from its neighbours balances what it loses to the air. With a loss coefficient of $0.1$ this reads

```math
(T_{i-1}-T_i)+(T_{i+1}-T_i)=0.1\,(T_i-20),
\quad\text{that is,}\quad
-T_{i-1}+2.1\,T_i-T_{i+1}=2 .
```

These are $50$ equations in $50$ unknowns. In each row the diagonal entry $2.1$ outweighs the neighbours' total of $2$, a property called diagonal dominance, which guarantees that both iterations converge. An exact formula is known, so every error can be measured.

![Left: temperature after 20 sweeps against the exact curve. Right: error against arithmetic for all methods](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/systems_of_equations_comparison.svg)

The left panel shows an iteration at work. The hot ends are nearly right after $20$ sweeps, but the middle, which starts from a guess of $0$, is still too cold: $12.5$ degrees for Jacobi and $17.0$ for Gauss-Seidel, instead of $20.1$. The right panel shows the price of accuracy. Each iteration traces a falling curve, while a direct method is a single point: nothing until the work is done, then everything at once.

| method | sweeps | operations | largest error |
| :-- | --: | --: | --: |
| Gaussian elimination, LU | | 87,025 | about $5\times10^{-14}$ |
| explicit inverse | | 254,950 | about $5\times10^{-14}$ |
| Gauss-Seidel | 174 | 861,300 | below $10^{-6}$ |
| Jacobi | 340 | 1,683,000 | below $10^{-6}$ |

The counts treat every matrix entry as if it were nonzero, so one sweep costs $2n^2-n=4950$ operations. On those terms elimination wins easily. It is ten times cheaper than Gauss-Seidel, and far more accurate.

Now use the fact that each row has only three nonzero entries. A sweep then takes $5n=250$ operations, and the $174$ Gauss-Seidel sweeps take $43{,}500$, half the cost of dense elimination. Elimination can exploit the zeros too. For this narrow band it needs only $393$ operations and is again the clear winner.

The balance tips on large two- and three-dimensional grids. There elimination fills in many of the zeros, while a sweep never changes the matrix. A three-dimensional grid with a million points has about seven nonzeros per row. Storing their values takes $56$ megabytes; a full matrix of that size takes $8$ terabytes.

## Choosing a method

Start with the shape and size of the matrix.

| situation | reasonable choice |
| :-- | :-- |
| one dense system, up to several thousand unknowns | Gaussian elimination with pivoting |
| same matrix, many right-hand sides | LU, factor once |
| symmetric positive definite | Cholesky, a cheaper LU without pivoting |
| narrow band, or sparse with little fill-in | banded or sparse LU |
| very large and sparse, diagonally dominant | Gauss-Seidel, or Jacobi on parallel hardware |
| very large and sparse, slow convergence | conjugate gradients or multigrid |
| entries of $A^{-1}$ are themselves wanted | explicit inverse |
| more equations than unknowns | least squares |

In everyday Python, `numpy.linalg.solve(A, b)` is the right default for dense systems. It runs a carefully tuned LU factorization with partial pivoting. For repeated solves use `scipy.linalg.lu_factor` with `lu_solve`, and for sparse matrices `scipy.sparse.linalg`. The implementations in this repository are written to be read, and they reveal steps that the libraries hide.

Whatever you choose, finish with two checks: compute the residual, and estimate the condition number with `numpy.linalg.cond`. The first tells you whether the equations were solved. The second tells you how much that is worth.
