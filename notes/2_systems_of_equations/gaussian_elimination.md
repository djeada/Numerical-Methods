# Gaussian Elimination

Two equations in two unknowns are easy: multiply one equation, subtract it from the other, and an unknown disappears. Gaussian elimination is that same trick applied in a fixed order, so that it works for any number of equations. It removes unknowns one at a time until the last equation contains a single unknown. That one can be read off immediately, and the others follow by working backwards.

We want the vector $\mathbf{x}$ that satisfies $A\mathbf{x}=\mathbf{b}$, where $A$ is an $n\times n$ matrix of known coefficients and $\mathbf{b}$ holds the $n$ known right-hand sides. For a dense matrix (one with few zeros) of moderate size, this is still the method to use, and it is what a library call such as `numpy.linalg.solve` performs internally.

## The one move that does all the work

Take the system

```math
\begin{aligned}
2x_1+x_2&=5,\\
x_1+3x_2&=5.
\end{aligned}
```

Subtract half of the first equation from the second. The $x_1$ terms cancel and leave $2.5x_2=2.5$, so $x_2=1$. Putting that into the first equation gives $x_1=2$.

Why are we allowed to do this? If a point satisfies both equations, it also satisfies any combination of them, so no solution is lost. And the move can be undone by adding the same multiple back, so no false solution is gained. Swapping two equations is reversible as well. The right-hand side has to take part in every move; changing only the coefficients would change the problem.

![The second line rotates about the solution until it is horizontal](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/gaussian_elimination_rotating_line.svg)

Each equation is a line, and the solution is the point where the lines cross. Watch the orange line: subtracting more of row 1 turns it about the crossing point, which never moves. Elimination stops when the line is horizontal, because a horizontal line states the value of $x_2$ directly.

## The general step

Suppose the first $k-1$ unknowns have already been removed from the lower rows. The diagonal entry $a_{kk}$ is now called the **pivot**. For every row $i$ below it we need a multiplier $m_{ik}$ such that

$$
a_{ik}-m_{ik}a_{kk}=0
\quad\Longrightarrow\quad
m_{ik}=\frac{a_{ik}}{a_{kk}}.
$$

Subtracting $m_{ik}$ times row $k$ from row $i$ updates the rest of the row and the right-hand side:

$$
a_{ij}\leftarrow a_{ij}-m_{ik}a_{kj}\quad (j>k),\qquad b_i\leftarrow b_i-m_{ik}b_k.
$$

After $n-1$ stages everything below the diagonal is zero. Call the resulting upper-triangular matrix $U$, with entries $u_{ij}$, and the resulting right-hand side $\mathbf{c}$. The last row says $u_{nn}x_n=c_n$. Moving upward, each row contains just one unknown that is not yet known:

```math
x_i=\frac{1}{u_{ii}}\left(c_i-\sum_{j=i+1}^{n}u_{ij}x_j\right),\qquad i=n,\,n-1,\ldots,1.
```

This second phase is called **back substitution**.

## Worked example

Solve

```math
\begin{aligned}
2x+y-z&=8,\\
-3x-y+2z&=-11,\\
-2x+y+2z&=-3.
\end{aligned}
```

It is convenient to write only the numbers, with the right-hand side in the last column:

```math
\left[\begin{array}{rrr|r}2&1&-1&8\\-3&-1&2&-11\\-2&1&2&-3\end{array}\right].
```

**Remove $x$.** The pivot is $2$, so the multipliers are $m_{21}=-3/2=-1.5$ and $m_{31}=-2/2=-1$. Subtracting a negative multiple means adding: row 2 gains $1.5$ times row 1, and row 3 gains row 1.

```math
\left[\begin{array}{rrr|r}2&1&-1&8\\0&0.5&0.5&1\\0&2&1&5\end{array}\right]
```

**Remove $y$.** The pivot is now $0.5$ and $m_{32}=2/0.5=4$. Row 3 loses four times row 2:

```math
\left[\begin{array}{rrr|r}2&1&-1&8\\0&0.5&0.5&1\\0&0&-1&1\end{array}\right].
```

**Substitute backwards.** Row 3 gives $z=-1$. Row 2 gives $0.5y+0.5(-1)=1$, so $y=3$. Row 1 gives $2x+3+1=8$, so $x=2$.

**Check in the original equations.** $4+3+1=8$, $-6-3-2=-11$ and $-4+3-2=-3$. Always check against the original system, not the reduced one, because a slip during elimination leaves a perfectly consistent but wrong triangle.

## What it costs

Counting the arithmetic explains when the method is affordable. When $r$ rows remain below the pivot, each of them needs one division for its multiplier, then $r$ multiplications and $r$ subtractions. That is $r(2r+1)$ operations. Adding the stages $r=n-1,\ldots,1$ with the standard sums for $r$ and $r^2$ gives

$$
\sum_{r=1}^{n-1}(2r^2+r)=\frac{n(n-1)(4n+1)}{6}\approx\frac{2}{3}n^3 .
$$

![The orange block of entries still to be processed shrinks as columns are cleared](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/gaussian_elimination_shrinking_block.svg)

The picture shows where the power of three comes from. Each stage must rewrite the whole orange block, and there are $n$ stages. Stacked up, the shrinking squares form a pyramid whose volume is one third of a cube.

The right-hand side is much cheaper. Updating it takes $n(n-1)$ operations and back substitution takes $n^2$, together $2n^2-n$. For $n=1000$ the matrix costs $666{,}166{,}500$ operations and the right-hand side $1{,}999{,}000$, about 333 times less. Doubling $n$ makes the elimination roughly eight times more expensive.

This imbalance has a practical consequence: if a second right-hand side arrives, it is wasteful to eliminate again. [LU decomposition](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/lu_decomposition.md) keeps the multipliers so that the expensive part is done once.

## When the pivot is zero, or almost

The multiplier divides by the pivot, so a zero pivot stops the method. The matrix

```math
\begin{bmatrix}0&1\\1&1\end{bmatrix}
```

is harmless, yet it fails at the first step. Swapping its two rows cures it.

A pivot that is merely *tiny* is more dangerous, because nothing visibly fails. Consider

```math
\begin{aligned}
10^{-17}x_1+x_2&=1,\\
x_1+x_2&=2.
\end{aligned}
```

The solution is $x_1\approx1$, $x_2\approx1$. Without a swap, the multiplier is $10^{17}$ and the second row becomes

```math
(1-10^{17})\,x_2=2-10^{17}.
```

A double-precision number carries about sixteen significant digits, and near $10^{17}$ neighbouring numbers are $16$ apart. Both sides are therefore rounded to $-10^{17}$. The $1$ and the $2$, which were the entire content of the second equation, have vanished. The computer finds $x_2=1$, and then the first row yields

$$
x_1=\frac{1-1}{10^{-17}}=0.
$$

The answer for $x_1$ is completely wrong. Now swap the rows first. The multiplier is $10^{-17}$, the second row becomes $x_2=1$ after rounding, and back substitution gives $x_1=2-1=1$. Same data, same arithmetic, correct answer.

**Partial pivoting** makes this swap a rule: before each stage, find the entry of largest magnitude in the current column, on or below the diagonal, and bring its row up. Then every multiplier satisfies $\lvert m_{ik}\rvert\le1$, and no row is swamped by a huge multiple of another.

![Without a swap the error grows as the pivot shrinks; with a swap it stays at rounding level](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/gaussian_elimination_tiny_pivot.svg)

Here the experiment is repeated for 200 pivots $\delta$ in place of $10^{-17}$. Read from right to left: each time the pivot becomes ten times smaller, the unpivoted solution loses about one digit, following the dashed line. At $\delta\approx10^{-16}$ nothing is left. The orange points use the row swap and stay at rounding level throughout. (Points on the lowest line had no error at all; a logarithmic axis cannot show zero.)

The system itself is not delicate. Its [condition number](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/systems_of_equations.md) is only $2.6$, so a good method must solve it accurately. The loss was caused entirely by the order of the operations.

## In code

The implementation always pivots. It also divides the pivot row by the pivot, so the diagonal of the triangle becomes $1$ and back substitution needs no division:

```python
for i in range(n):
    pivot = np.argmax(np.abs(augmented[i:, i])) + i
    if pivot != i:
        augmented[[i, pivot]] = augmented[[pivot, i]]
    subtracted = np.abs(augmented[i, :i]) @ np.abs(augmented[:i, i])
    if np.abs(augmented[i, i]) <= 2 * n * np.finfo(float).eps * subtracted:
        raise ValueError("Matrix is singular or nearly singular.")
    augmented[i, i + 1 :] /= augmented[i, i]
    for j in range(i + 1, n):
        augmented[j, i + 1 :] -= augmented[j, i] * augmented[i, i + 1 :]
```

For the worked example it therefore starts by moving $-3$ to the top. The intermediate numbers differ from ours, but the solution is the same $(2,3,-1)$. The updates touch only the entries to the right of the pivot column, the orange block of the figure, so the cost is the $\frac23n^3$ counted above. Entries below the diagonal are not overwritten with zeros, because nothing reads them as part of the triangle. They serve one more purpose, in the test for a usable pivot, which the next section explains.

`gaussian_elimination` accepts square systems and returns only $\mathbf{x}$. The helper `solve_gaussian_elimination` also rounds the result for display, to eight decimals, or to more if every unknown is smaller than one.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/2_systems_of_equations/gaussian_elimination/implementation/gaussian_elimination.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/2_systems_of_equations/gaussian_elimination/examples/example.ipynb)

## When no pivot can be found

If every candidate in a column is zero, the matrix is **singular**: its rows are not independent. The right-hand side then decides what happens. Eliminating in

```math
\left[\begin{array}{rr|r}1&2&3\\2&4&6\end{array}\right]
\quad\text{gives}\quad
\left[\begin{array}{rr|r}1&2&3\\0&0&0\end{array}\right],
```

which says $0=0$: the second equation was a copy of the first, and every point on the line $x_1+2x_2=3$ is a solution. Change the $6$ to a $5$ and the last row reads $0=-1$, so there is no solution at all. The implementation raises the same error in both cases.

In floating point, a pivot that ought to be zero usually comes out as rounding dust instead, so the code needs a rule for telling dust from a small but genuine pivot. The size of the pivot alone does not decide it. The matrix with rows $(1,0)$ and $(0,10^{-17})$ is perfectly solvable: its second equation is merely written in very small units.

What matters is how the pivot arose. It is an entry of $A$ from which $k-1$ products have been subtracted,

$$
u_{kk}=a_{kk}-\sum_{j<k}m_{kj}u_{jk},
$$

and each of these operations leaves a rounding error proportional to the size of the products. If the result is no larger than those errors, it carries no information. The code therefore rejects a pivot when

```math
\lvert u_{kk}\rvert\le2n\,\varepsilon\sum_{j<k}\lvert m_{kj}\rvert\,\lvert u_{jk}\rvert,\qquad \varepsilon\approx2.2\times10^{-16}.
```

For the diagonal matrix nothing was subtracted, the right-hand side is zero, and the pivot $10^{-17}$ is accepted. For the matrix with entries $0.1,0.2,\dots,0.9$, which is singular because its middle row is the average of the other two, the last pivot is about $10^{-16}$, left over from products of size $0.1$ and more. It is rejected. Both sides of the test change by the same factor when an equation or an unknown is rescaled, so the verdict does not depend on the units.

The rule is a judgement, not a proof of singularity. Errors made at earlier stages can be larger than the bound suggests, so now and then dust slips through. When in doubt, look at the condition number.

## When to use something else

Partial pivoting is dependable but not infallible. The multipliers are at most one, yet each stage can still double the entries, and after $n-1$ stages they could have grown by $2^{n-1}$. Matrices that do this exist, and for one of size $60$ the notebook gets errors of $0.88$ in unknowns no larger than one, even though the condition number is only $27$. They are so rare in practice that partial pivoting remains the default. A QR factorization avoids the growth at about twice the cost.

For many right-hand sides use LU. For symmetric positive definite matrices, Cholesky factorization does the same job in half the operations. For very large systems in which most entries are zero, elimination can fill the zeros with new numbers; there, consider [Jacobi](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/jacobi_method.md) or [Gauss-Seidel](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/gauss_seidel.md) iteration, which leave the matrix untouched.
