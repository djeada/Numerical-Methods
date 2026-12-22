# Matrix Inverse

A matrix acts on vectors: it takes $\mathbf{x}$ and returns $A\mathbf{x}$. The inverse $A^{-1}$ is the matrix that undoes this action. Apply one after the other, in either order, and every vector comes back unchanged:

$$
A^{-1}A=AA^{-1}=I,
$$

where $I$ is the identity matrix. With an inverse in hand, the system $A\mathbf{x}=\mathbf{b}$ has a one-line solution: multiply both sides from the left by $A^{-1}$ to get $\mathbf{x}=A^{-1}\mathbf{b}$.

That line is excellent algebra and poor computing. This note explains what the inverse is and how to calculate it, and then why you should rarely do so.

## What the inverse does

Follow the unit square through the matrix

```math
A=\begin{bmatrix}4&7\\2&6\end{bmatrix}.
```

![A maps the unit square to a parallelogram of area 10; its inverse maps the square to one of area 0.1](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/inverse_matrix_map_and_undo.svg)

The columns of $A$ are the images of the unit vectors $\mathbf{e}_1=(1,0)$ and $\mathbf{e}_2=(0,1)$, so the square becomes the parallelogram in the middle. Its area is the determinant, $4\cdot6-7\cdot2=10$. The inverse must shrink areas by the same factor, and the right-hand panel shows that it does: the area is $0.1$.

This also shows when no inverse can exist. If the determinant is zero, the parallelogram has collapsed onto a line. Many different points then land on the same spot, and no map can tell which one to send back. A square matrix has an inverse exactly when $\det A\neq0$, or equivalently when its columns are linearly independent. A matrix that is not square has no two-sided inverse at all.

## Computing it: one system per column

Column $j$ of $A^{-1}$ is $A^{-1}\mathbf{e}_j$. Call it $\mathbf{z}_j$. By definition it satisfies

$$
A\mathbf{z}_j=\mathbf{e}_j,\qquad j=1,\ldots,n.
$$

So inverting a matrix means solving $n$ linear systems that share the same matrix. **Gauss-Jordan elimination** solves them together. Write all the right-hand sides beside $A$ as one block $[A\mid I]$, and apply row operations until the left half has become the identity. Every row operation is multiplication from the left by some matrix. If the combined effect of all of them, $M$, turns $A$ into $I$, then $MA=I$, so $M=A^{-1}$. The same $M$ has turned the right half $I$ into $MI=A^{-1}$.

The difference from ordinary [Gaussian elimination](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/gaussian_elimination.md) is that entries *above* each pivot are cleared too, so no back substitution remains.

## Worked example

Start with

```math
\left[\begin{array}{rr|rr}4&7&1&0\\2&6&0&1\end{array}\right].
```

Divide row 1 by its pivot $4$, then subtract twice the new row 1 from row 2:

```math
\left[\begin{array}{rr|rr}1&1.75&0.25&0\\0&2.5&-0.5&1\end{array}\right].
```

Divide row 2 by $2.5$, then subtract $1.75$ times the new row 2 from row 1:

```math
\left[\begin{array}{rr|rr}1&0&0.6&-0.7\\0&1&-0.2&0.4\end{array}\right].
```

The right half is the inverse. Check it by multiplying:

```math
\begin{bmatrix}4&7\\2&6\end{bmatrix}\begin{bmatrix}0.6&-0.7\\-0.2&0.4\end{bmatrix}
=\begin{bmatrix}2.4-1.4&-2.8+2.8\\1.2-1.2&-1.4+2.4\end{bmatrix}
=\begin{bmatrix}1&0\\0&1\end{bmatrix}.
```

To solve $A\mathbf{x}=\mathbf{b}$ with $\mathbf{b}=(1,3)$, multiply: $x_1=0.6-2.1=-1.5$ and $x_2=-0.2+1.2=1$. Indeed $4(-1.5)+7(1)=1$ and $2(-1.5)+6(1)=3$.

## The determinant formula

There is also a closed formula. The **cofactor** $c_{ij}$ is $(-1)^{i+j}$ times the determinant of what remains of $A$ after deleting row $i$ and column $j$. The transposed matrix of cofactors is the **adjugate**, and

$$
A^{-1}=\frac{1}{\det A}\mathrm{adj}(A),\qquad \mathrm{adj}(A)_{ij}=c_{ji}.
$$

To see why, multiply $A$ by its adjugate. The diagonal entry $\sum_k a_{ik}c_{ik}$ is the expansion of $\det A$ along row $i$. An off-diagonal entry $\sum_k a_{ik}c_{jk}$ with $i\ne j$ is the expansion of a determinant in which row $j$ has been replaced by a copy of row $i$; two equal rows make it zero. Hence $A\mathrm{adj}(A)=(\det A)I$.

For a $2\times2$ matrix this is the familiar rule: swap the diagonal, negate the rest, and divide by the determinant. Our example gives

```math
A^{-1}=\frac{1}{10}\begin{bmatrix}6&-7\\-2&4\end{bmatrix}=\begin{bmatrix}0.6&-0.7\\-0.2&0.4\end{bmatrix}.
```

Keep the formula for proofs and for very small matrices. Expanding a single $20\times20$ determinant by cofactors generates $20!\approx2.4\times10^{18}$ products, which is $77$ years at a billion per second. Elimination needs a few thousand operations.

## Why not simply invert?

Three things go wrong when $\mathbf{x}=A^{-1}\mathbf{b}$ is used as an algorithm.

**It is slower.** Gauss-Jordan elimination, organized to skip known zeros, takes about $2n^3$ operations, against $\frac23n^3$ for an [LU factorization](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/lu_decomposition.md). The usual defence is that the inverse can be reused for many right-hand sides. But applying $A^{-1}$ costs $2n^2-n$ operations per vector, exactly as much as the two triangular solves with stored factors. The extra work is never earned back.

**It is less accurate.** The next figure uses random $30\times30$ matrices built to have a prescribed condition number $\kappa(A)$, which measures how strongly the solution reacts to small changes in the data (the [overview](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/systems_of_equations.md) derives it). For each computed solution $\widehat{\mathbf{x}}$ we record the residual $\lVert\mathbf{b}-A\widehat{\mathbf{x}}\rVert/\lVert\mathbf{b}\rVert$, which asks how well the equations are satisfied, and the error relative to the true $\mathbf{x}$.

![Residual of the inverse grows with the condition number while the LU residual stays at rounding level](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/inverse_matrix_residual_vs_solve.svg)

Look at the left panel first. The LU solution satisfies the equations to about sixteen digits no matter how badly conditioned the matrix is. The solution obtained through the inverse does not: at $\kappa=10^{10}$ its residual is about $4\times10^{-8}$, more than a hundred million times larger. The rounding errors made in $A^{-1}$ are fixed before $\mathbf{b}$ is ever seen, so they cannot adapt to it.

The right panel is a fair warning in the other direction. The *error* grows for both methods, because an ill-conditioned problem is sensitive whatever algorithm is used. LU is only slightly ahead there.

**It destroys sparsity.** The inverse of a matrix full of zeros usually has none.

![A tridiagonal matrix with 88 nonzeros has an inverse with 900](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/inverse_matrix_lost_sparsity.svg)

This $30\times30$ matrix couples each unknown only to its neighbours and has $88$ nonzero entries. Every one of the $900$ entries of its inverse is nonzero, because each unknown depends indirectly on every right-hand side. For a million unknowns the matrix needs about 24 megabytes and the inverse 8 terabytes.

## In code

The implementation is Gauss-Jordan elimination with partial pivoting:

```python
AI = np.hstack((A, np.eye(n)))
order = np.arange(n)
for i in range(n):
    max_row = np.argmax(np.abs(AI[i:, i])) + i
    AI[[i, max_row], : n + i] = AI[[max_row, i], : n + i]
    order[[i, max_row]] = order[[max_row, i]]
    ...                                  # stop if the pivot is only rounding error
    window = slice(i + 1, n + i + 1)
    AI[i, window] /= AI[i, i]
    for j in range(n):
        if j != i:
            AI[j, window] -= AI[j, i] * AI[i, window]
inverse[:, order] = AI[:, n:]
```

The inner loop visits every row except the pivot row, which is the main difference from Gaussian elimination. The `window` is what brings the cost down to $2n^3$ operations. At stage $i$ the columns left of the pivot are finished, and the last columns of the right half are still an untouched piece of the identity, so only the $n$ columns in between can change.

For the window to stay in one piece, a row swap must leave the untouched piece of the identity alone. The right half then becomes the inverse of the *reordered* matrix $PA$. Since $A^{-1}=(PA)^{-1}P$, the last line only has to put the columns back in order.

`solve_inverse_matrix(A, b)` multiplies the inverse by `b`; it is there to be compared with the better solvers.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/2_systems_of_equations/matrix_inverse/implementation/inverse_matrix.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/2_systems_of_equations/matrix_inverse/examples/example.ipynb)

To check a computed inverse $B$, look at the largest entries of $AB-I$ and $BA-I$. A small result confirms the identity, but if $A$ is ill-conditioned the individual entries of $B$ may still be inaccurate.

Do not use the determinant as a warning sign. The matrix $0.1I$ of size $100$ has determinant $10^{-100}$ and is trivial to invert, while a matrix with determinant one can be hopelessly ill-conditioned. What matters is the condition number, not the size of $\det A$.

## When you do need it

Sometimes the entries of the inverse are themselves the answer. In statistics, the diagonal of $(X^{\top}X)^{-1}$ gives the variances of fitted coefficients. In graphics, a $4\times4$ camera matrix is inverted once and applied to millions of points. In both cases the matrix is small or the inverse is truly wanted.

Otherwise, read $A^{-1}\mathbf{b}$ in a formula as an instruction to *solve*, and write `np.linalg.solve(A, b)`. If the matrix is rectangular or singular, no inverse exists, and a [least-squares](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/least_squares.md) solution is usually what the problem calls for.
