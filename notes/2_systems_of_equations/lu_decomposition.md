# LU Decomposition

Gaussian elimination spends nearly all its effort on the matrix and very little on the right-hand side. If the same matrix returns tomorrow with a different right-hand side, repeating the elimination would redo exactly the same work. LU decomposition avoids this by writing the elimination down. It splits the matrix into two triangles,

$$
A=LU,
$$

where $U$ is the upper triangle that elimination produces and $L$ is a lower triangle that records how it was produced. Once the triangles are stored, any new right-hand side costs only two quick substitutions.

This situation is common. A bridge is one stiffness matrix tested under many loads. A heat simulation may solve with the same matrix at every time step. Newton-type methods often keep a matrix for several iterations.

## Where L comes from

Recall one step of [Gaussian elimination](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/gaussian_elimination.md): to clear an entry below pivot $k$, subtract $m_{ik}$ times row $k$ from row $i$. When row $k$ is used as a pivot row it is already finished, so it is row $k$ of $U$. Following row $i$ through the whole process therefore gives

```math
(\text{row } i\text{ of }U)=(\text{row } i\text{ of }A)-\sum_{k<i}m_{ik}\,(\text{row } k\text{ of }U).
```

Now move the sum to the other side:

```math
(\text{row } i\text{ of }A)=\sum_{k<i}m_{ik}\,(\text{row } k\text{ of }U)+1\cdot(\text{row } i\text{ of }U).
```

The right-hand side is a combination of the rows of $U$, and that is precisely what a matrix product does. The weights form row $i$ of a matrix $L$ with the multipliers below the diagonal, ones on it, and zeros above it. So $A=LU$, and $L$ needed no extra computation: it is simply the list of multipliers we would otherwise have thrown away.

Fixing the diagonal of $L$ to one is called the *Doolittle* convention. Without some such rule the factors would not be unique, since a scale factor could be moved from one triangle to the other.

Reading $A=LU$ one entry at a time gives explicit formulas. In $a_{ij}=\sum_k l_{ik}u_{kj}$ the triangular zeros remove every term with $k>\min(i,j)$, and what remains can be solved for the last unknown:

$$
u_{ij}=a_{ij}-\sum_{k=1}^{i-1}l_{ik}u_{kj}\quad(j\ge i),\qquad
l_{ij}=\frac{1}{u_{jj}}\left(a_{ij}-\sum_{k=1}^{j-1}l_{ik}u_{kj}\right)\quad(i>j).
$$

## Solving with the factors

Insert $A=LU$ into $A\mathbf{x}=\mathbf{b}$ and give the inner product a name, $\mathbf{c}=U\mathbf{x}$. One hard system becomes two easy ones:

$$
L\mathbf{c}=\mathbf{b},\qquad U\mathbf{x}=\mathbf{c}.
$$

The first is solved from the top down (*forward substitution*), because its first row contains only $c_1$. The second is solved from the bottom up (*back substitution*), because its last row contains only $x_n$.

$$
c_i=b_i-\sum_{k<i}l_{ik}c_k,\qquad
x_i=\frac{1}{u_{ii}}\left(c_i-\sum_{k>i}u_{ik}x_k\right).
$$

## Worked example

Factor

```math
A=\begin{bmatrix}2&3&-4\\3&-3&2\\-2&6&-1\end{bmatrix}.
```

**First column.** The pivot is $2$, so $l_{21}=3/2=1.5$ and $l_{31}=-2/2=-1$. Subtract $1.5$ times row 1 from row 2, and add row 1 to row 3:

```math
\begin{bmatrix}2&3&-4\\0&-7.5&8\\0&9&-5\end{bmatrix}.
```

**Second column.** The pivot is $-7.5$, so $l_{32}=9/(-7.5)=-1.2$. The last entry becomes $-5-(-1.2)(8)=4.6$. The multipliers go into $L$ and the final triangle is $U$:

```math
L=\begin{bmatrix}1&0&0\\1.5&1&0\\-1&-1.2&1\end{bmatrix},\qquad
U=\begin{bmatrix}2&3&-4\\0&-7.5&8\\0&0&4.6\end{bmatrix}.
```

A quick check of the last entry of $LU$: $(-1)(-4)+(-1.2)(8)+4.6=-1$, as it should be.

**Solve for** $\mathbf{b}=(1,-2,3)$. Forward substitution gives

$$
c_1=1,\qquad c_2=-2-1.5(1)=-3.5,\qquad c_3=3+1(1)+1.2(-3.5)=-0.2,
$$

and back substitution gives

$$
x_3=\frac{-0.2}{4.6}=-0.043478,\qquad
x_2=\frac{-3.5-8x_3}{-7.5}=0.420290,\qquad
x_1=\frac{1-3x_2+4x_3}{2}=-0.217391.
$$

The exact fractions are $\left(-\frac{5}{23},\frac{29}{69},-\frac{1}{23}\right)$.

**Now a second right-hand side,** $\mathbf{b}=(1,2,3)$. The factors are ready, so we go straight to $\mathbf{c}=(1,\ 0.5,\ 4.6)$ and then $\mathbf{x}=(1,1,1)$. No elimination was needed.

## Row swaps: PA = LU

A zero or tiny pivot is as harmful here as in plain elimination, and the cure is the same: at each stage bring up the row with the largest entry in the current column. The swaps are recorded in a **permutation matrix** $P$, an identity matrix with its rows reordered. The result is a factorization of the reordered matrix,

$$
PA=LU .
$$

With partial pivoting this exists for every nonsingular $A$. Without it even an innocent matrix has no LU factorization, for example

```math
\begin{bmatrix}0&1\\1&1\end{bmatrix}.
```

![The matrix, its reordered form, and the two triangular factors with their entries](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/lu_decomposition_factors.svg)

These are the factors the repository computes for our example. Row 2 moves up because $3$ is the largest entry in the first column, so $L$ and $U$ differ from the hand calculation. Notice that every multiplier in $L$ now has magnitude at most one, which is what protects the computation from rounding errors.

Two details cause most mistakes. If a swap happens at a later stage, the multipliers already stored in those two rows of $L$ must be swapped too. And since $PA\mathbf{x}=P\mathbf{b}$, the right-hand side must be reordered before forward substitution. Conventions also differ: SciPy's `scipy.linalg.lu` returns a $P$ that satisfies $A=PLU$, which is the transpose of the one used here.

## Factor once, solve many

Factoring takes $\frac{n(n-1)(4n+1)}{6}\approx\frac23n^3$ operations, and the two substitutions together take $2n^2-n$. For $k$ right-hand sides:

$$
\text{factor once: }\tfrac23n^3+2kn^2,\qquad
\text{eliminate each time: }k\left(\tfrac23n^3+2n^2\right).
$$

![Operation counts against the number of right-hand sides for three strategies](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/lu_decomposition_reuse_cost.svg)

Follow the orange curve for $n=1000$. It is almost flat at first, because the substitutions are negligible beside the factorization. They only catch up near $k=n/3$, marked by the dashed line. For $100$ right-hand sides, reusing the factors needs about $77$ times fewer operations than starting over.

The green curve shows a tempting alternative: compute $A^{-1}$ once and multiply by it. Multiplying by an $n\times n$ matrix costs $2n^2-n$ operations, the same as the two substitutions, but obtaining the inverse costs about three times as much as factoring. The curves approach each other for large $k$ and never cross. The [inverse](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/inverse_matrix.md) also loses accuracy.

## The determinant for free

The determinant of a product is the product of the determinants, a triangular matrix has the product of its diagonal as its determinant, and each row swap flips the sign. With $s$ swaps,

```math
\det A=(-1)^s\,u_{11}u_{22}\cdots u_{nn}.
```

By hand, with no swaps, $2\cdot(-7.5)\cdot4.6=-69$. From the pivoted factors, with one swap, $-(3\cdot5\cdot4.6)=-69$ again. For large matrices this product easily overflows or underflows, so add the logarithms of $\lvert u_{ii}\rvert$ instead.

## In code

```python
for i in range(n):
    pivot = np.argmax(np.abs(U[i:, i])) + i
    if pivot != i:
        U[[i, pivot]] = U[[pivot, i]]
        P[[i, pivot]] = P[[pivot, i]]
        L[[i, pivot], :i] = L[[pivot, i], :i]
    subtracted = np.abs(L[i, :i]) @ np.abs(U[:i, i])
    if np.abs(U[i, i]) <= 2 * n * np.finfo(float).eps * subtracted:
        raise ValueError("Matrix is singular or nearly singular.")
    L[i, i] = 1.0
    for j in range(i + 1, n):
        L[j, i] = U[j, i] / U[i, i]
        U[j, i] = 0.0
        U[j, i + 1 :] -= L[j, i] * U[i, i + 1 :]
```

The function returns `(P, L, U)`, and `solve_lu(P, L, U, b)` performs both substitutions for a vector `b`, or for several right-hand sides stored as the columns of a matrix. The entry below the pivot is set to zero directly, and only the columns to its right are computed. The quantity `subtracted` is the sum $\sum_{k<i}\lvert l_{ik}\rvert\lvert u_{ki}\rvert$ from the formula for $u_{ii}$. A pivot no larger than the rounding errors of those products is treated as zero; the [elimination note](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/gaussian_elimination.md) explains why this is a better test than comparing with the largest entry of $A$. Library versions save memory by storing both triangles inside the original array.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/2_systems_of_equations/lu_decomposition/implementation/lu_decomposition.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/2_systems_of_equations/lu_decomposition/examples/example.ipynb)

## Where it struggles: sparse matrices

Large matrices from networks or grids are mostly zeros. Elimination does not respect that. Whenever row $i$ receives a multiple of row $k$, it also inherits the nonzero positions of row $k$. The new entries are called **fill-in**.

![Fill-in for an arrow matrix depends on whether the dense row comes first or last](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/lu_decomposition_fill_in.svg)

Both matrices describe the same $16$ equations, numbered in opposite order. On the left, the dense row comes first and is copied into every other row, so $46$ nonzeros become all $256$ (new ones in orange). On the right, it comes last and nothing fills in. Sparse solvers therefore spend real effort on finding a good ordering before they factor.

When no ordering helps enough, as with fine three-dimensional grids, iterative methods such as [Gauss-Seidel](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/gauss_seidel.md) become attractive because they only ever multiply by $A$. If the matrix is symmetric positive definite, use Cholesky factorization, $A=LL^{\top}$, which needs half the work and no pivoting. For a single dense system, LU and Gaussian elimination are the same calculation, and nothing is lost by keeping the factors.
