# Singular Value Decomposition (SVD)

Draw a circle of vectors and multiply every one of them by a matrix. The result is always an ellipse, possibly squashed flat. The singular value decomposition records exactly this: which perpendicular inputs become the axes of the ellipse, how long those axes are, and where they point.

Because every matrix does this, every matrix has an SVD. It may be rectangular, singular or defective, all cases in which an [eigendecomposition](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/eigen_value_decomposition.md) is unavailable or awkward. The lengths of the axes, called *singular values*, tell us how much of the matrix really matters. That makes the SVD the standard tool for judging rank, for compressing data, and for solving least-squares problems that are close to ambiguous.

## What the factors mean

For an $m\times n$ real matrix, the decomposition is

$$
A=U\Sigma V^\top.
$$

- $V$ is $n\times n$ and orthogonal. Its columns $v_i$, the *right singular vectors*, are perpendicular input directions.
- $\Sigma$ is $m\times n$ and zero except for the singular values $\sigma_1\ge\sigma_2\ge\cdots\ge0$ on its diagonal.
- $U$ is $m\times m$ and orthogonal. Its columns $u_i$, the *left singular vectors*, are perpendicular output directions.

Multiplying by $V$ from the right gives $AV=U\Sigma$, which column by column reads

$$
Av_i=\sigma_iu_i.
$$

This is the sentence to remember. It resembles $Av=\lambda v$, but the output direction is allowed to differ from the input direction. In exchange, both sets of directions are perpendicular.

![Two perpendicular inputs become the perpendicular axes of an ellipse, while the eigenvectors lie elsewhere](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/svd_circle_to_ellipse.svg)

The matrix in the picture is

```math
\begin{bmatrix}3&0\\4&5\end{bmatrix},
```

which we will soon decompose by hand. The orange and green inputs on the left land on the long and the short axis of the ellipse on the right. The dotted lines are the eigenvectors. They keep their directions, but they are neither perpendicular nor aligned with the axes. Eigenvectors tell you what survives repeated application of a matrix; singular vectors tell you what a single application does.

## Where it comes from

Which unit vector $v$ does $A$ stretch the most? Its squared length after multiplication is

$$
\lVert Av\rVert^2=(Av)^\top(Av)=v^\top(A^\top A)v.
$$

The matrix $A^\top A$ appears by itself. It is square and symmetric even when $A$ is neither, so by the spectral theorem it has a full set of perpendicular unit eigenvectors $v_1,\dots,v_n$. If $\lambda_i$ is the eigenvalue of $v_i$, the formula above gives $\lVert Av_i\rVert^2=\lambda_i$. A squared length cannot be negative, so $\lambda_i\ge0$ and we may define

$$
\sigma_i=\sqrt{\lambda_i}=\lVert Av_i\rVert.
$$

Now look at where these inputs go. For $\sigma_i>0$, let $u_i=Av_i/\sigma_i$, which has length one. For two different indices,

```math
u_i^\top u_j=\frac{v_i^\top A^\top Av_j}{\sigma_i\sigma_j}=\frac{\lambda_j\,v_i^\top v_j}{\sigma_i\sigma_j}=0.
```

The outputs are perpendicular as well. This is the small miracle of the SVD, and it happens because we chose the eigenvectors of $A^\top A$ as inputs. If $\sigma_i=0$ then $Av_i=0$, and there is no direction to define; we fill the missing columns of $U$ with any perpendicular unit vectors. Collecting the equations $Av_i=\sigma_iu_i$ into matrices gives $AV=U\Sigma$, and since $V^{-1}=V^\top$, we arrive at $A=U\Sigma V^\top$. For complex matrices, replace each transpose by a conjugate transpose.

## Worked example

Let

```math
A=\begin{bmatrix}3&0\\4&5\end{bmatrix},\qquad
A^\top A=\begin{bmatrix}25&20\\20&25\end{bmatrix}.
```

**Singular values.** The eigenvalues of $A^\top A$ solve $(25-\lambda)^2-400=0$, so $25-\lambda=\pm20$ and $\lambda=45$ or $5$. Hence

$$
\sigma_1=\sqrt{45}=6.7082,\qquad\sigma_2=\sqrt5=2.2361.
$$

**Right singular vectors.** For $\lambda=45$, the system $-20a+20b=0$ gives $v_1=(1,1)/\sqrt2$. The other one is perpendicular: $v_2=(1,-1)/\sqrt2$.

**Left singular vectors.** Send these through $A$ and divide by the length:

```math
Av_1=\frac1{\sqrt2}\begin{bmatrix}3\\9\end{bmatrix},\quad
u_1=\frac1{\sqrt{10}}\begin{bmatrix}1\\3\end{bmatrix};\qquad
Av_2=\frac1{\sqrt2}\begin{bmatrix}3\\-1\end{bmatrix},\quad
u_2=\frac1{\sqrt{10}}\begin{bmatrix}3\\-1\end{bmatrix}.
```

They are perpendicular, since $1\cdot3+3\cdot(-1)=0$.

**Check.** Multiplying out column times row shows $A$ as a sum of two simple layers:

```math
\sigma_1u_1v_1^\top+\sigma_2u_2v_2^\top
=\begin{bmatrix}1.5&1.5\\4.5&4.5\end{bmatrix}+\begin{bmatrix}1.5&-1.5\\-0.5&0.5\end{bmatrix}
=\begin{bmatrix}3&0\\4&5\end{bmatrix}.
```

The matrix is triangular, so its eigenvalues are $3$ and $5$. They lie between the singular values $2.24$ and $6.71$, as they must: no vector is stretched by more than $\sigma_1$ or by less than $\sigma_2$. The products agree up to sign, $3\cdot5=\sigma_1\sigma_2=\lvert\det A\rvert=15$.

## Keeping only what matters

The sum of layers works for any matrix. If $r$ singular values are positive, then $r$ is the rank and

$$
A=\sigma_1u_1v_1^\top+\sigma_2u_2v_2^\top+\cdots+\sigma_ru_rv_r^\top.
$$

The layers are sorted by importance, which suggests an approximation: keep the first $k$ and call the result $A_k$. In the worked example,

```math
A_1=\begin{bmatrix}1.5&1.5\\4.5&4.5\end{bmatrix}.
```

The error needs no estimate, because it can be read off. What we dropped is

$$
A-A_k=\sigma_{k+1}u_{k+1}v_{k+1}^\top+\cdots+\sigma_ru_rv_r^\top,
$$

which is itself an SVD, with largest singular value $\sigma_{k+1}$. The largest stretch of a matrix is its *2-norm*, and the root of the sum of its squared entries is its *Frobenius norm*, which equals the root of the sum of its squared singular values. Therefore

$$
\lVert A-A_k\rVert_2=\sigma_{k+1},\qquad
\lVert A-A_k\rVert_F=\sqrt{\sigma_{k+1}^2+\cdots+\sigma_r^2}.
$$

No other matrix of rank $k$ can do better. Here is the reason for the 2-norm. A competitor $B$ of rank $k$ sends at least one unit vector $w$ in the span of $v_1,\dots,v_{k+1}$ to zero, because it has only $k$ independent outputs for $k+1$ directions. Every vector in that span is stretched by $A$ by at least $\sigma_{k+1}$, so $\lVert(A-B)w\rVert=\lVert Aw\rVert\ge\sigma_{k+1}$. This is the *Eckart-Young theorem*, and it holds for the Frobenius norm too.

A picture is a matrix of brightness values, so we can see the theorem at work. This one has $120\times120=14400$ pixels:

![A synthetic landscape at rank 1, 5 and 20 beside the original](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/svd_image_ranks.png)

One layer needs $120+120+1=241$ numbers. A single layer captures the broad bands of light and dark. Five layers use 8% of the storage and leave a Frobenius error of 4.6%; the tower is already sharp because its edges run along rows and columns. The round sun and the sloping hills are harder to assemble from such products. They need about twenty layers, which leave an error of 1.7% at a third of the storage.

![Measured approximation errors lying on the curves predicted from the discarded singular values](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/svd_truncation_error.svg)

The markers are errors measured by subtracting images; the lines are computed from the singular values alone. They coincide. The steep start explains why low rank works at all: $\sigma_1=75.6$, $\sigma_2=10.8$, and by $\sigma_6$ we are down to $1.5$.

Low-rank approximation is not a cure for noise in itself. It removes small layers, whether they are noise or faint but genuine detail. Deciding where to cut requires knowing the size of the noise.

## Least squares and nearly ambiguous problems

To solve $Ax\approx b$, undo the three factors one at a time. The *pseudoinverse* does so while skipping the directions that $A$ maps to zero:

```math
x=A^+b=\sum_{\sigma_i>0}\frac{u_i^\top b}{\sigma_i}\,v_i.
```

Among all vectors that minimize $\lVert Ax-b\rVert$, this is the shortest. For example, the equations $x_1+x_2=2$ and $x_1+x_2=0$ contradict each other. The matrix of ones has $\sigma_1=2$ with $u_1=v_1=(1,1)/\sqrt2$, and $\sigma_2=0$. With $b=(2,0)$ we get $x=\frac{\sqrt2}{2}v_1=(0.5,0.5)$. It satisfies $x_1+x_2=1$, the best compromise.

The division by $\sigma_i$ is a warning. If a singular value is tiny but not zero, any error in $b$ along $u_i$ is blown up. Consider

```math
A=\begin{bmatrix}1&1\\1&1.0001\end{bmatrix}.
```

With $b=(2,\thinspace2.0001)$ the solution is $(1,1)$. Change the last digit to get $b=(2,\thinspace2.0002)$, and the solution jumps to $(0,2)$. The singular values explain it: $\sigma_1=2.00005$, $\sigma_2=0.00005$, and the *condition number* $\sigma_1/\sigma_2$ is about $40000$. Dropping the second layer gives $(0.99998,1.00003)$ and $(1.00000,1.00005)$ for the two right-hand sides. We have given up exactness to obtain an answer that does not depend on the last digit.

## Do not compute it the way we derived it

Working through $A^\top A$ is fine by hand and bad on a computer. Take

```math
A=\begin{bmatrix}1&1\\\delta&0\\0&\delta\end{bmatrix},\qquad
A^\top A=\begin{bmatrix}1+\delta^2&1\\1&1+\delta^2\end{bmatrix}.
```

The smaller singular value is exactly $\delta$. But for $\delta=10^{-9}$ we need $1+10^{-18}$, which rounds to $1$ in double precision. The stored matrix is all ones, its smaller eigenvalue is zero, and $\delta$ is gone before any eigenvalue algorithm begins.

![The smaller singular value is lost below about 1e-8 when computed through the Gram matrix](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/svd_gram_matrix_loss.svg)

Down to about $10^{-8}$, the square root of machine precision, both routes agree. Below that, the red crosses drop to exactly zero, while an SVD applied to $A$ itself follows the true value all the way. Squaring the matrix squares its condition number, and so halves the number of digits available for the small singular values. Library routines avoid $A^\top A$; they reduce $A$ to a matrix with only two nonzero diagonals by orthogonal transformations and iterate on that.

## In code

The repository wraps NumPy's routine and assembles $\Sigma$ as a matrix:

```python
def singular_value_decomposition(A):
    U, S, Vt = np.linalg.svd(A, full_matrices=True)
    S = _truncate_small_singular_values(A, S)
    S_matrix = np.zeros((U.shape[0], Vt.shape[0]))
    np.fill_diagonal(S_matrix, S)
    return U, S_matrix, Vt
```

The third result is already $V^\top$, not $V$: the right singular vectors are its *rows*. The truncation sets a singular value to zero when it is below $\max(m,n)\thinspace\varepsilon\thinspace\sigma_1$, with $\varepsilon\approx2.2\times10^{-16}$. Such values cannot be told apart from rounding errors, and with exact zeros the rank can be counted directly.

`singular_value_decomposition_reduced` leaves out the columns of $U$ or rows of $V^\top$ that would only meet zeros. For a $1000\times3$ matrix, $U$ is then $1000\times3$ instead of $1000\times1000$.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/5_matrices/singular_value_decomposition/implementation/singular_value_decomposition.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/5_matrices/singular_value_decomposition/examples/example.ipynb)

## When to use it

Use the SVD when the matrix is rectangular, when rank or conditioning is in doubt, or when you want the best approximation of a given rank. Principal component analysis, for instance, is the SVD of a data table whose columns have been centered.

For a least-squares problem with a comfortably full-rank matrix, a QR factorization gives an equally good answer for less work. For a well-conditioned square system, use an LU factorization. For a huge matrix of which you need only a few layers, use `scipy.sparse.linalg.svds`.

Do not use singular values in place of eigenvalues. For a symmetric matrix they are the absolute values of the eigenvalues, so even then the signs are lost: $\mathrm{diag}(2,1)$ and $\mathrm{diag}(-2,1)$ have identical singular values. For a general matrix the two can be very different, and long-term behavior is governed by the eigenvalues. The matrix with rows $(0,100)$ and $(0,0)$ has a singular value of $100$, yet applying it twice gives zero.
