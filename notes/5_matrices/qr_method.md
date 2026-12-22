# QR Method

The QR method finds all the eigenvalues of a matrix at once. It repeatedly factors the matrix into two pieces and multiplies them back in the opposite order. That sounds as though nothing should happen, yet the entries below the diagonal melt away, and the eigenvalues are left standing on the diagonal.

With a few refinements, this is what runs when you call `numpy.linalg.eig` on an ordinary dense matrix. The aim of this note is to explain why swapping the factors works, and why the refinements turn a slow curiosity into a fast algorithm.

## The two facts behind it

**A triangular matrix shows its eigenvalues.** If $T$ has only zeros below the diagonal, then $\det(T-\lambda I)$ is the product of the terms $t_{ii}-\lambda$. The eigenvalues are simply the diagonal entries. So the goal is to make $A$ triangular without changing its eigenvalues.

**A change of coordinates keeps the eigenvalues.** If $B=C^{-1}AC$, the two matrices are called *similar*. From $Av=\lambda v$ it follows that $B(C^{-1}v)=C^{-1}Av=\lambda(C^{-1}v)$, so $B$ has the same eigenvalue with a relabelled eigenvector.

The tool for producing such changes is the *QR factorization*. Every square matrix can be written as $A=QR$, where $Q$ is orthogonal ($Q^\top Q=I$) and $R$ is upper triangular. One step of the method is

$$
A_k=Q_kR_k,\qquad A_{k+1}=R_kQ_k,
$$

starting from $A_0=A$. Since $R_k=Q_k^\top A_k$, the new matrix is

$$
A_{k+1}=Q_k^\top A_kQ_k.
$$

This is a change of coordinates, so all the $A_k$ share the eigenvalues of $A$. It is also an orthogonal one. Orthogonal matrices preserve lengths, so rounding errors are not magnified from step to step.

## One step by hand

Take

```math
A_0=\begin{bmatrix}4&1\\2&3\end{bmatrix},
```

whose eigenvalues are $5$ and $2$.

**Factor.** The first column of $Q$ is the first column of $A_0$ scaled to length one: $(4,2)/\sqrt{20}=(2,1)/\sqrt5$. The second column is perpendicular to it. Then $R=Q^\top A_0$:

```math
Q=\frac1{\sqrt5}\begin{bmatrix}2&-1\\1&2\end{bmatrix},\qquad
R=\begin{bmatrix}2\sqrt5&\sqrt5\\0&\sqrt5\end{bmatrix}.
```

**Multiply in reverse.**

```math
A_1=RQ=\begin{bmatrix}5&0\\1&2\end{bmatrix}.
```

The trace is still $7$ and the determinant still $10$, as they must be. The entry below the diagonal has dropped from $2$ to $1$. (That the diagonal is already $5$ and $2$ is a coincidence of this example; the matrix is not upper triangular yet, and the next step moves the diagonal away again.) Continuing:

| $k$ | diagonal of $A_k$ | entry below the diagonal | ratio to previous |
| --: | --- | --: | --: |
| $0$ | $4,\ 3$ | $2$ | |
| $1$ | $5,\ 2$ | $1$ | $0.500$ |
| $2$ | $5.076923,\ 1.923077$ | $0.384615$ | $0.385$ |
| $3$ | $5.041543,\ 1.958457$ | $0.148368$ | $0.386$ |
| $4$ | $5.018197,\ 1.981803$ | $0.058323$ | $0.393$ |
| $5$ | $5.007521,\ 1.992479$ | $0.023157$ | $0.397$ |
| $6$ | $5.003047,\ 1.996953$ | $0.009235$ | $0.399$ |

The ratio settles at $0.4=2/5$, the ratio of the two eigenvalues. The entry *above* the diagonal does not vanish; it tends to $-1$. Only the lower triangle has to disappear.

## Why it converges: the power method in disguise

The ratio $\lambda_2/\lambda_1$ is the convergence factor of the [power method](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/power_method.md), and that is no coincidence.

Let $Z_k=Q_0Q_1\cdots Q_{k-1}$ be the accumulated change of coordinates, so that $A_k=Z_k^\top AZ_k$, or equivalently $AZ_k=Z_kA_k$. Then

$$
AZ_k=Z_kQ_kR_k=Z_{k+1}R_k.
$$

Read the first column of this equation. Because $R_k$ is upper triangular, it says that $A$ times the first column of $Z_k$ is a multiple of the first column of $Z_{k+1}$. That is precisely a power iteration, started from the first coordinate vector. The first column therefore turns toward the dominant eigenvector.

The other columns are also multiplied by $A$ in every step, but the factorization keeps them perpendicular to the columns before them. Unable to follow the first column, the second one settles on the next most dominant direction, and so on down the line. QR iteration is the power method applied to a whole set of perpendicular vectors at once.

When the first $j$ columns of $Z_k$ span a space that $A$ maps into itself, all entries of $A_k$ below row $j$ in those columns are zero. How fast this happens depends on how clearly the first $j$ eigenvalues dominate the rest. If $\lvert\lambda_1\rvert>\lvert\lambda_2\rvert>\cdots>\lvert\lambda_n\rvert$, then in the generic case

```math
\lvert a^{(k)}_{j+1,j}\rvert\;\approx\;\text{constant}\cdot\left\lvert\frac{\lambda_{j+1}}{\lambda_j}\right\rvert^k .
```

![Heatmaps of a 6 by 6 matrix whose lower triangle fades while eigenvalues appear on the diagonal](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/qr_method_heatmaps.svg)

This $6\times6$ matrix was built to have eigenvalues $1,2,4,7,11,16$. Darker means larger. After 3 steps the diagonal already resembles the eigenvalues. After 10 the lower-left corner is empty, and after 30 all the entries that remain below the diagonal are smaller than $10^{-3}$. The eigenvalues appear in decreasing order, while the upper triangle stays as dark as ever.

## Three refinements that make it practical

**Reduce first.** A QR factorization of a full $n\times n$ matrix costs on the order of $n^3$ operations, and paying that in every step is too much. A one-time change of coordinates brings $A$ to *Hessenberg form*, which has zeros everywhere below the first subdiagonal. QR steps preserve this form, and one step on it can be done in about $n^2$ operations.

**Shift.** Subtract a number $\mu$ from the diagonal before factoring, and add it back afterwards:

$$
A_k-\mu I=Q_kR_k,\qquad A_{k+1}=R_kQ_k+\mu I.
$$

Substituting $R_k=Q_k^\top(A_k-\mu I)$ shows that $A_{k+1}=Q_k^\top A_kQ_k$ still holds, so the eigenvalues are safe. But the convergence ratios are now those of $A-\mu I$. For the last subdiagonal entry the ratio becomes $\lvert\lambda_n-\mu\rvert/\lvert\lambda_{n-1}-\mu\rvert$, which is tiny when $\mu$ is close to $\lambda_n$.

A perfect shift finishes in a single step. In the example, take $A_1$ and $\mu=2$, its last diagonal entry, which happens to be an eigenvalue:

```math
A_1-2I=\begin{bmatrix}3&0\\1&0\end{bmatrix}
=\underbrace{\frac1{\sqrt{10}}\begin{bmatrix}3&-1\\1&3\end{bmatrix}}_{Q}
\underbrace{\begin{bmatrix}\sqrt{10}&0\\0&0\end{bmatrix}}_{R},
\qquad
RQ+2I=\begin{bmatrix}3&-1\\0&0\end{bmatrix}+2I=\begin{bmatrix}5&-1\\0&2\end{bmatrix}.
```

Usually we do not know an eigenvalue in advance, but the lower right corner of $A_k$ supplies a guess that improves with every step. The common choice is the *Wilkinson shift*: the eigenvalue of the trailing $2\times2$ block that lies closer to the last diagonal entry.

**Deflate.** Once the last subdiagonal entry is negligible, the last diagonal entry is an eigenvalue. Record it, drop the last row and column, and continue with a smaller matrix.

![Subdiagonal entries decaying at their predicted ratios, and a shifted iteration dropping below the tolerance after three steps](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/qr_method_shifts.svg)

Both panels use the matrix from the heatmaps, in Hessenberg form. On the left, without shifts, each subdiagonal entry follows its own predicted ratio (dotted). On the right, the last entry crawls down by a factor of two per step without shifts. With Wilkinson shifts it goes

$$
1.5,\quad 0.18,\quad 4.0\times10^{-4},\quad 2.0\times10^{-9},\quad 3.4\times10^{-21}.
$$

The number of correct digits roughly doubles each time, which is called quadratic convergence. For symmetric matrices it is typically even faster, cubic. In total the shifted method usually needs only a few steps per eigenvalue, so the whole computation is on the order of $n^3$ operations.

## Complex eigenvalues

A real matrix may have complex eigenvalues, but real arithmetic can never place them on the diagonal. Consider

```math
C=\begin{bmatrix}1&-2&1\\2&2&0.5\\0.3&0.2&0.5\end{bmatrix},
```

with eigenvalues $1.5441\pm1.8558i$ and $0.4118$.

![Two diagonal entries that keep oscillating while the real eigenvalue and the block's real part settle](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/qr_method_complex_pair.svg)

The third diagonal entry settles at $0.4118$ almost immediately. The first two bounce around forever, because the pair has equal absolute values and neither dominates the other. Yet the eigenvalues of the $2\times2$ block they belong to are perfectly steady, as the dashed line shows.

So the proper target is not a triangle but the *real Schur form*, with $1\times1$ and $2\times2$ blocks along the diagonal. The eigenvalues of a block with rows $(a,b)$ and $(c,d)$ come from $\lambda^2-(a+d)\lambda+(ad-bc)=0$. When the trailing block has a complex pair, no real shift is close to an eigenvalue. The remedy is to apply both conjugate shifts in one combined step, the *Francis double shift*, whose arithmetic stays real.

## A matrix that will not move

Shifts are not magic. The matrix

```math
F=\begin{bmatrix}0&0&1\\1&0&0\\0&1&0\end{bmatrix}
```

cycles the three coordinates. It is already orthogonal, so its factorization is $Q=F$, $R=I$, and $RQ=F$ again. The method stands still. The trailing block, with rows $(0,0)$ and $(1,0)$, has only the eigenvalue $0$, so the Wilkinson shift is zero and does not help. All three eigenvalues, $1$ and $-0.5\pm0.866i$, have absolute value one, and nothing dominates.

The escape is almost embarrassingly simple: when progress stalls, use some other shift. Take $\mu=0.75$. The eigenvalues of $F-\mu I$ have absolute values $0.25$ and $1.52$, the tie is broken, and the matrix starts to move. Such an *exceptional shift* need not be a good guess. It only has to disturb the symmetry, after which the Wilkinson shifts take over. `qr_algorithm_with_shifts` inserts one after every ten steps without success, and finds the eigenvalues of $F$ in $13$ steps. LAPACK, the library behind NumPy, does the same kind of thing. Without shifts there is no escape, and `qr_algorithm` raises a `ValueError` for this matrix.

## In code

The unshifted loop consists of these lines, wrapped in deflation tests:

```python
A_k = hessenberg(A).astype(float)
...
neighbours = abs(A_k[-1, -1]) + abs(A_k[-2, -2])
if abs(A_k[-1, -2]) <= max(tol * neighbours, noise):   # last entry has decoupled
    eigenvalues.append(A_k[-1, -1])
    A_k = A_k[:-1, :-1]
...
Q, R = qr_decomposition(A_k)
A_k = R @ Q
```

`qr_algorithm_with_shifts` replaces the last two lines with a Wilkinson-shifted step, or a double-shift step for a complex pair. Both functions also split off a trailing $2\times2$ block once it has decoupled, and solve its quadratic equation. They return the sorted eigenvalues and no eigenvectors; those can be recovered by [inverse iteration](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/power_method.md), using a computed eigenvalue as the shift.

The code favors clarity over speed. It starts from Hessenberg form but factors with the general `np.linalg.qr`, so a step still costs $n^3$ rather than $n^2$ operations. The double shift is applied by forming $A_k^2$ explicitly, which production codes avoid.

The deflation test deserves a closer look. "Negligible" must mean small compared with something, and here it is the two diagonal entries beside the candidate. A fixed threshold such as $10^{-8}$ would fail for a matrix whose entries are all around $10^{-9}$: every entry would count as zero, and the function would simply return the diagonal. With the relative test, multiplying the matrix by a constant multiplies the eigenvalues by the same constant and changes nothing else. The second threshold, `noise`, is $n\thinspace\varepsilon\lVert A\rVert$ with $\varepsilon\approx2.2\times10^{-16}$. Entries that small are rounding errors, and it would be pointless to iterate on them.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/5_matrices/qr_method/implementation/qr_method.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/5_matrices/qr_method/examples/example.ipynb)

## When to use it

Use the QR method when you want all the eigenvalues of a dense matrix, up to a few thousand rows on an ordinary computer. In practice this means calling `numpy.linalg.eigvals`, or `eigvalsh` for a symmetric matrix. It is far more reliable than finding the roots of the characteristic polynomial.

For a large sparse matrix it is the wrong tool, because the transformations fill the zeros with numbers. There, the power method and its relatives compute a few eigenvalues while leaving the matrix untouched. If you need the triangular factorization itself, `scipy.linalg.schur` returns both $T$ and the accumulated $Z$; the [LAPACK Users' Guide](https://www.netlib.org/lapack/lug/node50.html) explains how these Schur vectors relate to eigenvectors.
